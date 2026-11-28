#!/usr/bin/env python3
"""A1 (user 2026-11-15): Bracken read length = available k-mer distribution nearest to the post-fastp median
read length. Decide the new length for every shotgun run, recompute Bracken from the existing Kraken2 reports
(Kraken2 is not re-run) for runs whose length changes, aggregate the affected specimens and compare with the
current results. Everything is written to the audit directory; Results/ is not modified.

  decide    -> run_decision.tsv (all runs: old length, measured/estimated post-fastp median, new length, basis)
  bracken   -> staging/<Study>/bracken/<L>/<run>.bracken.tsv for changed runs (levels S G F O C P, threshold 10)
  compare   -> staging/<Study>/specimen/<L>/<sid>.bracken.tsv for affected specimens;
               compare_specimens.tsv (genus/species Bray-Curtis per specimen), compare_genera.tsv (study mean relative
               abundance of the main genera, old vs new), COMPARE_SUMMARY.json

Basis for runs that were not measured: both the raw read-length median (first 20,000 reads, run_info) and the
post-fastp mean length (fastp json) map to the current distribution; the post-fastp median lies between them for
these runs' left-skewed length distributions, and the nearest-distribution mapping is monotonic, so the length is
unchanged. A validation sample of 3 runs per study was measured to check this.
Usage: recompute_bracken.py decide|bracken|compare
"""
import json, os, statistics, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

RES = Path("${ALCOHOL_ROOT}/Results")
A = RES / "RUN_Alcohol_4603_Server_20261106/audit/bracken_readlen_20261115"
ST = A / "staging"
DB = "${DB_ROOT}"
K = [50, 75, 100, 150, 200, 250, 300]
LEVELS = ["S", "G", "F", "O", "C", "P"]
ENVBIN = "${CONDA_ROOT}/envs/alcohol/bin"


def nearest(x):
    return min(K, key=lambda k: (abs(k - x), k))


def decide():
    scr = pd.read_csv(A / "screen_all_runs.tsv", sep="\t", header=None, dtype=str,
                      names=["study", "run", "layout", "raw_max", "raw_median_first20k", "fastp_mean_after", "old_k", "k_raw_median", "k_fastp_mean"])
    m = pd.read_csv(A / "clean_median_measured.tsv", sep="\t", dtype=str).drop_duplicates("run", keep="last").set_index("run")
    sel = pd.read_csv(A / "runs_to_measure.tsv", sep="\t", dtype=str).set_index("run")
    rows = []
    for r in scr.itertuples():
        old = int(r.old_k)
        if r.run in m.index and m.loc[r.run, "clean_median"] not in ("NA", None):
            med = float(m.loc[r.run, "clean_median"]); new = nearest(med); basis = f"measured ({sel.loc[r.run, 'selection']})"
        elif r.run in sel.index:
            med, new, basis = None, None, f"MEASUREMENT FAILED: {m.loc[r.run, 'k_nearest_clean_median'] if r.run in m.index else 'not run'}"
        else:
            med, new = None, old
            basis = "not measured: raw median and post-fastp mean map to the current length"
            if not (r.k_raw_median == r.old_k and r.k_fastp_mean == r.old_k):
                new, basis = None, "UNRESOLVED (screen disagrees and no measurement)"
        rows.append(dict(study=r.study, run=r.run, raw_read_len_max=r.raw_max, raw_median_first20k=r.raw_median_first20k,
                         fastp_mean_after=r.fastp_mean_after, clean_median_measured=med, old_bracken_read_len=old,
                         new_bracken_read_len=new, changed=(new is not None and new != old), basis=basis))
    d = pd.DataFrame(rows)
    d.to_csv(A / "run_decision.tsv", sep="\t", index=False)
    bad = d[d.new_bracken_read_len.isna()]
    print(d.groupby("study").apply(lambda g: pd.Series({"runs": len(g), "measured": g.basis.str.startswith("measured").sum(),
          "old": dict(g.old_bracken_read_len.value_counts()), "new": dict(g.new_bracken_read_len.value_counts()),
          "changed": int(g.changed.sum())})).to_string())
    if len(bad):
        print(f"{len(bad)} runs unresolved:\n{bad[['study', 'run', 'basis']].to_string()}")


def one_bracken(row):
    study, run, k = row
    kr = RES / study / "03_kraken2_bracken/kraken2_reports" / f"{run}.kreport"
    out = []
    for L in LEVELS:
        d = ST / study / "bracken" / L; d.mkdir(parents=True, exist_ok=True)
        o = d / f"{run}.bracken.tsv"
        if o.exists() and o.stat().st_size:
            continue
        lg = ST / study / "logs"; lg.mkdir(parents=True, exist_ok=True)
        cmd = [f"{ENVBIN}/bracken", "-d", DB, "-i", str(kr), "-o", f"{o}.part", "-w", str(d / f"{run}.breport"), "-r", str(k), "-l", L, "-t", "10"]
        r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, PYTHONNOUSERSITE="1",
                           PATH=f"{ENVBIN}:${DB_ROOT}/KRAKEN2_DIR:{os.environ['PATH']}"))
        (lg / f"{run}.bracken.{L}.log").write_text(r.stdout + r.stderr)
        if r.returncode != 0 or not Path(f"{o}.part").stat().st_size:
            return f"{run} {L} failed rc={r.returncode}"
        os.replace(f"{o}.part", o)
    return None


def bracken():
    d = pd.read_csv(A / "run_decision.tsv", sep="\t")
    ch = d[d.changed]
    with ThreadPoolExecutor(8) as ex:
        errs = [e for e in ex.map(one_bracken, [(r.study, r.run, int(r.new_bracken_read_len)) for r in ch.itertuples()]) if e]
    print(f"{len(ch)} runs recomputed; errors: {errs}")


def spec_table(study, sid, runs, changed, L):
    frames = []
    for r in runs:
        f = (ST / study / "bracken" / L / f"{r}.bracken.tsv") if r in changed else (RES / study / "03_kraken2_bracken/bracken" / L / f"{r}.bracken.tsv")
        frames.append(pd.read_csv(f, sep="\t"))
    df = pd.concat(frames, ignore_index=True)
    if len(runs) > 1:
        df = df.groupby(["name", "taxonomy_id", "taxonomy_lvl"], as_index=False)[["kraken_assigned_reads", "added_reads", "new_est_reads"]].sum()
        tot = df["new_est_reads"].sum()
        df["fraction_total_reads"] = (df["new_est_reads"] / tot).round(5) if tot > 0 else float("nan")
    return df


def bc(a, b):
    u = a.index.union(b.index); a = a.reindex(u, fill_value=0); b = b.reindex(u, fill_value=0)
    a = a / a.sum() if a.sum() else a; b = b / b.sum() if b.sum() else b
    return float((a - b).abs().sum() / 2)


def compare():
    d = pd.read_csv(A / "run_decision.tsv", sep="\t")
    changed = set(d[d.changed].run)
    rows, gen = [], []
    for study in sorted(d[d.changed].study.unique()):
        for f in sorted((RES / study / "00_manifest/specimen_info").glob("*.json")):
            info = json.loads(f.read_text()); runs = info["runs"]
            if not set(runs) & changed:
                continue
            sid = info["sample_id"]; rec = dict(study=study, sample_id=sid, runs=";".join(runs), runs_changed=len(set(runs) & changed))
            for L in ("G", "S"):
                new = spec_table(study, sid, runs, changed, L)
                o = ST / study / "specimen" / L; o.mkdir(parents=True, exist_ok=True)
                new.to_csv(o / f"{sid}.bracken.tsv", sep="\t", index=False)
                old = pd.read_csv(RES / study / "03_kraken2_bracken/specimen" / L / f"{sid}.bracken.tsv", sep="\t")
                a = old.groupby("taxonomy_id").new_est_reads.sum(); b = new.groupby("taxonomy_id").new_est_reads.sum()
                rec[f"{L}_bray_curtis"] = round(bc(a, b), 5)
                rec[f"{L}_est_reads_old"] = int(a.sum()); rec[f"{L}_est_reads_new"] = int(b.sum())
                rec[f"{L}_features_old"] = int((a > 0).sum()); rec[f"{L}_features_new"] = int((b > 0).sum())
                if L == "G":
                    nm = dict(zip(pd.concat([old, new]).taxonomy_id, pd.concat([old, new]).name))
                    u = a.index.union(b.index)
                    for t in u:
                        gen.append(dict(study=study, sample_id=sid, taxonomy_id=t, genus=nm[t],
                                        rel_old=a.get(t, 0) / a.sum(), rel_new=b.get(t, 0) / b.sum()))
            rows.append(rec)
    s = pd.DataFrame(rows); s.to_csv(A / "compare_specimens.tsv", sep="\t", index=False)
    g = pd.DataFrame(gen)
    # study mean relative abundance over affected specimens (missing = 0)
    n = s.groupby("study").size()
    gm = g.groupby(["study", "taxonomy_id", "genus"])[["rel_old", "rel_new"]].sum().reset_index()
    gm["mean_rel_old"] = gm.rel_old / gm.study.map(n); gm["mean_rel_new"] = gm.rel_new / gm.study.map(n)
    gm["diff_pp"] = (gm.mean_rel_new - gm.mean_rel_old) * 100
    gm["ratio_new_old"] = gm.mean_rel_new / gm.mean_rel_old.where(gm.mean_rel_old > 0)
    gm = gm.drop(columns=["rel_old", "rel_new"]).sort_values(["study", "mean_rel_old"], ascending=[True, False])
    gm.to_csv(A / "compare_genera.tsv", sep="\t", index=False)
    summ = {}
    for st_, x in s.groupby("study"):
        top = gm[gm.study == st_].head(15)
        summ[st_] = {"specimens_affected": len(x), "runs_changed": int(d[(d.study == st_) & d.changed].shape[0]),
                     "genus_bray_curtis": {"median": float(x.G_bray_curtis.median()), "q90": float(x.G_bray_curtis.quantile(.9)), "max": float(x.G_bray_curtis.max())},
                     "species_bray_curtis": {"median": float(x.S_bray_curtis.median()), "max": float(x.S_bray_curtis.max())},
                     "genus_est_reads_ratio_median": float((x.G_est_reads_new / x.G_est_reads_old).median()),
                     "top15_genera": top[["genus", "mean_rel_old", "mean_rel_new", "diff_pp"]].round(5).to_dict("records")}
    (A / "COMPARE_SUMMARY.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: {kk: v[kk] for kk in v if kk != "top15_genera"} for k, v in summ.items()}, indent=1))


if __name__ == "__main__":
    {"decide": decide, "bracken": bracken, "compare": compare}[sys.argv[1]]()
