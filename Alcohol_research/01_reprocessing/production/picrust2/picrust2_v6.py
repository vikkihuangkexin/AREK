#!/usr/bin/env python3
"""A2 (user 2026-11-15): PICRUSt2 on the v6 16S OTU tables; v5 outputs are never touched.

Per dataset: v6 table Results/<src>/16S_v6/04_export/{feature-table.tsv,rep-seqs.fasta}; roster runs (same selection
as stages/picrust2.py; PRJNA529415 split by body site; region datasets use all roster runs, as for v5); rule
roster_subset_then_total_ge10_v20261108 (roster subset, then drop features with total < 10; zero-read runs dropped);
vsearch --orient check of the representative sequences (v6 sequences are already + oriented; any - sequence is
reverse complemented as in stages/picrust2.py); then the same PICRUSt2 command as 03A
(picrust2_pipeline.py -s -i -o -p --stratified, PICRUSt2 2.6.3, PYTHONNOUSERSITE=1).
Output: Analysis_v3/01_results/<dataset>_16Sv6/Functional/external_tools/{picrust2_input_filtered,picrust2_out}
PRJNA867698 (A2 option a): PRJNA867698 (30 reverse runs) and PRJNA867698_fwd (11 forward runs) are separate
datasets with separate predictions; per-sample tables are combined only at merge time.

Usage: picrust2_v6.py run <dataset> [--threads 8] | all [--parallel 5] | check
"""
import argparse, gzip, hashlib, json, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

R = Path("${ALCOHOL_ROOT}/Results"); AN = Path("${ALCOHOL_ROOT}/Analysis_v3/01_results")
RUN = R / "RUN_Alcohol_4603_Server_20261106"; AUD = RUN / "audit/picrust2_v6_20261115"
CONDA = "source ${CONDA_ROOT}/etc/profile.d/conda.sh"
RULE, MIN_TOTAL = "roster_subset_then_total_ge10_v20261108", 10
B01 = {"PRJDB4064", "PRJNA690835", "PRJNA575744", "PRJNA634528"}
# dataset -> (v6 source dataset, roster study, body filter or run list source)
DS = {"PRJNA434312": ("PRJNA434312", "PRJNA434312", None), "PRJNA434300": ("PRJNA434300", "PRJNA434300", None),
      "PRJNA575744_V4": ("PRJNA575744_V4", "PRJNA575744", None), "PRJNA690835": ("PRJNA690835", "PRJNA690835", None),
      "PRJNA1065830": ("PRJNA1065830", "PRJNA1065830", None), "PRJNA895096": ("PRJNA895096", "PRJNA895096", None),
      "PRJNA698746": ("PRJNA698746", "PRJNA698746", None), "PRJNA525701": ("PRJNA525701", "PRJNA525701", None),
      "PRJNA529415_feces": ("PRJNA529415", "PRJNA529415", "gut"), "PRJNA529415_saliva": ("PRJNA529415", "PRJNA529415", "oral"),
      "PRJNA634528_V3": ("PRJNA634528_V3", "PRJNA634528", None), "PRJNA634528_V4": ("PRJNA634528_V4", "PRJNA634528", None),
      "PRJNA378267": ("PRJNA378267", "PRJNA378267", None), "PRJDB4064": ("PRJDB4064", "PRJDB4064", None),
      "PRJNA867698": ("PRJNA867698", "PRJNA867698", "v6_table"), "PRJNA867698_fwd": ("PRJNA867698_fwd", "PRJNA867698", "v6_table")}
AFTER_FWD = {"PRJNA867698", "PRJNA867698_fwd"}


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def roster(study, body):
    plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
    m = R / study / "00_manifest/specimen_run_map_reprocess_4603.tsv"
    if m.exists():
        return sorted({r for x in pd.read_csv(m, sep="\t", dtype=str).run_accessions.dropna() for r in x.split(";") if r})
    own = ["Server", "Biomni"] if study in B01 else ["Server"]
    p = plan[(plan.Study == study) & plan.planned_owner.isin(own)]
    if body in ("gut", "oral"):
        p = p[p.body == body]
    return sorted({r for x in p.run_accessions.dropna() for r in x.split(";")})


def out_dirs(ds):
    base = AN / f"{ds}_16Sv6" / "Functional/external_tools"
    return base / "picrust2_input_filtered", base / "picrust2_out"


def run_one(ds, threads=8):
    src, study, sel = DS[ds]
    fin, out = out_dirs(ds)
    lg = AUD / "logs"; lg.mkdir(parents=True, exist_ok=True); logf = lg / f"{ds}.log"

    def log(m):
        with open(logf, "a") as h:
            h.write(f"[{now()}] {m}\n")
    ft = R / src / "16S_v6/04_export/feature-table.tsv"; fa = R / src / "16S_v6/04_export/rep-seqs.fasta"
    tab = pd.read_csv(ft, sep="\t", skiprows=1, index_col=0)
    runs = roster(study, sel)
    if sel == "v6_table":  # PRJNA867698 subsets: the roster runs present in this subset's table
        runs = [r for r in runs if r in tab.columns]
    absent = [r for r in runs if r not in tab.columns]
    sub = tab[[r for r in runs if r in tab.columns]]
    tot = sub.sum(axis=1); keep = tot >= MIN_TOTAL
    filt = sub.loc[keep]; zero = [c for c in filt.columns if filt[c].sum() == 0]; filt = filt.drop(columns=zero)
    kept = list(filt.columns)
    fin.mkdir(parents=True, exist_ok=True)
    tsv = fin / "feature-table.filtered.tsv"
    with open(tsv, "w") as fh:
        fh.write("#OTU ID\t" + "\t".join(kept) + "\n"); filt.astype(int).to_csv(fh, sep="\t", header=False)
    want, cur, seqs = set(filt.index), False, {}
    name = None
    for line in open(fa):
        if line.startswith(">"):
            name = line[1:].split()[0]; cur = name in want
            if cur:
                seqs[name] = []
        elif cur:
            seqs[name].append(line.strip())
    if len(seqs) != len(want):
        raise RuntimeError(f"{ds}: rep-seqs lacks {len(want) - len(seqs)} features")
    fa_out = fin / "rep-seqs.filtered.fasta"
    fa_out.write_text("".join(f">{k}\n{''.join(v)}\n" for k, v in seqs.items()))
    ot = fin / "orientation.tsv"
    subprocess.run(f"{CONDA} && conda activate alcohol && export PYTHONNOUSERSITE=1 && vsearch --orient {fa_out} --db ${ALCOHOL_ROOT}/database/v6_16s/bac_ref_ungapped.fasta "
                   f"--tabbedout {ot} --threads {threads} --quiet", shell=True, executable="/bin/bash", check=True)
    st = {l.split("\t")[0].split()[0]: l.split("\t")[1] for l in open(ot) if l.strip()}
    oc = {k: sum(v == k for v in st.values()) for k in "+-?"}
    if oc["-"]:
        c = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")
        fa_out.write_text("".join(f">{k}\n{(''.join(v)).translate(c)[::-1] if st.get(k) == '-' else ''.join(v)}\n" for k, v in seqs.items()))
    biom = fin / "feature-table.filtered.biom"; biom.unlink(missing_ok=True)
    subprocess.run(f"{CONDA} && conda activate picrust2 && export PYTHONNOUSERSITE=1 && biom convert -i {tsv} -o {biom} --to-hdf5 --table-type='OTU table'",
                   shell=True, executable="/bin/bash", check=True)
    rep = {"dataset": f"{ds}_16Sv6", "rule": RULE, "min_total_count": MIN_TOTAL, "source_feature_table": str(ft), "source_fasta": str(fa),
           "source_feature_table_sha256": sha256(ft), "source_fasta_sha256": sha256(fa), "roster_runs": len(runs), "roster_runs_absent_from_table": absent,
           "roster_runs_zero_after_filter": zero, "runs_passed_to_picrust2": len(kept), "roster_features_nonzero": int((tot > 0).sum()),
           "features_after_filter": int(keep.sum()), "roster_reads": int(tot.sum()), "reads_after_filter": int(tot[keep].sum()),
           "orientation_rep_seqs": oc, "filtered_table_sha256": sha256(tsv), "filtered_fasta_sha256": sha256(fa_out), "created_utc": now()}
    (fin / "FILTER_REPORT.json").write_text(json.dumps(rep, indent=1))
    log(f"filter: runs {len(kept)}/{len(runs)}, features {rep['roster_features_nonzero']} -> {rep['features_after_filter']}, orientation {oc}")
    if out.exists():
        arch = out.parent / f"picrust2_out_incomplete_{now().replace(':', '')}"
        shutil.move(str(out), str(arch)); log(f"previous incomplete output moved to {arch}")
    t0 = time.time()
    cmd = (f"{CONDA} && conda activate picrust2 && export PYTHONNOUSERSITE=1 && "
           f"picrust2_pipeline.py -s {fa_out} -i {biom} -o {out} -p {threads} --stratified")
    log("run: " + cmd)
    with open(lg / f"{ds}.picrust2.log", "w") as h:
        rc = subprocess.call(cmd, shell=True, executable="/bin/bash", stdout=h, stderr=subprocess.STDOUT)
    log(f"picrust2_pipeline exit {rc} after {time.time() - t0:.0f} s")
    if rc == 0:
        (out / "PICRUST2_RUN_DONE.flag").write_text("done\n")
        (out / "REPROCESS_4603_INPUT_SIGNATURE.json").write_text(json.dumps({"rule": RULE, "filtered_table_sha256": rep["filtered_table_sha256"],
                                                                             "filtered_fasta_sha256": rep["filtered_fasta_sha256"], "v6": True}))
    return ds, rc, round(time.time() - t0)


def check():
    rows = []
    for ds in DS:
        fin, out = out_dirs(ds)
        rec = {"dataset": f"{ds}_16Sv6", "done_flag": (out / "PICRUST2_RUN_DONE.flag").exists()}
        rep = json.loads((fin / "FILTER_REPORT.json").read_text()) if (fin / "FILTER_REPORT.json").exists() else {}
        exp = set(pd.read_csv(fin / "feature-table.filtered.tsv", sep="\t", nrows=0, index_col=0).columns) if (fin / "feature-table.filtered.tsv").exists() else set()
        rec["runs_expected"] = len(exp); rec["features_after_filter"] = rep.get("features_after_filter")
        for k, f in (("KO", "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz"), ("EC", "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz"),
                     ("PW", "pathways_out/path_abun_unstrat.tsv.gz"), ("KO_contrib", "KO_metagenome_out/pred_metagenome_contrib.tsv.gz"),
                     ("EC_contrib", "EC_metagenome_out/pred_metagenome_contrib.tsv.gz"), ("PW_contrib", "pathways_out/path_abun_contrib.tsv.gz")):
            p = out / f
            if not p.exists():
                rec[k] = "missing"; continue
            gz = subprocess.run(["gzip", "-t", str(p)]).returncode == 0
            if k in ("KO", "EC", "PW"):
                t = pd.read_csv(p, sep="\t", index_col=0)
                cols = list(t.columns)
                rec[k] = f"{t.shape[0]}x{t.shape[1]}" + ("" if len(set(cols)) == len(cols) else " DUPLICATE_COLS") + ("" if set(cols) == exp else " COLS!=INPUT") + ("" if gz else " GZ_BAD")
            else:
                rec[k] = "ok" if gz else "GZ_BAD"
        rows.append(rec)
    df = pd.DataFrame(rows); AUD.mkdir(parents=True, exist_ok=True)
    df.to_csv(AUD / "CHECK_v6_outputs.tsv", sep="\t", index=False); print(df.to_string(index=False))


def run_all(parallel, threads):
    order = sorted(DS, key=lambda d: -pd.read_csv(R / DS[d][0] / "16S_v6/04_export/feature-table.tsv", sep="\t", skiprows=1, nrows=0).shape[1]
                   if (R / DS[d][0] / "16S_v6/04_export/feature-table.tsv").exists() else 0)
    todo = [d for d in order if not (out_dirs(d)[1] / "PICRUST2_RUN_DONE.flag").exists()]
    first = [d for d in todo if d not in AFTER_FWD]; later = [d for d in todo if d in AFTER_FWD]
    print(f"[{now()}] start {len(todo)} datasets, {parallel} in parallel x {threads} threads: {first} then {later}", flush=True)
    with ThreadPoolExecutor(parallel) as ex:
        futs = [ex.submit(run_one, d, threads) for d in first]
        while later and not (R / "PRJNA867698_fwd/16S_v6/V6_DONE").exists():
            time.sleep(60)
        futs += [ex.submit(run_one, d, threads) for d in later]
        for f in futs:
            try:
                ds, rc, s = f.result(); print(f"[{now()}] {ds}: exit {rc} in {s} s", flush=True)
            except Exception as e:
                print(f"[{now()}] ERROR {e}", flush=True)
    print(f"[{now()}] all submitted datasets finished", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("dataset", nargs="?")
    ap.add_argument("--threads", type=int, default=8); ap.add_argument("--parallel", type=int, default=5)
    a = ap.parse_args()
    if a.cmd == "run":
        print(run_one(a.dataset, a.threads))
    elif a.cmd == "all":
        run_all(a.parallel, a.threads)
    elif a.cmd == "check":
        check()
