#!/usr/bin/env python3
"""PRJNA867698: per-run read orientation vs group, and the region shared by + and reverse-complemented - reads.

Orientation per run comes from the first v6 run (16S_v6_archive_keep_plus_20261108 or 16S_v6). Coverage: per
roster run 20,000 reads truncated to 260 nt are oriented with vsearch --orient against the 16S reference, then
mapped to the same reference (usearch_global, id>=0.97, plus strand). For reference sequences hit by at least
200 reads from each orientation group, the overlap is
min(median end(+), median end(-)) - max(median start(+), median start(-)) + 1, in reference coordinates.
Output: audit/v6_16s/orientation_867698/{orientation_by_run.tsv, overlap_by_target.tsv, ORIENTATION_REPORT.json}
"""
import collections, gzip, json, shutil, subprocess, zipfile
from pathlib import Path
import pandas as pd, numpy as np

RES = Path("${ALCOHOL_ROOT}/Results"); RUN = RES / "RUN_Alcohol_4603_Server_20261106"
ST = "PRJNA867698"; OUT = RUN / "audit/v6_16s/orientation_867698"; OUT.mkdir(parents=True, exist_ok=True)
VS = "${CONDA_ROOT}/envs/alcohol/bin/vsearch"; REF = "${ALCOHOL_ROOT}/database/v6_16s/bac_ref_ungapped.fasta"
W = Path("${ALCOHOL_ROOT}/tmp/v6_16s/orient_867698"); shutil.rmtree(W, ignore_errors=True); W.mkdir(parents=True)
NICE = ["nice", "-n", "19", "ionice", "-c", "3"]
base = next(p for p in (RES / ST / "16S_v6_archive_keep_plus_20261108", RES / ST / "16S_v6") if (p / "02_qc/per_sample_stats.tsv").exists())
st = pd.read_csv(base / "02_qc/per_sample_stats.tsv", sep="\t")
plan = pd.read_csv(RUN / "inputs/current_4603_processing_plan.tsv", sep="\t", dtype=str)
plan = plan[(plan.Study == ST) & (plan.planned_owner == "Server")]
m = plan.assign(run=plan.run_accessions.str.split(";")).explode("run")
st = st[st.sample_id.isin(set(m.run))].merge(m[["run", "sample_id", "group", "body"]].rename(columns={"sample_id": "specimen"}), left_on="sample_id", right_on="run")
st["plus_fraction"] = st.oriented_plus / st.qc_pass.replace(0, np.nan)
st["orientation"] = np.where(st.plus_fraction > 0.5, "+", "-")
st[["run", "specimen", "group", "body", "raw_reads", "qc_pass", "oriented_plus", "plus_fraction", "orientation"]].to_csv(OUT / "orientation_by_run.tsv", sep="\t", index=False)
xt = pd.crosstab(st.group, st.orientation)
from scipy.stats import fisher_exact
fe = fisher_exact(xt.reindex(index=["Alcohol", "Health"], columns=["+", "-"], fill_value=0).values) if xt.shape == (2, 2) else (None, None)
z = zipfile.ZipFile(RES / ST / "01_import/single-end-demux.qza")
man_n = next(n for n in z.namelist() if n.endswith("/data/MANIFEST"))
files = {l.split(",")[0]: l.split(",")[1] for l in z.read(man_n).decode().splitlines()[1:]}
sub = {"+": W / "plus.fq", "-": W / "minus.fq"}
for g, f in sub.items():
    with open(f, "w") as o:
        for r in st[st.orientation == g].run:
            mem = next(n for n in z.namelist() if n.endswith("/data/" + files[r]))
            with z.open(mem) as raw, gzip.open(raw, "rt") as h:
                for i, line in enumerate(h):
                    if i >= 80000:
                        break
                    o.write(line)
rows = {}
for g, f in sub.items():
    t = W / f"{g}.trunc.fq"; ori = W / f"{g}.ori.fq"; map_ = W / f"{g}.map.tsv"
    subprocess.run(NICE + [VS, "--fastq_filter", f, "--fastq_trunclen", "260", "--fastqout", t, "--threads", "4"], check=True, capture_output=True)
    subprocess.run(NICE + [VS, "--orient", t, "--db", REF, "--fastqout", ori, "--threads", "4"], check=True, capture_output=True)
    subprocess.run(NICE + [VS, "--usearch_global", ori, "--db", REF, "--id", "0.97", "--strand", "plus", "--maxaccepts", "1", "--maxrejects", "32", "--threads", "8",
                           "--userout", map_, "--userfields", "query+target+id+tilo+tihi+qilo+qihi"], check=True, capture_output=True)
    d = pd.read_csv(map_, sep="\t", header=None, names=["q", "t", "id", "tlo", "thi", "qlo", "qhi"]); d["grp"] = g
    rows[g] = d
a = rows["+"].groupby("t").agg(n_plus=("q", "size"), lo_plus=("tlo", "median"), hi_plus=("thi", "median"))
b = rows["-"].groupby("t").agg(n_minus=("q", "size"), lo_minus=("tlo", "median"), hi_minus=("thi", "median"))
j = a.join(b, how="inner"); j = j[(j.n_plus >= 200) & (j.n_minus >= 200)].copy()
j["overlap_bp"] = j[["hi_plus", "hi_minus"]].min(axis=1) - j[["lo_plus", "lo_minus"]].max(axis=1) + 1
j["span_bp"] = j[["hi_plus", "hi_minus"]].max(axis=1) - j[["lo_plus", "lo_minus"]].min(axis=1) + 1
j["region_start_rel_plus"] = j[["lo_plus", "lo_minus"]].max(axis=1) - j.lo_plus
j["region_len_within_minus_end"] = j[["hi_plus", "hi_minus"]].min(axis=1) - j.lo_minus + 1
j = j.sort_values("n_plus", ascending=False); j.to_csv(OUT / "overlap_by_target.tsv", sep="\t")
rep = {"study": ST, "runs_roster": int(len(st)), "orientation_vs_group": xt.to_dict(), "fisher_exact_p": fe[1], "fisher_odds": fe[0],
       "targets_with_both_orientations": int(len(j)), "overlap_bp_median": float(j.overlap_bp.median()) if len(j) else None,
       "overlap_bp_q10": float(j.overlap_bp.quantile(.1)) if len(j) else None, "overlap_bp_q90": float(j.overlap_bp.quantile(.9)) if len(j) else None,
       "span_bp_median": float(j.span_bp.median()) if len(j) else None, "mapped_reads": {g: int(len(d)) for g, d in rows.items()}}
(OUT / "ORIENTATION_REPORT.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep, indent=1)); print(xt.to_string()); print(st.groupby(["group", "orientation"]).run.apply(list).to_string()[:1200])
shutil.rmtree(W, ignore_errors=True)
