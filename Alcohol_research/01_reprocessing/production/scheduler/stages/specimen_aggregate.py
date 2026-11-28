#!/usr/bin/env python3
"""Aggregate run-level Kraken2/Bracken outputs into one specimen.

Rules (protocol lock): exact duplicate uploads are skipped at init; remaining
runs are summed only when they share a BioSample or a subject alias that
differs only by a _RunN suffix. Any failed/blocked run makes the specimen
blocked/failed (no silent partial specimens). Writes:
  Results/<Study>/03_kraken2_bracken/specimen/<L>/<sample_id>.bracken.tsv
  Results/<Study>/00_manifest/specimen_info/<sample_id>.json
"""
import json, sys
import pandas as pd
from _common import *

LEVELS = ["S", "G", "F", "O", "C", "P"]
a = args()
t, p, deps = task(a.task_id)
study, sid = a.study, t["sample_id"]
root = RESULTS / study
runs = p.get("runs", [])
bad = {k: v for k, v in deps.items() if v["status"] not in ("success", "reused")}
if bad:
    st = {v["status"] for v in bad.values()}
    reason = "; ".join(f"{k.split(':')[-1]}={v['status']}: {str(v['reason'])[:150]}" for k, v in bad.items())
    if st <= {"blocked"}:
        block(f"run(s) blocked: {reason}")
    print(f"REASON\tspecimen\trun(s) not successful: {reason}")
    finish("failed", f"run(s) not successful: {reason}")

info = {"sample_id": sid, "study": study, "relation": p.get("relation"), "runs": runs,
        "duplicates_skipped": p.get("duplicates", {}), "levels": {}, "run_info": {}}
for r in runs:
    info["run_info"][r] = read_kv(root / "00_manifest/run_info" / f"{r}.run_info.tsv")
    if not (root / "status" / f"{r}.done.done").exists() and not info["run_info"][r]:
        finish("failed", f"run {r} has no completion record")
for L in LEVELS:
    frames = []
    for r in runs:
        f = root / "03_kraken2_bracken/bracken" / L / f"{r}.bracken.tsv"
        if not f.exists() or f.stat().st_size == 0:
            finish("failed", f"missing Bracken {L} for run {r}")
        frames.append(pd.read_csv(f, sep="\t"))
    df = pd.concat(frames, ignore_index=True)
    if len(runs) > 1:
        df = (df.groupby(["name", "taxonomy_id", "taxonomy_lvl"], as_index=False)
                [["kraken_assigned_reads", "added_reads", "new_est_reads"]].sum())
        tot = df["new_est_reads"].sum()
        df["fraction_total_reads"] = (df["new_est_reads"] / tot).round(5) if tot > 0 else float("nan")
    out = root / "03_kraken2_bracken/specimen" / L
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"{sid}.bracken.tsv.part", sep="\t", index=False)
    (out / f"{sid}.bracken.tsv.part").rename(out / f"{sid}.bracken.tsv")
    info["levels"][L] = {"features": int(len(df)), "est_reads_total": float(df["new_est_reads"].sum())}


def num(x):
    try:
        return int(float(x))
    except Exception:
        return None


for k in ("fastp_reads_before", "fastp_reads_after", "kraken_classified_fragments", "kraken_unclassified_fragments"):
    vals = [num(info["run_info"][r].get(k)) for r in runs]
    info[k] = sum(vals) if vals and all(v is not None for v in vals) else None
info["kreports"] = [str(root / "03_kraken2_bracken/kraken2_reports" / f"{r}.kreport") for r in runs]
nh = []
for r in runs:
    lay = (root / "02_qc_host_removed/nonhuman_fastq" / f"{r}.layout").read_text().strip()
    nh += ([str(root / f"02_qc_host_removed/nonhuman_fastq/{r}_R1.nonhuman.fastq.gz"),
            str(root / f"02_qc_host_removed/nonhuman_fastq/{r}_R2.nonhuman.fastq.gz")] if lay == "PE"
           else [str(root / f"02_qc_host_removed/nonhuman_fastq/{r}.nonhuman.fastq.gz")])
info["nonhuman_fastq"] = nh
info["upstream_length_evidence"] = sorted({info["run_info"][r].get("upstream_length_evidence", "NA") for r in runs})
info["bracken_read_len"] = sorted({info["run_info"][r].get("bracken_read_len", "NA") for r in runs})
info["finished"] = now()
d = root / "00_manifest/specimen_info"
d.mkdir(parents=True, exist_ok=True)
(d / f"{sid}.json").write_text(json.dumps(info, indent=1))
finish("success", f"{len(runs)} run(s) aggregated ({p.get('relation')})")
