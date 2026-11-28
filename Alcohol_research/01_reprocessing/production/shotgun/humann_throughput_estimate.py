#!/usr/bin/env python3
"""HUMAnN throughput estimate from the one-specimen pilot (2026-11-08; report only, changes nothing).

Splits the pilot's HUMAnN step timings (humann.log TIMESTAMP lines) into
  * a per-specimen part that scales with the number of species found (custom ChocoPhlAn
    database + bowtie2 index; taken as constant per specimen), and
  * a part that scales with input reads (MetaPhlAn prescreen, nucleotide alignment and its
    post-processing, DIAMOND translated search and post-processing, pathways).
Applies it to the input-read distribution of all pending specimens
(audit/humann_pilot/pending_specimen_reads_estimate.tsv) for slots=4 x 16 threads, and to
alternative settings. Output: audit/humann_pilot/THROUGHPUT_ESTIMATE.{json,md}
"""
import json, re, sys
from pathlib import Path
import numpy as np, pandas as pd

R = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
A = R / "audit/humann_pilot"
rep = json.loads((A / "PILOT_REPORT.json").read_text())
logf = Path(rep["humann_log"]) if rep.get("humann_log") else None
if logf is None or not logf.is_file():
    sid = rep["task_id"].split(":")[-1]; study = rep["task_id"].split(":")[1]
    logf = Path(f"${ALCOHOL_ROOT}/Results/{study}/06_humann/per_sample/{sid}.humann.log")
txt = logf.read_text()
steps = {m.group(1).strip(): int(m.group(2)) for m in re.finditer(r"TIMESTAMP: Completed\s+(.+?)\s+:\s+(\d+)\s+seconds", txt)}
nreads = int(re.search(r"b'(\d+) reads; of these", txt).group(1))
species = int(re.search(r"Total species selected from prescreen: (\d+)", txt).group(1))
species_dep = sum(v for k, v in steps.items() if k in ("custom database creation", "database index"))
reads_dep = sum(v for k, v in steps.items() if k not in ("custom database creation", "database index"))
wall = rep["duration_h"] * 3600
other = max(wall - species_dep - reads_dep, 0)          # concatenation, I/O, stage overhead
per_read = reads_dep / nreads
pend = pd.read_csv(A / "pending_specimen_reads_estimate.tsv", sep="\t")
reads = pend.est_nonhuman_reads.clip(lower=1e5).values


def total_days(slots, fixed_s, per_read_s, reads_arr, speed=1.0):
    t = (fixed_s + per_read_s * reads_arr) / speed
    return float(t.sum() / slots / 86400)


fixed = species_dep + other
base = total_days(4, fixed, per_read, reads)
scen = {
    "baseline slots=4 threads=16": base,
    "slots=6 threads=16 (CPU-bound once shotgun download finishes)": total_days(6, fixed, per_read, reads),
    "slots=8 threads=8 (diamond/bowtie2 parts ~1.6x slower each, 2x parallel)":
        float(((fixed + per_read * reads * 1.6).sum()) / 8 / 86400),
    "subsample to 20M reads (=10M pairs) per specimen": total_days(4, fixed, per_read, np.minimum(reads, 2e7)),
    "subsample to 10M reads (=5M pairs)": total_days(4, fixed, per_read, np.minimum(reads, 1e7)),
    "pre-built full ChocoPhlAn bowtie2 index (--bypass-nucleotide-index), removes per-specimen DB build+index": total_days(4, other, per_read, reads),
    "pre-built index + subsample 20M reads": total_days(4, other, per_read, np.minimum(reads, 2e7)),
}
res = {"pilot_task": rep["task_id"], "pilot_wall_h": rep["duration_h"], "pilot_peak_rss_gib": rep["peak_group_rss_gib"],
       "pilot_input_reads": nreads, "pilot_species": species, "step_seconds": steps,
       "species_dependent_s": species_dep, "reads_dependent_s": reads_dep, "other_s": round(other),
       "reads_dependent_s_per_million_reads": round(per_read * 1e6, 1),
       "pending_specimens": int(len(reads)), "pending_reads_total_G": round(reads.sum() / 1e9, 2),
       "pending_reads_quantiles_M": {str(q): round(float(np.quantile(reads, q)) / 1e6, 1) for q in (0.1, 0.25, 0.5, 0.75, 0.9, 0.99)},
       "share_specimens_over_20M_reads": round(float((reads > 2e7).mean()), 3),
       "scenarios_days": {k: round(v, 1) for k, v in scen.items()},
       "assumptions": ["time of read-dependent steps is linear in input reads (pilot had 10.6M reads; larger inputs may scale slightly worse for DIAMOND)",
                       "species-dependent steps taken as constant per specimen (pilot: %d species)" % species,
                       "pilot ran with machine load ~60-80 (10 concurrent shotgun runs); timings include that contention",
                       "memory: pilot peak RSS %.1f GiB -> 4 slots ~%.0f GiB, 8 slots ~%.0f GiB (of 504 GiB)" % (rep["peak_group_rss_gib"], 4 * rep["peak_group_rss_gib"], 8 * rep["peak_group_rss_gib"])]}
(A / "THROUGHPUT_ESTIMATE.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1, ensure_ascii=False))
