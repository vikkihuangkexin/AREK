#!/usr/bin/env python3
"""A3 (user 2026-11-16): verify the 20 full-depth HUMAnN runs and compare them with the production 10M-read subsample.

verify  per specimen: DONE (exit_code 0, HUMAnN end record), outputs present and non-empty, no error lines in the
        HUMAnN log or the batch job logs, reads processed (bowtie2 nucleotide search line in the HUMAnN log; MetaPhlAn
        '#N reads processed') vs the full-depth input (full_depth_input_manifest.tsv) and vs the subsample record.
regroup full-depth gene families -> KO (humann_regroup_table uniref90_ko, same as production) into full_depth_regroup/
compare per specimen, pathways (unstratified pathabundance) and KO (unstratified regrouped gene families), relative
        abundance with UNMAPPED / UNINTEGRATED / UNGROUPED removed: Spearman over the union (absent = 0), Spearman over
        features detected in both, Bray-Curtis, features detected in each, only in full depth, only in the subsample;
        detection of full-depth features in the subsample by full-depth relative-abundance bin.
Outputs in audit/humann_sensitivity/: full_depth_verification.tsv, full_vs_subsample_by_specimen.tsv,
        full_vs_subsample_detection_by_abundance_bin.tsv, FULL_VS_SUBSAMPLE_SUMMARY.json
Usage: sens_compare.py
"""
import json, os, re, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

R = Path("${ALCOHOL_ROOT}/Results"); AUD = R / "RUN_Alcohol_4603_Server_20261106/audit/humann_sensitivity"
FD = AUD / "full_depth"; RG = AUD / "full_depth_regroup"; RG.mkdir(exist_ok=True)
HB = "${CONDA_ROOT}/envs/humann39/bin"; ENV = dict(os.environ, PYTHONNOUSERSITE="1")
SPECIAL = {"UNMAPPED", "UNINTEGRATED", "UNGROUPED"}
ERR = re.compile(r"(ERROR|CRITICAL|Traceback|Killed|out of memory|oom-kill|Segmentation fault|CANCELLED|DUE TO TIME LIMIT)", re.I)
BINS = [0, 1e-6, 1e-5, 1e-4, 1e-3, 1.01]; BLAB = ["<1e-6", "1e-6-1e-5", "1e-5-1e-4", "1e-4-1e-3", ">=1e-3"]

spec = pd.read_csv(AUD / "sensitivity_specimens.tsv", sep="\t", dtype=str)
man = pd.read_csv(AUD / "full_depth_input_manifest.tsv", sep="\t", dtype=str)
reads_in = man.groupby("sample_id").agg(reads_specimen=("reads_specimen", "first"), reads_files=("reads_file", lambda v: sum(int(x) for x in v)),
                                        batch=("batch", "first"))


def bowtie2_reads(log):
    m = re.search(r"b'(\d+) reads; of these", open(log, errors="replace").read())
    return int(m.group(1)) if m else None


def mpa_reads(f):
    for line in open(f):
        if line.startswith("#") and "reads processed" in line:
            return int(line[1:].split()[0])


def errors(f):
    return [l.strip()[:200] for l in open(f, errors="replace") if ERR.search(l) and "UserWarning" not in l]


# ------------------------------------------------------------------ verify
rows = []
joblogs = {b: list((FD / f"_logs_{b}").glob("*")) for b in reads_in.batch.unique()}
joberr = {b: [e for f in fs if f.is_file() for e in errors(f)] for b, fs in joblogs.items()}
for r in spec.itertuples():
    sid, st = r.sample_id, r.Study; d = FD / sid; prod = R / st / "06_humann/per_sample"
    done = dict(l.rstrip("\n").split("\t", 1) for l in open(d / "DONE")) if (d / "DONE").exists() else {}
    files = {k: d / f"{sid}_{k}.tsv" for k in ("genefamilies", "pathabundance", "pathcoverage", "metaphlan_bugs_list")}
    log = d / f"{sid}.humann.log"
    ok_files = all(f.exists() and f.stat().st_size > 0 for f in files.values()) and log.exists()
    ri = reads_in.loc[sid]
    bt_full, bt_sub = bowtie2_reads(log), bowtie2_reads(prod / f"{sid}.humann.log")
    mp_full, mp_sub = mpa_reads(files["metaphlan_bugs_list"]), mpa_reads(prod / f"{sid}_metaphlan_bugs_list.tsv")
    le = errors(log)
    rows.append(dict(sample_id=sid, study=st, batch=ri.batch, exit_code=done.get("exit_code"), log_end_record=done.get("log_end_record"),
                     seconds=int(done.get("seconds", 0)), hours=round(int(done.get("seconds", 0)) / 3600, 2), peak_rss_gb=round(int(done.get("peak_tree_rss_kb", 0)) / 2**20, 1),
                     outputs_complete=ok_files, log_error_lines=len(le), log_error_example=le[0] if le else "",
                     batch_log_error_lines=len(joberr[ri.batch]),
                     reads_full_depth_input=int(ri.reads_specimen), reads_input_files=ri.reads_files, reads_humann_processed_full=bt_full,
                     full_reads_equal_input=bt_full == int(ri.reads_specimen) == ri.reads_files,
                     reads_humann_processed_subsample=bt_sub, metaphlan_reads_full=mp_full, metaphlan_reads_subsample=mp_sub,
                     metaphlan_fraction_full=round(mp_full / bt_full, 5) if mp_full and bt_full else None,
                     metaphlan_fraction_subsample=round(mp_sub / bt_sub, 5) if mp_sub and bt_sub else None))
ver = pd.DataFrame(rows); ver.to_csv(AUD / "full_depth_verification.tsv", sep="\t", index=False)
print(ver[["sample_id", "batch", "exit_code", "hours", "outputs_complete", "log_error_lines", "reads_full_depth_input", "reads_humann_processed_full",
           "full_reads_equal_input", "reads_humann_processed_subsample", "metaphlan_fraction_full", "metaphlan_fraction_subsample"]].to_string(index=False))
print("batch log error lines:", {b: len(v) for b, v in joberr.items()}, {b: v[:2] for b, v in joberr.items() if v})


# ------------------------------------------------------------------ regroup full depth to KO
def regroup(sid):
    o = RG / f"{sid}_genefamilies_ko.tsv"
    if not o.exists():
        r = subprocess.run([f"{HB}/humann_regroup_table", "-i", str(FD / sid / f"{sid}_genefamilies.tsv"), "-g", "uniref90_ko", "-o", str(o) + ".tmp"],
                           env=ENV, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{sid}: regroup failed {r.stderr[-400:]}")
        os.replace(str(o) + ".tmp", o)
    return o


with ThreadPoolExecutor(8) as ex:
    list(ex.map(regroup, spec.sample_id))


# ------------------------------------------------------------------ compare
def unstrat(f):
    s = {}
    with open(f) as h:
        next(h)
        for line in h:
            k, v = line.rstrip("\n").split("\t")[:2]
            if "|" in k or k in SPECIAL:
                continue
            s[k.split(": ", 1)[0]] = float(v)
    s = pd.Series(s, dtype=float)
    return s[s > 0]


cmp_rows, bin_rows = [], []
for r in spec.itertuples():
    sid, st = r.sample_id, r.Study; prod = R / st / "06_humann"
    pairs = {"pathway": (FD / sid / f"{sid}_pathabundance.tsv", prod / "per_sample" / f"{sid}_pathabundance.tsv"),
             "KO": (RG / f"{sid}_genefamilies_ko.tsv", prod / "per_sample_regroup" / f"{sid}_genefamilies_ko.tsv")}
    for kind, (ff, fs) in pairs.items():
        a, b = unstrat(ff), unstrat(fs)
        u = a.index.union(b.index); x = a.reindex(u, fill_value=0); y = b.reindex(u, fill_value=0)
        rx, ry = x / x.sum(), y / y.sum()
        both = (x > 0) & (y > 0)
        only_full = (x > 0) & (y == 0); only_sub = (y > 0) & (x == 0)
        cmp_rows.append(dict(sample_id=sid, study=st, group=r.group, kind=kind,
                             spearman_union=round(spearmanr(rx, ry).correlation, 4), spearman_shared=round(spearmanr(rx[both], ry[both]).correlation, 4),
                             bray_curtis=round(float((rx - ry).abs().sum() / 2), 4),
                             n_full=int((x > 0).sum()), n_subsample=int((y > 0).sum()), n_shared=int(both.sum()),
                             n_only_full=int(only_full.sum()), n_only_subsample=int(only_sub.sum()),
                             pct_full_detected_in_subsample=round(100 * both.sum() / (x > 0).sum(), 2),
                             only_full_relab_sum=float(rx[only_full].sum()), only_full_relab_median=float(rx[only_full].median()) if only_full.any() else 0.0,
                             only_full_relab_max=float(rx[only_full].max()) if only_full.any() else 0.0,
                             only_sub_relab_sum=float(ry[only_sub].sum()), only_sub_relab_max=float(ry[only_sub].max()) if only_sub.any() else 0.0))
        cut = pd.cut(rx[x > 0], BINS, labels=BLAB, right=False)
        for lab in BLAB:
            idx = cut.index[cut == lab]
            bin_rows.append(dict(sample_id=sid, kind=kind, full_relab_bin=lab, n_full=len(idx), n_detected_in_subsample=int((y[idx] > 0).sum())))
c = pd.DataFrame(cmp_rows); c.to_csv(AUD / "full_vs_subsample_by_specimen.tsv", sep="\t", index=False)
bn = pd.DataFrame(bin_rows); bn.to_csv(AUD / "full_vs_subsample_detection_by_abundance_bin.tsv", sep="\t", index=False)
summ = {"verification": {"specimens": len(ver), "outputs_complete": int(ver.outputs_complete.sum()), "exit_code_0": int((ver.exit_code == "0").sum()),
                         "full_reads_equal_input": int(ver.full_reads_equal_input.sum()), "log_error_lines_total": int(ver.log_error_lines.sum()),
                         "batch_log_error_lines": {b: len(v) for b, v in joberr.items()},
                         "hours_by_batch": ver.groupby("batch").hours.agg(["min", "max", "sum"]).round(2).to_dict("index")}}
for kind, g in c.groupby("kind"):
    q = lambda s: {"median": round(float(s.median()), 4), "min": round(float(s.min()), 4), "max": round(float(s.max()), 4)}
    b = bn[bn.kind == kind].groupby("full_relab_bin", sort=False)[["n_full", "n_detected_in_subsample"]].sum()
    b["pct_detected"] = (100 * b.n_detected_in_subsample / b.n_full).round(2)
    summ[kind] = {"spearman_union": q(g.spearman_union), "spearman_shared": q(g.spearman_shared), "bray_curtis": q(g.bray_curtis),
                  "n_full": q(g.n_full), "n_subsample": q(g.n_subsample), "pct_full_detected_in_subsample": q(g.pct_full_detected_in_subsample),
                  "n_only_full": q(g.n_only_full), "n_only_subsample": q(g.n_only_subsample), "only_full_relab_sum": q(g.only_full_relab_sum),
                  "only_full_relab_max": q(g.only_full_relab_max), "detection_by_full_depth_relab_bin": b.reset_index().to_dict("records")}
    print(f"== {kind}\n" + g[["sample_id", "spearman_union", "spearman_shared", "bray_curtis", "n_full", "n_subsample", "n_only_full", "n_only_subsample",
                               "pct_full_detected_in_subsample", "only_full_relab_sum"]].to_string(index=False) + "\n" + b.to_string())
(AUD / "FULL_VS_SUBSAMPLE_SUMMARY.json").write_text(json.dumps(summ, indent=1, default=str))
