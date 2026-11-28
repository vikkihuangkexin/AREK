#!/usr/bin/env python3
"""Merge and normalise per-specimen HUMAnN outputs of one shotgun study.

Writes Results/<Study>/06_humann/merged/ (method: per-specimen renorm/regroup, then join; humann_merge_lib.py):
  genefamilies / pathabundance (RPK joined; CPM and relab renormalised),
  pathcoverage joined, stratified/unstratified splits, gene families regrouped
  to KO and level-4 EC (CPM, with names), merged MetaPhlAn profiles, and a
  specimen status table (failed/blocked specimens listed, never zero-filled).
"""
import os, shutil, subprocess
import pandas as pd
from _common import *

a = args()
t, p, deps = task(a.task_id)
study = a.study
root = RESULTS / study / "06_humann"
per = root / "per_sample"
ok = [v["sample_id"] for v in deps.values() if v["status"] in ("success", "reused")]
if not ok:
    st = {v["status"] for v in deps.values()}
    if st <= {"blocked"}:
        block("all HUMAnN tasks blocked")
    finish("failed", f"no successful HUMAnN specimen (statuses: {sorted(st)})")
out = root / "merged"
prev = None
if out.exists():
    prev = root / f"merged_previous_{now().replace(':', '')}"
    shutil.move(str(out), str(prev))
# 2026-11-15: per-specimen renorm/regroup, then join (humann_merge_lib.py); the old "join, then renorm the joined table"
# needed ~280 GB for AsnicarF_2021 and was OOM-killed. Joined RPK tables of the previous attempt are reused (hard links)
# when they cover exactly the current specimen set.
import humann_merge_lib as L
threads = int(os.environ.get("STAGE_THREADS", "16"))
try:
    L.merge(study, ok, per, root / "per_sample_regroup", out, root / "_merge_work", threads=max(threads, 4), logf=log,
            reuse_rpk_from=prev)
except RuntimeError as e:
    print(f"REASON\thumann_merge\t{str(e)[:300]}"); sys.exit(1)


def sh(cmd):
    log(cmd)
    r = subprocess.run(f"source {CONDA} && conda activate humann39 && export PYTHONNOUSERSITE=1 && {cmd}", shell=True, executable="/bin/bash")
    if r.returncode != 0:
        print(f"REASON\thumann_merge\tcommand failed: {cmd[:200]}"); sys.exit(1)


mp = sorted(per.glob("*_metaphlan_bugs_list.tsv"))
if mp:
    sh(f"merge_metaphlan_tables.py {' '.join(map(str, mp))} > {out}/{study}_metaphlan_merged.tsv")
rows = [{"sample_id": v["sample_id"], "humann_status": v["status"], "reason": v["reason"] if v["status"] not in ("success", "reused") else ""}
        for v in deps.values()]
pd.DataFrame(rows).to_csv(out / f"{study}_humann_specimen_status.tsv", sep="\t", index=False)
finish("success" if len(ok) == len(deps) else "partial", f"merged {len(ok)}/{len(deps)} specimens")
