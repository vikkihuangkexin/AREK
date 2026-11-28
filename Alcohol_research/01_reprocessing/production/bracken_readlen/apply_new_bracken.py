#!/usr/bin/env python3
"""A1 apply (user approval 2026-11-15): install the recomputed Bracken outputs for runs whose read length changes
under the new rule, after archiving everything that the re-aggregation and study merge will overwrite.

Per study with changed runs (PRJEB76661, SchirmerM_2016):
  archive -> Results/<Study>/_archive_pre_reprocess_20261115_bracken_readlen/
     03_kraken2_bracken/bracken/<L>/<changed run>.bracken.tsv, 03_kraken2_bracken/specimen/<L>/<affected sid>.bracken.tsv,
     00_manifest/run_info/<changed run>.run_info.tsv, 00_manifest/specimen_info/<affected sid>.json,
     00_manifest/specimen_status.tsv, specimen_run_map.tsv, 04_export/, 05_taxonomy/  (+ ARCHIVE_MANIFEST.json, sha256)
  install -> staging run-level Bracken tables copied into 03_kraken2_bracken/bracken/<L>/
  run_info -> bracken_read_len = new value; clean_read_len_median (measured) and bracken_read_len_rule added;
              previous value kept as bracken_read_len_previous
  then: task-id list for orchestrator requeue (specimen_aggregate -> pending, study_merge -> waiting)
Usage: apply_new_bracken.py
"""
import hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path
import pandas as pd

RES = Path("${ALCOHOL_ROOT}/Results")
A = RES / "RUN_Alcohol_4603_Server_20261106/audit/bracken_readlen_20261115"
LEVELS = ["S", "G", "F", "O", "C", "P"]
TAG = "_archive_pre_reprocess_20261115_bracken_readlen"
RULE = "nearest available k-mer distribution to the post-fastp median read length (R1+R2), user 2026-11-15"


def sha(p):
    h = hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()


d = pd.read_csv(A / "run_decision.tsv", sep="\t")
ch = d[d.changed]
agg_ids, merge_ids = [], []
for study, g in ch.groupby("study"):
    root = RES / study; arc = root / TAG
    if arc.exists():
        raise SystemExit(f"{arc} exists; refusing to overwrite an archive")
    runs = set(g.run)
    sids = []
    for f in sorted((root / "00_manifest/specimen_info").glob("*.json")):
        j = json.loads(f.read_text())
        if set(j["runs"]) & runs:
            sids.append(j["sample_id"])
    files = []
    for L in LEVELS:
        files += [root / "03_kraken2_bracken/bracken" / L / f"{r}.bracken.tsv" for r in runs]
        files += [root / "03_kraken2_bracken/specimen" / L / f"{s}.bracken.tsv" for s in sids]
    files += [root / "00_manifest/run_info" / f"{r}.run_info.tsv" for r in runs]
    files += [root / "00_manifest/specimen_info" / f"{s}.json" for s in sids]
    files += [root / "00_manifest/specimen_status.tsv", root / "00_manifest/specimen_run_map.tsv"]
    files += [p for dname in ("04_export", "05_taxonomy") for p in (root / dname).rglob("*") if p.is_file()]
    man = []
    for f in files:
        dst = arc / f.relative_to(root); dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dst); man.append({"file": str(f.relative_to(root)), "sha256": sha(dst)})
    (arc / "ARCHIVE_MANIFEST.json").write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "reason": "Bracken read-length rule change (A1)",
                                                         "runs_changed": sorted(runs), "specimens_affected": sids, "files": man}, indent=1))
    for L in LEVELS:
        for r in runs:
            shutil.copy2(A / "staging" / study / "bracken" / L / f"{r}.bracken.tsv", root / "03_kraken2_bracken/bracken" / L / f"{r}.bracken.tsv")
    for r in g.itertuples():
        f = root / "00_manifest/run_info" / f"{r.run}.run_info.tsv"
        kv = [l.rstrip("\n").split("\t", 1) for l in f.read_text().splitlines() if "\t" in l]
        kv = [(k, v) for k, v in kv if k not in ("bracken_read_len", "bracken_read_len_previous", "clean_read_len_median", "bracken_read_len_rule")]
        kv += [("bracken_read_len", str(int(r.new_bracken_read_len))), ("bracken_read_len_previous", str(int(r.old_bracken_read_len))),
               ("clean_read_len_median", str(r.clean_median_measured)), ("bracken_read_len_rule", RULE)]
        f.write_text("".join(f"{k}\t{v}\n" for k, v in kv))
    agg_ids += [f"specimen_aggregate:{study}:{s}" for s in sids]
    merge_ids.append(f"study_merge:{study}")
    print(f"{study}: archived {len(man)} files to {arc}; installed {len(runs)} runs x 6 levels; {len(sids)} specimens to re-aggregate")
(A / "requeue_specimen_aggregate.txt").write_text("\n".join(agg_ids) + "\n")
(A / "requeue_study_merge.txt").write_text("\n".join(merge_ids) + "\n")
print(f"requeue lists: {len(agg_ids)} specimen_aggregate, {merge_ids}")
