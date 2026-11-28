#!/usr/bin/env python3
"""Stage C (user 2026-11-15): update config/protocol_lock.json without regenerating it from scratch.
- previous lock archived as config/_backup_<date>/protocol_lock.<ts>.json
- 'code': sha256 of every current .py/.sh/.sbatch/.json file under Scripts/reprocess_4603 (backups, drafts and
  __pycache__ excluded) plus the project scripts used by the route (03A PICRUSt2 entry, split pathways)
- corrected descriptions (status, B01 handled on this server, PRJNA634528 multi-region, HUMAnN on Vista with
  10M-read subsampling, PYTHONNOUSERSITE, memguard, v6 16S as the main 16S route, Bracken read-length rule)
- 'changes_20261115': list of what changed and why
Usage: update_protocol_lock.py [--bracken-rule old|new] [--picrust2-v6 pending|done]
"""
import argparse, hashlib, json, shutil
from datetime import datetime, timezone
from pathlib import Path

RUN = Path("${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106")
CODE = Path("${ALCOHOL_ROOT}/Scripts/reprocess_4603"); SCR = Path("${ALCOHOL_ROOT}/Scripts")
LOCK = RUN / "config/protocol_lock.json"
SKIP = ("_backup", "_draft", "__pycache__")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


ap = argparse.ArgumentParser(); ap.add_argument("--bracken-rule", default="old", choices=["old", "new"])
ap.add_argument("--picrust2-v6", default="pending", choices=["pending", "done"]); a = ap.parse_args()
now = datetime.now(timezone.utc)
j = json.loads(LOCK.read_text())
bk = RUN / f"config/_backup_{now:%Y%m%d}"; bk.mkdir(exist_ok=True)
shutil.copy2(LOCK, bk / f"protocol_lock.{now:%Y%m%dT%H%M%SZ}.json")
old_code = j.get("code", {})
code = {}
for p in sorted(CODE.rglob("*")):
    if p.is_file() and p.suffix in (".py", ".sh", ".sbatch", ".json") and not any(s in str(p) for s in SKIP) and "vssh" not in p.name:
        code[str(p.relative_to(CODE.parent))] = sha(p)
for p in (SCR / "analysis/03A_run_picrust2_functional_16s_with_links.py", CODE / "vista/vssh"):
    code[str(p.relative_to(SCR))] = sha(p)
added = sorted(set(code) - set(old_code)); changed = sorted(k for k in code if k in old_code and code[k] != old_code[k])
removed = sorted(set(old_code) - set(code))
j["code"] = code
j["generated_utc"] = j.get("generated_utc"); j["updated_utc"] = now.isoformat()
j["status"] = "FROZEN_SERVER_SIDE_UPDATED_20261115"
j["note"] = ("Server-side lock for the 4603 reprocessing. B01 (PRJNA575744, PRJNA690835, PRJDB4064, PRJNA634528) is processed on this "
             "server with the same routes (user 2026-11-09), not by Biomni; PMC12255058 is external_asv_table_only.")
r16 = j["routes"]["16S"]
r16["main_route_for_merge"] = ("v6 (user 2026-11-15): Scripts/reprocess_4603/v6_16s/run_v6_16s.py — primer trimming (cutadapt 4.9), "
                               "maxEE 1, fixed truncation per study (v6_study_params.json), vsearch --orient (+ orientation; reverse runs "
                               "reverse-complemented), OTU97, SILVA 138-99; v5 (route above) kept as sensitivity analysis")
r16["functional"] = (r16["functional"].split("; v6 rerun ")[0] + "; v6 rerun " + ("done 2026-11-16 (16 datasets incl. PRJNA867698_fwd; Analysis_v3/01_results/<dataset>_16Sv6/Functional/external_tools/picrust2_out; "
                       "Scripts/reprocess_4603/picrust2_v6.py; v5 outputs unchanged = sensitivity; v5-v6 comparison audit/picrust2_v6_20261115)"
                       if a.picrust2_v6 == "done" else "pending (A2, user confirmation)")
                     + "; every conda activate of picrust2 is followed by export PYTHONNOUSERSITE=1 (2026-11-13, ~/.local numpy/pandas conflict; "
                     "equivalence audit audit/picrust2_nousersite_equivalence_20261113)")
r16["exceptions"]["PRJNA634528"] = ("Ion Torrent multi-region; regions split by read start (b01_region_assign.py); region_used V4 primary, "
                                    "V3 then V6-7 when V4 < 5,000 QC reads (V4 42, V3 2); PICRUSt2 for V4 and V3; regions never clustered together")
r16["exceptions"]["PRJNA575744"] = "Ion Torrent multi-region, same rule (V4 145/145)"
r16["exceptions"]["PRJNA867698"] = ("option a (user 2026-11-15): forward and reverse runs cover different V3-V4 sub-regions (overlap 91-116 bp; "
                                    "audit/v6_16s/orientation_867698). 30 reverse runs: v6 dataset PRJNA867698; 11 forward runs: separate v6 "
                                    "dataset PRJNA867698_fwd (+ reads only, truncation 260, own clustering); combined by sample at genus level; "
                                    "PICRUSt2 run separately per subset, KO/EC/pathway tables combined by sample; metadata column 16S_subregion "
                                    "(V3V4_fwd / V3V4_rev) for sensitivity exclusion")
sh = j["routes"]["shotgun"]
if a.bracken_rule == "new":
    sh["route"] = sh["route"].replace("(read length = nearest k-mer distribution to raw read length)",
                                      "(read length = available k-mer distribution nearest to the post-fastp median read length; user 2026-11-15)")
    sh["bracken_read_length_rule"] = "nearest available distribution (50/75/100/150/200/250/300) to the post-fastp median read length; audit/bracken_readlen_20261115"
else:
    sh["bracken_read_length_rule"] = ("production: nearest available distribution to the raw maximum read length (first 20,000 reads); "
                                      "user 2026-11-15 rule (post-fastp median) evaluated in audit/bracken_readlen_20261115, replacement pending confirmation")
sh["humann"] = ("HUMAnN 3.9 (MetaPhlAn 4.1.1, mpa_vJun23_CHOCOPhlAnSGB_202307, ChocoPhlAn v201901_v31, UniRef90 201901b) on TACC Vista "
                "(vista/humann_batch_v2.sbatch, bowtie2 2.5.4) on host-depleted reads subsampled to 10,000,000 reads (seqtk, seed 4603; "
                "fewer reads kept unchanged); merge per specimen renorm then join (stages/humann_merge_lib.py, 2026-11-15)")
j["runtime_safeguards_20261115"] = {"PYTHONNOUSERSITE": "exported after every conda activate in pipeline scripts",
                                   "memguard": "memguard_20261115_v3.py: pause at MemAvailable < 60 GB; scheduler tasks paused > 30 min terminated to mem_hold and re-queued at > 160 GB"}
j["changes_20261115"] = {"code_added": added, "code_changed": changed, "code_removed_from_lock": removed,
                         "descriptions_corrected": ["status", "note", "routes.16S.main_route_for_merge", "routes.16S.functional", "routes.16S.exceptions",
                                                    "routes.shotgun.bracken_read_length_rule", "routes.shotgun.humann"]}
LOCK.write_text(json.dumps(j, indent=1))
print(f"lock updated; code files {len(code)} (added {len(added)}, changed {len(changed)}, removed {len(removed)}); backup in {bk}")
