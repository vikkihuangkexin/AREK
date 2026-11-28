#!/usr/bin/env bash
# Wait for the HUMAnN one-specimen pilot report; only if every check passed, back up and
# regenerate config/protocol_lock.json (user requirement 2026-11-08, item 8). Logs to logs/lock_after_pilot.log.
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
C=${ALCOHOL_ROOT}/Scripts/reprocess_4603
REP=$R/audit/humann_pilot/PILOT_REPORT.json
until [[ -s "$REP" ]]; do sleep 60; done
sleep 120   # let the watcher restore slots.humann=4 first so the lock records the final parameters
source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate alcohol
pass=$(python3 -c "import json;print(json.load(open('$REP')).get('all_checks_pass'))")
ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
if [[ "$pass" == "True" ]]; then
  cp -p $R/config/protocol_lock.json $R/config/_backup_20261108/protocol_lock.json.before_regen_$(date -u +%Y%m%dT%H%M%SZ)
  python3 $C/write_protocol_lock.py && sha=$(sha256sum $R/config/protocol_lock.json | cut -c1-16)
  echo "[$ts] pilot passed; protocol_lock.json regenerated sha256 ${sha}" 
  echo "- $ts [lock_after_pilot.sh, automatic] HUMAnN pilot passed -> config/protocol_lock.json regenerated (backup config/_backup_20261108/protocol_lock.json.before_regen_*; new sha256 ${sha}…): HUMAnN DB fingerprints (vJun23 index, ChocoPhlAn v201901_v31, UniRef90 201901b, utility mapping, _flags), new 16S PICRUSt2 rule and shotgun count rule, current code hashes." >> $R/TASK_CONTEXT.md
else
  echo "[$ts] pilot did not pass ($pass); lock NOT regenerated"
  echo "- $ts [lock_after_pilot.sh, automatic] HUMAnN pilot did not pass; protocol_lock.json NOT regenerated (see audit/humann_pilot/PILOT_REPORT.md)" >> $R/TASK_CONTEXT.md
fi
