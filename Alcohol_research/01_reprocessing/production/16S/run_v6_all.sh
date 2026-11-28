#!/usr/bin/env bash
# Run the 16S v6 route for all S01/S03 16S studies, one study at a time, at idle priority
# (nice 19 / ionice idle, 4 worker processes) so shotgun_run and HUMAnN keep priority.
# PRJNA634528 stays blocked (multi-region). Finished studies (16S_v6/V6_DONE) are skipped.
# Afterwards writes the v5-vs-v6 comparison (audit/v6_16s/compare/).
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
C=${ALCOHOL_ROOT}/Scripts/reprocess_4603/v6_16s
source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate alcohol
mkdir -p $R/logs/v6_16s
for S in PRJNA525701 PRJNA698746 PRJNA378267 PRJNA1065830 PRJNA867698 PRJNA529415 PRJNA434300 PRJNA434312 PRJNA895096; do
  [[ -f ${ALCOHOL_ROOT}/Results/$S/16S_v6/V6_DONE ]] && { echo "[$(date -u +%FT%TZ)] $S done; skip"; continue; }
  echo "[$(date -u +%FT%TZ)] start $S"
  nice -n 19 ionice -c 3 python3 $C/run_v6_16s.py --study $S --threads 4 > $R/logs/v6_16s/$S.log 2>&1
  echo "[$(date -u +%FT%TZ)] $S exit $?"
done
nice -n 19 python3 $C/compare_v5_v6.py > $R/logs/v6_16s/compare_v5_v6.log 2>&1
echo "[$(date -u +%FT%TZ)] compare exit $?"
