#!/usr/bin/env bash
# Start the scheduler loop (meant to run inside tmux session alc4603_sched).
# Restarts the loop automatically if it crashes; exits when a STOP was requested.
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
source ${CONDA_ROOT}/etc/profile.d/conda.sh
conda activate alcohol
cd ${ALCOHOL_ROOT}/Scripts/reprocess_4603
while true; do
  python3 orchestrator.py run >> "$R/logs/scheduler.log" 2>&1
  rc=$?
  echo "[$(date -Is)] scheduler exited rc=$rc" >> "$R/logs/scheduler.log"
  [[ -f "$R/state/STOP_ACK" || $rc -eq 0 ]] && break
  sleep 60
done
