#!/usr/bin/env bash
# One-off (2026-11-08): after the PRJNA895096 rerun, rerun PRJNA867698 and regenerate the v5/v6 comparison. Idle priority.
R=${ALCOHOL_ROOT}/Results/RUN_Alcohol_4603_Server_20261106
cd ${ALCOHOL_ROOT}/Scripts/reprocess_4603/v6_16s
source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate alcohol
while tmux has-session -t alc4603_v6_895096 2>/dev/null; do sleep 60; done
nice -n 19 ionice -c 3 python3 run_v6_16s.py --study PRJNA867698 --threads 4 > $R/logs/v6_16s/PRJNA867698.rerun_20261108.log 2>&1
echo "867698 exit $?"
cp -p $R/audit/v6_16s/compare/COMPARE_V5_V6_zh.md $R/audit/v6_16s/compare/COMPARE_V5_V6_zh.before_rerun_20261108.md
nice -n 19 python3 compare_v5_v6.py > $R/logs/v6_16s/compare_v5_v6.rerun_20261108.log 2>&1
echo "compare exit $?"; echo V6_RERUNS_COMPLETE
