#!/bin/bash
# tmux runner (function_deep): ALDEx2 + LinDA cross-validation, 3 cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep
echo $$ > logs/run_fd_crossval.pid
${CONDA_ROOT}/envs/bats/bin/Rscript code/fd05_crossval.R 3 >> logs/fd05_crossval.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? CROSSVAL_RUNNER_DONE" >> logs/fd05_crossval.log
