#!/bin/bash
# tmux runner (function_deep, 2026-11-25 FE-main update): LinDA ~ Case + Study for HUMAnN (ALDEx2 HUMAnN already
# ~ Case + Study, kept), then ALDEx2 + LinDA on the decontaminated PICRUSt2 tables. 2 cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep
R=${CONDA_ROOT}/envs/bats/bin/Rscript; echo $$ > logs/run_fd_fe_crossval.pid
$R code/fd05_crossval.R 2 '^HUMAnN_' >> logs/fd05_crossval_fe.log 2>&1
until grep -q '^EXIT' logs/fd01b.log; do sleep 30; done
grep -q FD01B_DONE logs/fd01b.log && $R code/fd05_crossval.R 2 '^PICRUSt2_' >> logs/fd05_crossval_fe.log 2>&1
echo "[$(date -u +%FT%TZ)] exit $? CROSSVAL_FE_DONE" >> logs/fd05_crossval_fe.log
