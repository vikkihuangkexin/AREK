#!/bin/bash
# tmux runner (function_deep, 2026-11-25 FE-main update): MaAsLin 3 FE counterparts of the HUMAnN sensitivity versions, 8 cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep
R=${CONDA_ROOT}/envs/bats/bin/Rscript; echo $$ > logs/run_fd_fe_humann.pid
step() { echo "[$(date -u +%FT%TZ)] start $1" >> logs/run_fd_fe.log; $R code/fd04_maaslin3.R 8 "$1" >> logs/fd04_maaslin3_fe.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/run_fd_fe.log; }
step '^HUMAnN_pathway_(noPRJEB6337|one_per_subject|cov|cc)_FE$'
step '^HUMAnN_KO_noPRJEB6337_FE$'
step '^HUMAnN_KO_(one_per_subject|cov|cc)_FE$'
echo HUMANN_FE_DONE >> logs/run_fd_fe.log
