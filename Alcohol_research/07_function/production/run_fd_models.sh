#!/bin/bash
# tmux runner (function_deep): MaAsLin 3 jobs in priority order (12 cores), then KO enrichment; <= 12 cores here,
# cross-validation runs in a separate session with 3 cores (total <= 15). BLAS single-threaded.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep
R=${CONDA_ROOT}/envs/bats/bin/Rscript; echo $$ > logs/run_fd_models.pid
step() { echo "[$(date -u +%FT%TZ)] start $1" >> logs/run_fd_models.log; $R code/fd04_maaslin3.R 12 "$1" >> logs/fd04_maaslin3.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/run_fd_models.log; }
step '^PICRUSt2_'
step '^HUMAnN_pathway_'
step '^HUMAnN_KO_(all|noPRJEB6337|pop3|pop3_FE|all_FE)$'
echo "[$(date -u +%FT%TZ)] start enrichment" >> logs/run_fd_models.log
$R code/fd06_enrichment.R 12 >> logs/fd06_enrichment.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? enrichment" >> logs/run_fd_models.log
step '^HUMAnN_KO_(one_per_subject|cov|cc)$'
echo MODELS_ALL_DONE >> logs/run_fd_models.log
