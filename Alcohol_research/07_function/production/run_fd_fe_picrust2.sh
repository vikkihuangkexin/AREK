#!/bin/bash
# tmux runner (function_deep, 2026-11-25 FE-main update): decontaminated PICRUSt2 MaAsLin 3 versions (6 cores), then the
# custom gene-set supplement for both lines under the FE main model, then (after the HUMAnN runner) KO enrichment.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep
R=${CONDA_ROOT}/envs/bats/bin/Rscript; echo $$ > logs/run_fd_fe_picrust2.pid
until grep -q '^EXIT' logs/fd01b.log; do sleep 30; done
grep -q FD01B_DONE logs/fd01b.log || { echo "fd01b failed" >> logs/run_fd_fe.log; exit 1; }
step() { echo "[$(date -u +%FT%TZ)] start $1" >> logs/run_fd_fe.log; $R code/fd04_maaslin3.R 6 "$1" >> logs/fd04_maaslin3_fe_picrust2.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/run_fd_fe.log; }
step '^PICRUSt2_pathway_'
step '^PICRUSt2_KO_all_FE$'
step '^PICRUSt2_KO_one_per_subject_FE$'
step '^PICRUSt2_KO_all$'
step '^PICRUSt2_KO_one_per_subject$'
echo "[$(date -u +%FT%TZ)] start custom supp" >> logs/run_fd_fe.log
python3 code/fd04b_custom_supp_prepare.py >> logs/fd04b_custom_supp_fe.log 2>&1 && $R code/fd04b_custom_supp.R 6 >> logs/fd04b_custom_supp_fe.log 2>&1
echo "[$(date -u +%FT%TZ)] exit $? custom supp" >> logs/run_fd_fe.log
until grep -q HUMANN_FE_DONE logs/run_fd_fe.log; do sleep 60; done
echo "[$(date -u +%FT%TZ)] start enrichment" >> logs/run_fd_fe.log
$R code/fd06_enrichment.R 12 >> logs/fd06_enrichment_fe.log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? enrichment" >> logs/run_fd_fe.log
echo PICRUSTFE_ENRICH_DONE >> logs/run_fd_fe.log
