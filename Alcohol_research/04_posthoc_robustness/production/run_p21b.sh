#!/bin/bash
# tmux runner for P21b (MMUPHin with technical covariates + beta before/after): oral family, then gut genus and
# family in parallel with 7 workers each (<= 14 cores); BLAS single-threaded.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc
R=${CONDA_ROOT}/envs/alcohol/bin/Rscript; COV=merged_cohort/tech/m1b_covariates_gut.tsv
echo $$ > logs/p21b.pid
run() { echo "[$(date -u +%FT%TZ)] start $1" >> logs/p21b.log; $R code/p21b_batch_corrected_beta.R "$@" >> logs/p21b_$(basename $1).$(basename $(dirname $1)).log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/p21b.log; }
run merged_cohort/oral/family 12
run merged_cohort/genus 7 $COV &
run merged_cohort/family 7 $COV &
wait
echo ALL_DONE >> logs/p21b.log
