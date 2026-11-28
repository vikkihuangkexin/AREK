#!/bin/bash
# tmux runner for P20b (merged cohort MMUPHin + beta), 12 cores, sequential
export OMP_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc
echo $$ > logs/p20b.pid
for spec in "merged_cohort/oral/family skip_mmuphin" "merged_cohort/genus run" "merged_cohort/family run"; do
  set -- $spec
  echo "[$(date -u +%FT%TZ)] start $1" >> logs/p20b.log
  ${CONDA_ROOT}/envs/alcohol/bin/Rscript code/p20b_merged_beta_mmuphin.R $1 12 $2 >> logs/p20b.log 2>&1
  echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/p20b.log
done
echo ALL_DONE >> logs/p20b.log
