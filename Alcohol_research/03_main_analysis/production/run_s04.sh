#!/bin/bash
# tmux runner for step 4b: vegan PERMANOVA/betadisper + MMUPHin per beta directory, 12 cores each, sequential.
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z
echo $$ > logs/s04.pid
for d in $(ls -d results/*/*/*/beta | sort); do
  echo "[$(date -u +%FT%TZ)] start $d" >> logs/s04b_beta.log
  ${CONDA_ROOT}/envs/alcohol/bin/Rscript code/s04b_beta_mmuphin.R "$d" 12 >> logs/s04b_beta.log 2>&1
  echo "[$(date -u +%FT%TZ)] exit $? $d" >> logs/s04b_beta.log
done
echo "ALL_DONE" >> logs/s04b_beta.log
