#!/bin/bash
# tmux runner for P08b (MMUPHin batch visualisation), 12 cores, sequential panels
export OMP_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc
echo $$ > logs/p08.pid
for p in gut_16S oral_16S gut_integrated gut_shotgun; do
  echo "[$(date -u +%FT%TZ)] start $p" >> logs/p08.log
  ${CONDA_ROOT}/envs/alcohol/bin/Rscript code/p08b_batch_mmuphin.R batch/$p 12 >> logs/p08.log 2>&1
  echo "[$(date -u +%FT%TZ)] exit $? $p" >> logs/p08.log
done
echo ALL_DONE >> logs/p08.log
