#!/bin/bash
# tmux runner for DG03 (MMUPHin + beta per comparison x level); 4 jobs at a time x 3 workers (<= 12 cores).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/disease_groups
R=${CONDA_ROOT}/envs/alcohol/bin/Rscript; MC=../merged_cohort
echo $$ > logs/dg03.pid
run() { echo "[$(date -u +%FT%TZ)] start $1" >> logs/dg03.log; $R code/dg03_mmuphin_beta.R "$1" "$2" 3 > logs/dg03_$(echo $1 | tr / _).log 2>&1; echo "[$(date -u +%FT%TZ)] exit $? $1" >> logs/dg03.log; }
jobs=()
for lev in genus family; do
  for c in AUD_vs_HEALTH ALD_vs_HEALTH POP_vs_HEALTH ALD_vs_AUD AUD_vs_POP; do jobs+=("taxa/$c/$lev $MC/$lev/matrix"); done
  jobs+=("taxa/oral_POP_vs_HEALTH/$lev $MC/oral/$lev/matrix")
done
i=0
for j in "${jobs[@]}"; do
  run $j &
  i=$((i+1)); if (( i % 4 == 0 )); then wait; fi
done
wait
echo DG03_ALL_DONE >> logs/dg03.log
