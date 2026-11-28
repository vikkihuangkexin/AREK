#!/bin/bash
export OMP_NUM_THREADS=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z
echo $$ > logs/s04.pid
for d in results/gut_16S/cirrhosis_vs_fatty_liver_ALD/16S_v6/beta results/gut_shotgun/ALD_vs_health/bracken/beta results/gut_shotgun/AUD_or_ALD_vs_health/bracken/beta results/oral_16S/alcohol_vs_health/16S_v6/beta; do
  echo "[$(date -u +%FT%TZ)] start $d" >> logs/s04b_beta.log
  ${CONDA_ROOT}/envs/alcohol/bin/Rscript code/s04b_beta_mmuphin.R "$d" 12 >> logs/s04b_beta.log 2>&1; rc=$?
  echo "[$(date -u +%FT%TZ)] exit $rc $d" >> logs/s04b_beta.log
done
echo "ALL_DONE" >> logs/s04b_beta.log
