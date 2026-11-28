#!/bin/bash
# tmux runner for DG05b MaAsLin 3 jobs: <ncores> <job regex>; log logs/dg05b.log
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/disease_groups
echo "[$(date -u +%FT%TZ)] start $2 ($1 cores)" >> logs/dg05b_runner.log
${CONDA_ROOT}/envs/bats/bin/Rscript code/dg05b_maaslin3.R "$1" "$2" >> logs/dg05b.log 2>&1
echo "[$(date -u +%FT%TZ)] exit $? $2" >> logs/dg05b_runner.log
