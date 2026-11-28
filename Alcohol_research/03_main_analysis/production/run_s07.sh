#!/bin/bash
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONNOUSERSITE=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z
echo $$ > logs/s07.pid
${CONDA_ROOT}/envs/alcohol/bin/python3 code/s07_prediction.py > logs/s07_prediction.log 2>&1
echo "EXIT=$?" >> logs/s07_prediction.log
