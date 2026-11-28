#!/bin/bash
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 PYTHONNOUSERSITE=1
cd ${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z
echo $$ > logs/s06.pid
${CONDA_ROOT}/envs/alcohol/bin/python3 code/s06_function.py > logs/s06_function.log 2>&1
echo "EXIT=$?" >> logs/s06_function.log
