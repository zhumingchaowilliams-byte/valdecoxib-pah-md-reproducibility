#!/bin/bash
# usage: bash runR_renv.sh <script.R> [args...]
source /home/user/miniconda3/etc/profile.d/conda.sh
conda activate renv
export PATH=/home/user/miniconda3/envs/renv/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
script=$1; shift
Rscript "$script" "$@"
