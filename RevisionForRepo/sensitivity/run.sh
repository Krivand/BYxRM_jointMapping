#!/bin/bash
set -euo pipefail
export PATH=/data/gusev/ADQTL/envs/adqtl/bin:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export R_LIBS_USER=/data/gusev/ADQTL/envs/adqtl/lib/R/library
set -C
Rscript --vanilla "$(dirname "$0")/$1" > "$2" 2>&1 || { tail -30 "$2"; exit 1; }
tail -15 "$2"
