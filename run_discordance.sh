#!/bin/bash
set -euo pipefail
set -C
export PATH=/data/gusev/ADQTL/envs/adqtl/bin:/usr/bin:/bin
export R_LIBS_USER=/data/gusev/ADQTL/envs/adqtl/lib/R/library
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
src="$(dirname "$0")"
Rscript --vanilla "$src/iReviewFrankThresholdAudit.R" /PHShome/kv1026/p05 thresholds > audit.txt 2>&1 || { tail -30 audit.txt; exit 1; }
Rscript --vanilla "$src/iReviewDiscordance.R" > power.txt 2>&1 || { tail -30 power.txt; exit 1; }
tail -42 power.txt
