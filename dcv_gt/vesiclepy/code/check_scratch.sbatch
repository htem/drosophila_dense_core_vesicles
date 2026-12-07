#!/bin/bash
#SBATCH -J vpy_scratch_check
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -o logs/%x_%j.log
# From-scratch arm: sanity checks (check_scratch.py).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/check_scratch.py
