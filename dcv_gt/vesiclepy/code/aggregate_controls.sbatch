#!/bin/bash
#SBATCH -J vpy_ctrl_agg
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.log
# Review controls: pool beside our arm (aggregate_controls.py).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/aggregate_controls.py --cmp $CMP
