#!/bin/bash
#SBATCH -J vpy_ft_agg
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o logs/%x_%j.log
# Fine-tuned arm: pool beside zero-shot and ours (aggregate_ft.py).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/aggregate_ft.py --cmp $CMP
