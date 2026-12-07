#!/bin/bash
#SBATCH -J vpy_gtinv
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o logs/%x_%j.log
# Inventory of the 92 cross-validated soma GT cutouts. Read-only on KMD's tree.
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
"${DCV_BASE_PYTHON:-python3}" "$CMP/scripts/inspect_gt.py" \
  ${DCV_DETECTOR_ROOT:-/path/to/banc_dcv} "$CMP/gt_inventory.csv"
