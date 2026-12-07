#!/bin/bash
#SBATCH -J vpy_kmdcheck
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.log
#
# Gate: our saved held-out maps must reproduce KMD's pooled CV voxel P/R.
set -uo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
for DS in fafb banc; do
  $CMP/venv/bin/python $CMP/scripts/score_dcv_pr.py --check-kmd --kmd-repo $KD --cmp $CMP --dataset $DS
  echo "check $DS rc=$?"
done
