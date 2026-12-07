#!/bin/bash
#SBATCH -J vpy_ft_prep
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.log
#
# Fine-tuned arm: instance labels + valid masks for all 46 + 46 painted soma
# cutouts, and one target-check PNG per dataset (prep_ft_data.py).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
for DS in fafb banc; do
  $CMP/venv/bin/python $CMP/scripts/prep_ft_data.py --kmd-repo $KD --cmp $CMP --dataset $DS
done
