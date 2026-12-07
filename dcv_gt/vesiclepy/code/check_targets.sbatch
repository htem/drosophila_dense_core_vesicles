#!/bin/bash
#SBATCH -J vpy_ft_tchk
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:20:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o logs/%x_%j.log
# Re-render the fine-tune target checks from the files on disk (by eye).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
for pair in fafb:dcvsoma34 fafb:dcvsoma51 banc:bancdcvsoma001 banc:bancdcvsoma000; do
  $CMP/venv/bin/python $CMP/scripts/prep_ft_data.py --kmd-repo $KD --cmp $CMP --dataset ${pair%%:*} --check-only ${pair##*:} 2>&1 | grep -v "Warning\|remove_small_holes"
done
