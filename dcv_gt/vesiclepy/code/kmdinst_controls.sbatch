#!/bin/bash
#SBATCH -J vpy_kmdinst
#SBATCH -p priority
#SBATCH -A wilson
#SBATCH -t 1:30:00
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -o logs/%x_%j.log
#
# Instancing control, one job (< 1.5 h): KMD's instancing on VesiclePy's foreground channel for every cutout of both models and
# both datasets, then pooling. The full control array (postproc_controls_array.sbatch) writes the
# same kmdinst rows together with the extended watershed grid.
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
for spec in vpy:vesiclepy:fafb vpy:vesiclepy:banc vpyft:vesiclepy_ft:fafb vpyft:vesiclepy_ft:banc; do
  IFS=: read -r PRED ARM DS <<< "$spec"
  $CMP/venv/bin/python $CMP/scripts/vpy_postproc_controls.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy \
    --cmp $CMP --dataset $DS --all --kmdinst-only --threads 1 --pred-name $PRED --arm $ARM
done
$CMP/venv/bin/python $CMP/scripts/aggregate_controls.py --cmp $CMP --sub per_cutout_controls_kmdinst
