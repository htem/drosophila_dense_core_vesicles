#!/bin/bash
#SBATCH -J vpy_scratch_score
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 3:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.log
#
# From-scratch arm, after postproc_ft_array.sbatch (PRED=vpyscratch) has finished:
#  1. KMD-instancing control on the from-scratch foreground channel (vpy_postproc_controls.py
#     --kmdinst-only), pooled beside ours (aggregate_controls.py -> summary_scratch_kmdinst/);
#  2. VesiclePy's own watershed arms pooled beside ours and zero-shot (aggregate_ft.py ->
#     summary_scratch/scratch_*.csv), plus the training table (wall time, GPU, checkpoint).
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
PY=$CMP/venv/bin/python
for DS in fafb banc; do
  $PY $CMP/scripts/vpy_postproc_controls.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS \
    --all --kmdinst-only --threads 1 --pred-name vpyscratch --arm vesiclepy_scratch
done
$PY $CMP/scripts/aggregate_controls.py --cmp $CMP --sub per_cutout_controls_kmdinst --preds vpyscratch \
  --out-name summary_scratch_kmdinst
$PY $CMP/scripts/aggregate_ft.py --cmp $CMP --pred-name vpyscratch --arm vesiclepy_scratch --tag scratch \
  --out-name summary_scratch --prefix scratch
