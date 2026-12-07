#!/bin/bash
#SBATCH -J vpy_ctrl
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 10:00:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --array=0-183%200
#SBATCH -o logs/%x_%A_%a.log
#
# Review controls (vpy_postproc_controls.py): one element per (model, cutout).
# 0-91 zero-shot (preds/vpy), 92-183 fine-tuned (preds/vpyft); within each block 0-45 FAFB,
# 46-91 BANC. Pilot: sbatch --array=0 with EXTRA=--small-grid.
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 92 ]; then PRED=vpy; ARM=vesiclepy; j=$i; else PRED=vpyft; ARM=vesiclepy_ft; j=$((i - 92)); fi
if [ "$j" -lt 46 ]; then DS=fafb; IDX=$j; else DS=banc; IDX=$((j - 46)); fi
$CMP/venv/bin/python $CMP/scripts/vpy_postproc_controls.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy \
  --cmp $CMP --dataset $DS --index $IDX --threads 4 --pred-name $PRED --arm $ARM ${EXTRA:-}
