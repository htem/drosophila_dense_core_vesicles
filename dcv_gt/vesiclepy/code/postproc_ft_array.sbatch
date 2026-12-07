#!/bin/bash
#SBATCH -J vpy_ft_post
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 6:00:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --array=0-91%200
#SBATCH -o logs/%x_%A_%a.log
#
# Fine-tuned arm: one painted cutout per element (0-45 FAFB, 46-91 BANC): the
# fine-tuned network output (preds/vpyft, from its own held-out fold model) through the same
# watershed x dense-core-filter grid and the same scorer as the zero-shot arm.
# From-scratch arm: PRED=vpyscratch ARM=vesiclepy_scratch sbatch --export=ALL postproc_ft_array.sbatch
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 46 ]; then DS=fafb; IDX=$i; else DS=banc; IDX=$((i - 46)); fi
$CMP/venv/bin/python $CMP/scripts/vpy_postproc.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy \
  --cmp $CMP --dataset $DS --index $IDX --threads 4 --pred-name ${PRED:-vpyft} --arm ${ARM:-vesiclepy_ft} --skip-ours
