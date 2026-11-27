#!/bin/bash
#SBATCH -J vpy_scratch
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 30:00:00
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%A_%a.log
#
# ROADMAP §766 from-scratch arm: one CV fold per element (0-4 FAFB f0-f4, 5-9 BANC f0-f4), each
# train_fold.sbatch with random init, VesiclePy's from-scratch solver (lr 0.02, batch 96,
# warm-up 1000) for our v2 budget of 24,000 iterations, then held-out inference -> preds/vpyscratch.
# Pilot was element 0 as a single job (60273632). Submit the rest with --array=1-9%7.
set -euo pipefail
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 5 ]; then export DS=fafb FOLD=$i; else export DS=banc FOLD=$((i - 5)); fi
export ITERS=24000 LR=0.02 BATCH=96 WARMUP=1000 SAVE=1000 TAG=scratch INIT=random PRED=vpyscratch
bash /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/scripts/train_fold.sbatch
