#!/bin/bash
#SBATCH -J vpy_ft_train
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 5:00:00
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 fine-tuned arm, ONE CV fold: fine-tune ves_seg from VesiclePy's released
# checkpoint on the fold's training cutouts (train_ft.py), then infer its held-out test fold
# with the chosen checkpoint (predict_vesiclepy.py --pred-name vpyft).
# Usage: DS=fafb FOLD=0 ITERS=20000 LR=0.002 BATCH=32 SAVE=1000 TAG=ft sbatch train_fold.sbatch
# From scratch (same data, random init): DS=fafb FOLD=0 ITERS=24000 LR=0.02 BATCH=96 WARMUP=1000 SAVE=1000 \
#   TAG=scratch INIT=random PRED=vpyscratch sbatch -t 24:00:00 -J vpy_scratch train_fold.sbatch
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=$CMP/venv/bin/python
S=$CMP/scripts
TAG=${TAG:-ft}
nvidia-smi --query-gpu=name,memory.total --format=csv
$PY $S/train_ft.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --fold $FOLD \
  --iterations $ITERS --lr $LR --batch $BATCH --save $SAVE --tag $TAG --python $PY \
  --warmup ${WARMUP:-500} --init ${INIT:-released}
grep -E "Iteration [0-9]*[05]00\]" $CMP/ft/$TAG/$DS/f$FOLD/train.log | tail -5 || true
if [ "${SKIP_INFER:-0}" = "1" ]; then exit 0; fi
if [ -z "${PRED:-}" ]; then PRED=vpyft; [ "$TAG" = ft ] || PRED=vpyft_$TAG; fi
$PY $S/predict_vesiclepy.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --python $PY \
  --checkpoint $CMP/ft/$TAG/$DS/f$FOLD/chosen.pth.tar --pred-name $PRED --fold $FOLD
