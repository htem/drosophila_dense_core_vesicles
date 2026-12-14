#!/bin/bash
#SBATCH -J vpy_joint_score
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x_%j.log
#
# The joint detector's arm. STEP=prepare: collect and fold-check the held-out maps
# (prepare_joint_preds.py). STEP=score DS=fafb|banc: score one dataset (resumable).
# STEP=aggregate: pool both datasets into results/summary_joint/.
#   STEP=prepare sbatch joint_score.sbatch
#   STEP=score DS=fafb sbatch --dependency=afterok:<prepare> joint_score.sbatch   (and DS=banc)
#   STEP=aggregate sbatch --dependency=afterok:<fafb>:<banc> joint_score.sbatch
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
NEXT=${DCV_JOINT_ROOT:-/path/to/detector_next}   # joint model: nnunet/ and benchmark/
PY=$CMP/venv/bin/python
S=$CMP/scripts
case "$STEP" in
  prepare)   $PY -u $S/prepare_joint_preds.py --kmd-repo $KD --cmp $CMP --benchmark $NEXT/benchmark \
                 --nnunet-root $NEXT/nnunet ;;
  score)     $PY -u $S/score_ours_joint.py --kmd-repo $KD --cmp $CMP --benchmark $NEXT/benchmark --dataset $DS ;;
  aggregate) $PY -u $S/score_ours_joint.py --cmp $CMP --aggregate ;;
  *) echo "STEP must be prepare, score or aggregate"; exit 1 ;;
esac
