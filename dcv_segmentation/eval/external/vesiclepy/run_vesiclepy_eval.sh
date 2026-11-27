#!/bin/bash
# Score any DCV checkpoint on VesiclePy's labelled Hydra data.
#
#   cd eval
#   python external/vesiclepy/fetch_vesiclepy.py --out external/vesiclepy/data     # once
#   bash external/vesiclepy/run_vesiclepy_eval.sh <checkpoint.pt> <tag> [device]
#
# 1. 7-13 volume, evaluate_model.py with run_final_eval.sh's settings (tiled, margin 64,
#    inner 1024, uint8 quantisation, pipeline postproc and pipeline GT instancing at 8 nm,
#    inst-overlap 0.25, min-pred-diameter 6.25 px = 50 nm, score-margin 64), ROI = the
#    neuron mask, GT = ALL labelled large vesicles (7-13 has no usable class labels; see
#    fetch_vesiclepy.py). Primary threshold 0.8; the sweep is reported too.
# 2. SHL55 patches, score_shl55_patches.py: per-class call rates (CV false-positive rate,
#    DV and DVH recall) on human labels, same prediction code.
#
# Adaptations for VesiclePy's data: GT instances are re-derived from the binary mask by the
# pipeline watershed (as for our painted GT); their EM is 30 nm sections and already
# CLAHE-enhanced, and is fed as shipped (z_context 3 = 3 x 30 nm).
set -euo pipefail
cd "$(dirname "$0")/../.."          # -> eval/
CK=${1:?checkpoint}; TAG=${2:?tag}; DEV=${3:-cpu}
DATA=external/vesiclepy/data
OUT=results/vesiclepy
THRS="0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95"
mkdir -p "$OUT" logs
python3 scripts/evaluate_model.py \
  --checkpoint "$CK" --lst "$DATA/vesiclepy_large.lst" \
  --tag "${TAG}_vesiclepy_7-13_large" --out-dir "$OUT" --device "$DEV" \
  --mode tiled --margin 64 --inner 1024 --quantize-uint8 \
  --postproc pipeline --gt-instances pipeline \
  --instance-xy-stride 1 --inst-overlap 0.25 --min-inst-voxels 0 \
  --min-pred-diameter-px 6.25 --score-margin 64 \
  --thresholds $THRS \
  > "logs/vesiclepy_${TAG}_7-13.log" 2>&1
echo "  $TAG 7-13 done -> $OUT/${TAG}_vesiclepy_7-13_large_metrics.csv"
python3 external/vesiclepy/score_shl55_patches.py --checkpoint "$CK" --tag "$TAG" \
  --out-dir "$OUT" --device "$DEV" > "logs/vesiclepy_${TAG}_shl55.log" 2>&1
echo "  $TAG SHL55 done -> $OUT/${TAG}_vesiclepy_shl55_rates.csv"
