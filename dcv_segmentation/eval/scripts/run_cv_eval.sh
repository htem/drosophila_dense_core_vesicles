#!/bin/bash
# Score each cross-validation fold on ITS OWN held-out cutouts, then pool.
#
# ONE SCRIPT FOR BOTH DATASETS, to match train/run_cv.sh. It was run_cv_eval_fafb.sh; a
# banc copy would be a second place to keep the settings block below in sync, and those
# settings are the whole reason the CV number is comparable to the single-split one.
#
# Fold k's model never saw fold k's cutouts -- not in training and not in checkpoint
# selection (selection used 6 cutouts from fold k+1). So the union of the five test folds
# is all 46 FAFB soma cutouts, each predicted exactly once by a model blind to it. That
# is the whole point: fafbtest_v3 is SIX cutouts, too few to separate model quality from
# which six landed in the split.
#
# SETTINGS MATCH <ds>FINAL_* EXACTLY, read back from its summary.json (both datasets'
# FINAL runs used the same ones): tiled/margin 64/
# inner 1024, uint8 quantisation, pipeline postproc AND pipeline GT instancing,
# instance-xy-stride 1 (8 nm), inst-overlap 0.25, min-pred-diameter 6.25 px (50 nm at
# 8 nm, the floor the GT is filtered to). Anything else and the CV number would not be
# comparable to the single-split number it is meant to replace.
#
# SCORE-MARGIN 64: exclude a 64 px border from scoring. At the border the model's
# input is reflect-padding rather than tissue, while at deployment every voxel has real
# context -- so scoring it measures how the cutouts were cropped, not how the detector
# performs. 64 covers 99% of the measured effective receptive field. The border is 16-38%
# of a soma cutout and 38-63% of a whole-cell one, so this is not a rounding difference:
# it moved FAFB whole-cell precision by nine points. BOTH DRIVERS MUST CARRY IT or the
# held-out and cross-validation tables stop measuring the same thing.
#
# GPUs 1-3 only; GPU 0 is an 8 GB card. Folds run as a pool.
#
#   ./run_cv_eval.sh banc                        # newest banc cv run
#   ./run_cv_eval.sh fafb <manifest.tsv>         # a specific run
set -u
# scripts/ lives one level under eval/, and every path below (results/, logs/,
# ../train/...) is written relative to EVAL, so step up after locating ourselves.
cd "$(dirname "$0")/.."

DS=${1:-}
case "$DS" in
  fafb|banc) shift ;;
  *) echo "usage: $0 <fafb|banc> [manifest.tsv]" >&2; exit 2 ;;
esac
# Default to the NEWEST manifest for this dataset rather than a hardcoded path: the old
# default pointed at one specific October run, so re-running after a fresh cv would have
# silently re-scored the stale checkpoints.
MAN=${1:-$(ls -dt ../train/logs/cv_${DS}_*/manifest.tsv 2>/dev/null | head -1)}
[ -n "$MAN" ] && [ -f "$MAN" ] || { echo "no manifest for $DS (looked in ../train/logs/cv_${DS}_*)" >&2; exit 3; }
OUT=results/cv_${DS}
echo "scoring $DS from $MAN -> $OUT"
mkdir -p "$OUT" logs
GPUS=(1 2 3)
THRS="0.3 0.5 0.7 0.8 0.9"

run_fold () {
  local k=$1 gpu=$2 ck=$3 lst=$4
  echo "  fold $k -> GPU $gpu"
  CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$gpu \
  python3 scripts/evaluate_model.py \
    --checkpoint "../train/$ck/best_model.pt" \
    --lst "../train/$lst" \
    --tag "${DS}cvf${k}_test" --out-dir "$OUT" \
    --mode tiled --margin 64 --inner 1024 --quantize-uint8 \
    --postproc pipeline --gt-instances pipeline \
    --instance-xy-stride 1 --inst-overlap 0.25 --min-inst-voxels 0 \
    --min-pred-diameter-px 6.25 --score-margin 64 \
    --thresholds $THRS \
    > "logs/cveval_${DS}_f${k}.log" 2>&1
  echo "  fold $k done (rc=$?)"
}

declare -A BUSY=()
mapfile -t ROWS < <(tail -n +2 "$MAN" | sort -n)
next=0
while [ $next -lt ${#ROWS[@]} ] || [ ${#BUSY[@]} -gt 0 ]; do
  for g in "${GPUS[@]}"; do
    if [ -z "${BUSY[$g]:-}" ] && [ $next -lt ${#ROWS[@]} ]; then
      read -r k _gpu st ck lst <<< "${ROWS[$next]}"
      if [[ "$st" == ok* ]]; then run_fold "$k" "$g" "$ck" "$lst" & BUSY[$g]=$!
      else echo "  fold $k SKIPPED (status $st)"; fi
      next=$((next+1))
    fi
  done
  for g in "${GPUS[@]}"; do
    pid=${BUSY[$g]:-}
    [ -n "$pid" ] && ! kill -0 "$pid" 2>/dev/null && { wait "$pid" 2>/dev/null; unset BUSY[$g]; }
  done
  sleep 10
done
echo "=== all folds scored -> $OUT"
python3 scripts/pool_cv_results.py --dir "$OUT"
