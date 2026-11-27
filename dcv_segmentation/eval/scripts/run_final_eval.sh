#!/bin/bash
# Score the DEPLOYED checkpoint on its held-out sets: soma test, soma val, whole-cell val.
#
#   ./run_final_eval.sh            # both datasets, all three domains
#   ./run_final_eval.sh fafb       # one dataset
#
# WHY THIS EXISTS. The <ds>FINAL_* results were produced by hand on 2026-10-19 and could
# not be reproduced from their own metadata: the watershed seeding lives in
# inference/pipeline/utils.py as module globals that the summary never recorded, so the
# FINAL and WS runs -- same checkpoint, same recorded settings, byte-identical VOXEL
# metrics -- disagreed by 10-18% on how many objects exist, with nothing on disk saying
# why. Both also PREDATE 9d9c7af ("Specify watershed seeding in nm, not pixels") and
# d1cd8c6, so neither matches the code that now runs. evaluate_model.py records the
# seeding and the git HEAD since 2026-10-29; this script is the other half, so the
# canonical numbers have a command behind them.
#
# SETTINGS ARE THE FINAL ONES, read back from its summary.json: tiled / margin 64 /
# inner 1024, uint8 quantisation, pipeline postproc AND pipeline GT instancing,
# instance-xy-stride 1 (8 nm), inst-overlap 0.25, min-pred-diameter 6.25 px (50 nm, the
# floor the ground truth is filtered to). The cross-validation (run_cv_eval.sh) uses the
# same block -- if one changes, change both, or the CV rows and the held-out rows of the
# S1 table stop being comparable.
#
# SCORE-MARGIN 64: exclude a 64 px border from scoring. At the border the model's
# input is reflect-padding rather than tissue, while at deployment every voxel has real
# context -- so scoring it measures how the cutouts were cropped, not how the detector
# performs. 64 covers 99% of the measured effective receptive field. The border is 16-38%
# of a soma cutout and 38-63% of a whole-cell one, so this is not a rounding difference:
# it moved FAFB whole-cell precision by nine points. BOTH DRIVERS MUST CARRY IT or the
# held-out and cross-validation tables stop measuring the same thing.
#
# GPUs 1-3 only; GPU 0 is an 8 GB card. Runs as a pool.
set -u
# scripts/ lives one level under eval/, and every path below (results/, logs/,
# ../train/...) is written relative to EVAL, so step up after locating ourselves.
cd "$(dirname "$0")/.."

CK_FAFB=../train/checkpoints/bancsyn/unet_20261019_0801_v2_fafbsoma_fafbsyn8nm_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine/best_model.pt
CK_BANC=../train/checkpoints/bancsyn/unet_20261019_0908_v2_banc_bancsyn8nmraw_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine/best_model.pt

WANT=("$@"); [ ${#WANT[@]} -eq 0 ] && WANT=(fafb banc)
GPUS=(1 2 3)
THRS="0.3 0.4 0.5 0.6 0.7 0.8 0.9"
OUT=results
mkdir -p "$OUT" logs

JOBS=()
for ds in "${WANT[@]}"; do
  case "$ds" in
    fafb) ck=$CK_FAFB; soma_t=fafbtest_v3.lst;  soma_v=fafbval_v3.lst;  syn_v=fafbsynval_v3.lst ;;
    banc) ck=$CK_BANC; soma_t=banctest_v3.lst;  soma_v=bancval_v3.lst;  syn_v=bancsynval_v2.lst ;;
    *) echo "unknown dataset $ds" >&2; exit 2 ;;
  esac
  for f in "$ck"; do [ -f "$f" ] || { echo "missing checkpoint $f" >&2; exit 3; }; done
  JOBS+=("${ds}FINAL_soma_test|$ck|$soma_t" "${ds}FINAL_soma_val|$ck|$soma_v" "${ds}FINAL_syn_val|$ck|$syn_v")
done

run_one () {
  local spec=$1 gpu=$2
  local tag=${spec%%|*}; local rest=${spec#*|}
  local ck=${rest%%|*}; local lst=${rest#*|}
  echo "  $tag -> GPU $gpu"
  CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$gpu \
  python3 scripts/evaluate_model.py \
    --checkpoint "$ck" --lst "../train/dataset/$lst" \
    --tag "$tag" --out-dir "$OUT" \
    --mode tiled --margin 64 --inner 1024 --quantize-uint8 \
    --postproc pipeline --gt-instances pipeline \
    --instance-xy-stride 1 --inst-overlap 0.25 --min-inst-voxels 0 \
    --min-pred-diameter-px 6.25 --score-margin 64 \
    --thresholds $THRS \
    > "logs/final_${tag}.log" 2>&1
  echo "  $tag done (rc=$?)"
}

declare -A BUSY=()
next=0
while [ $next -lt ${#JOBS[@]} ] || [ ${#BUSY[@]} -gt 0 ]; do
  for g in "${GPUS[@]}"; do
    if [ -z "${BUSY[$g]:-}" ] && [ $next -lt ${#JOBS[@]} ]; then
      run_one "${JOBS[$next]}" "$g" & BUSY[$g]=$!
      next=$((next+1))
    fi
  done
  for g in "${GPUS[@]}"; do
    pid=${BUSY[$g]:-}
    [ -n "$pid" ] && ! kill -0 "$pid" 2>/dev/null && { wait "$pid" 2>/dev/null; unset BUSY[$g]; }
  done
  sleep 10
done
echo "=== all held-out evaluations finished -> $OUT"
