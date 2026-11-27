#!/bin/bash
# k-fold cross-validation of a soma model, run locally across the free GPUs.
#
#   ./run_cv.sh fafb          # all 5 folds
#   ./run_cv.sh banc 2 4      # just folds 2 and 4
#
# ONE SCRIPT FOR BOTH DATASETS. It was run_cv_fafb.sh, with the dataset in five places;
# a banc copy would have been a sixth place to keep in sync, and the inference job has
# already been merged the same way (inference_v6.job, DS=fafb|banc).
#
# WHY LOCAL: training is only ~40 min a fold, so five folds fit on this node's idle cards
# without queueing behind the slurm arrays.
#
# GPU 0 IS DELIBERATELY SKIPPED. It is an 8 GB RTX 2080 and training runs BATCH_SIZE 16
# at CROP_SIZE 320; the other three cards are 11/11/49 GB. An out-of-memory death at 3am
# costs the whole fold silently, and one extra scheduling round costs 40 minutes.
#
# Folds run as a POOL, not fixed pairs: whichever GPU frees first takes the next fold, so
# an uneven fold does not idle a card.
#
# Each fold overrides only the two SOMA lists. The syn train/val stay at their fixed v3
# split in every fold -- too few syn cutouts to fold, and it is the SOMA score being
# cross-validated.
#
# THE RUN SUFFIX CARRIES THE DATASET. FAFB's folds are already on disk as *_cvf<k>, and a
# BANC fold written to the same pattern would be picked up by `ls -dt *_cvf<k> | head -1`
# -- the newest wins, so a BANC checkpoint would be scored against FAFB's test list, or
# the reverse. <ds>cvf<k> cannot collide. NB fafb's EXISTING run predates this and used
# the bare _cvf<k>; its manifest records the real paths, so leave it alone.
set -u
cd "$(dirname "$0")"

DS=${1:-}
case "$DS" in
  fafb|banc) shift ;;
  *) echo "usage: $0 <fafb|banc> [fold ...]" >&2; exit 2 ;;
esac
UC=$(echo "$DS" | tr a-z A-Z)

GPUS=(1 2 3)
FOLDS=("$@"); [ ${#FOLDS[@]} -eq 0 ] && FOLDS=(0 1 2 3 4)
STAMP=$(date +%Y%m%d_%H%M%S)
LOGDIR="logs/cv_${DS}_$STAMP"
mkdir -p "$LOGDIR"
MANIFEST="$LOGDIR/manifest.tsv"
printf "fold\tgpu\tstatus\tcheckpoint_dir\ttest_lst\n" > "$MANIFEST"
echo "cv run $DS $STAMP -> $LOGDIR"

for k in "${FOLDS[@]}"; do
  for t in train val test; do
    [ -f "dataset/cv/${DS}_f${k}_${t}.lst" ] || {
      echo "missing dataset/cv/${DS}_f${k}_${t}.lst -- run make_cv_folds.py --prefix $DS" >&2
      exit 3; }
  done
done

run_fold () {
  local k=$1 gpu=$2
  local log="$LOGDIR/fold${k}.log"
  echo "  fold $k -> GPU $gpu  ($log)"
  # `env`, not a command-prefix assignment: bash does NOT expand a variable NAME on the
  # left of an assignment prefix, so `DCV_LST_${UC}_TRAIN=x cmd` is parsed as a COMMAND
  # called "DCV_LST_BANC_TRAIN=x" and dies rc=127. env takes the already-expanded word.
  env CUDA_DEVICE_ORDER=PCI_BUS_ID \
      CUDA_VISIBLE_DEVICES="$gpu" \
      DCV_DATASETS="${DS},${DS}_syn" \
      "DCV_LST_${UC}_TRAIN=dataset/cv/${DS}_f${k}_train.lst" \
      "DCV_LST_${UC}_VAL=dataset/cv/${DS}_f${k}_val.lst" \
      DCV_RUN_SUFFIX="_${DS}cvf${k}" \
      python3 train_v2.py > "$log" 2>&1
  local rc=$?
  local ck
  ck=$(ls -dt checkpoints/bancsyn/*_${DS}cvf${k} 2>/dev/null | head -1)
  local st=ok; [ $rc -ne 0 ] && st="FAILED(rc=$rc)"
  [ -f "$ck/best_model.pt" ] || st="$st:no_best_model"
  printf "%s\t%s\t%s\t%s\t%s\n" "$k" "$gpu" "$st" "${ck:-none}" \
    "dataset/cv/${DS}_f${k}_test.lst" >> "$MANIFEST"
  echo "  fold $k done [$st]"
}

declare -A BUSY=()
next=0
while [ $next -lt ${#FOLDS[@]} ] || [ ${#BUSY[@]} -gt 0 ]; do
  for g in "${GPUS[@]}"; do
    if [ -z "${BUSY[$g]:-}" ] && [ $next -lt ${#FOLDS[@]} ]; then
      run_fold "${FOLDS[$next]}" "$g" &
      BUSY[$g]=$!
      next=$((next+1))
    fi
  done
  for g in "${GPUS[@]}"; do
    pid=${BUSY[$g]:-}
    [ -n "$pid" ] && ! kill -0 "$pid" 2>/dev/null && { wait "$pid" 2>/dev/null; unset BUSY[$g]; }
  done
  sleep 10
done

echo
echo "=== all folds finished"
column -t "$MANIFEST"
echo "manifest: $MANIFEST"
