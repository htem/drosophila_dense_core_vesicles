#!/bin/bash
# Submit add_subpixel_geometry.job for ONLY the row groups that have no shard yet.
#
#   bash submit_missing_subpixel.sh <NROWGROUPS> <EXPORT> <OUT> [DS] [CONCURRENCY] [--dry]
#
#   # BANC, keep-unattributed export (569 row groups):
#   bash submit_missing_subpixel.sh 569 \
#     $DCV_DETECTOR_ROOT/outputs/metadata/banc/banc_888_cell_dcv_v2_keepunattr.parquet \
#     $DCV_DETECTOR_ROOT/outputs/bancdcvvol/subpixel_banc_keepunattr banc 60
#
# NROWGROUPS is passed explicitly rather than read from the parquet so this needs nothing but bash:
#   python -c "import pyarrow.parquet as pq; print(pq.ParquetFile('<export>').num_row_groups)"
#
# WHY THIS EXISTS. add_subpixel_geometry.py splits work by STRIDE -- task t does
# range(t, n_row_groups, ntasks) -- and the job file defaults ntasks to SLURM_ARRAY_TASK_COUNT, which is
# right ONLY for a full 0-(n-1) array. Resubmitting just the missing row groups as a list gives a smaller
# task count, so the stride would shrink and every task would process the WRONG row groups, writing shards
# whose contents do not match their names. Nothing would error. NTASKS is pinned to NROWGROUPS here.
set -euo pipefail
NRG=${1:?number of row groups in the export}; EXPORT=${2:?export parquet}; OUT=${3:?shard dir}
DS=${4:-banc}; CONC=${5:-60}; DRY=${6:-}

mkdir -p "$OUT"
LIST=$(
  for i in $(seq 0 $((NRG-1))); do
    printf -v f "%s/subpixel_rg%06d.parquet" "$OUT" "$i"
    [ -f "$f" ] || echo "$i"
  done | awk '
    NR==1 {s=$1; p=$1; next}
    $1==p+1 {p=$1; next}
    {printf "%s%s", (o++?",":""), (s==p ? s : s"-"p); s=$1; p=$1}
    END {if (NR) printf "%s%s", (o++?",":""), (s==p ? s : s"-"p)}'
)
NMISS=$(for i in $(seq 0 $((NRG-1))); do printf -v f "%s/subpixel_rg%06d.parquet" "$OUT" "$i"; [ -f "$f" ] || echo x; done | wc -l)
if [ "$NMISS" -eq 0 ]; then echo "all $NRG row groups have a shard; nothing to submit"; exit 0; fi

echo "export    : $EXPORT"
echo "shard dir : $OUT"
echo "row groups: $NRG   missing: $NMISS   stride pinned to $NRG   concurrency: $CONC"
CMD=(sbatch --export=ALL,DS="$DS",NTASKS="$NRG",EXPORT="$EXPORT",OUT="$OUT"
     -J "${DS}_subpixel" --array="${LIST}%${CONC}" add_subpixel_geometry.job)
printf '%q ' "${CMD[@]}"; echo
[ "$DRY" = --dry ] && { echo "(dry run; not submitted)"; exit 0; }
"${CMD[@]}"
