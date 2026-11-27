#!/bin/bash
# Copy a sub-pixel export (build_subpixel_export.py) and its .json sidecar to GCS, beside the original.
#
#   bash upload_subpixel_export.sh /path/to/banc_888_cell_dcv_v2_subpixel.parquet [gs://brain-and-nerve-cord_exports/dcv]
#
# Checks before copying: the local md5 equals the sidecar's (the file is the one that was built), and no object
# of that name exists in the bucket (an export is never overwritten; delete it deliberately first). After copying:
# the bucket's md5 equals the local one. Needs `gcloud auth login` with write access to the bucket.
set -euo pipefail
F=$1; DEST=${2:-gs://brain-and-nerve-cord_exports/dcv}
J=${F%.parquet}.json; N=$(basename "$F")
[ -f "$F" ] && [ -f "$J" ] || { echo "FATAL: $F or its sidecar $J is missing"; exit 1; }
want=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['md5'])" "$J")
have=$(md5sum "$F" | cut -d' ' -f1)
[ "$want" = "$have" ] || { echo "FATAL: md5 of $F ($have) differs from its sidecar ($want)"; exit 1; }
if gcloud storage ls "$DEST/$N" >/dev/null 2>&1; then echo "FATAL: $DEST/$N exists; not overwriting"; exit 1; fi
gcloud storage cp "$F" "$DEST/$N"
gcloud storage cp "$J" "$DEST/$(basename "$J")"
remote=$(gcloud storage objects describe "$DEST/$N" --format='value(md5_hash)' | base64 -d | xxd -p)
[ "$remote" = "$have" ] || { echo "FATAL: bucket md5 $remote differs from local $have"; exit 1; }
echo "uploaded $DEST/$N (md5 $have) and its sidecar"
