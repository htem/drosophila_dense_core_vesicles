---
filename: fafb_783_dcv_probability_v6.zarr.zip
size_bytes: null
size_human: 548.1 GB (du -sb, job 60705343, 2026-11-25)
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: FAFB whole-cell DCV probability volume from the v6 detector (the input to the instance segmentation
  and the sub-pixel shape measurements).
categories:
- Data
directoryLabel: dcv_detections/fafb/volumes
restrict: false
tabIngest: false
---

# fafb_783_dcv_probability_v6.zarr.zip

## Purpose

The FAFB DCV probability volume from the v6 detector: for each voxel, the detector's probability that it lies in a DCV, stored as 8-bit values (0-255). The instance segmentation and the sub-pixel shape measurements of the whole-cell detections were made from it. Terms are defined in the glossary in `README.md`.

## Provenance

The v6 whole-cell detector (github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/), inference pipeline) run over the FAFB EM at 8 nm in xy. Packaged for the deposit by `dataverse/stage.py` (`zip_split`): the zarr store is zipped, uncompressed, into
13 numbered parts (`fafb_783_dcv_probability_v6.zarr.part01.zip` ... `.part13.zip`), each under the 46.6 GB per-file
limit. The chunks inside are already blosc-compressed.

## Schema

One zarr v2 array (not a group) named `fafb_dcv_pred_wholecell_v6_10192026.zarr` once unzipped.

| property | value |
|---|---|
| dimensions | (x, y, z), as `_ARRAY_DIMENSIONS` in `.zattrs` |
| shape | 140000 x 80000 x 8000 voxels |
| voxel size | 8 x 8 x 40 nm (`dimension_units`) |
| dtype | uint8 |
| chunks | 512 x 512 x 1 (one section per chunk), `dimension_separator` "/" |
| compressor | blosc lz4, level 5 |
| values | DCV probability as an 8-bit value (0-255). |

Coordinates are in the FAFB EM's own space (FlyWire space (FAFB14.1)); `README.md`, "From a detection to the EM", gives the
conversion from nm.

## Usage

Unzip every part into the same folder; each part holds paths under `fafb_dcv_pred_wholecell_v6_10192026.zarr/`, and part 1 holds the
top-level `.zarray` and `.zattrs`.

```bash
for f in fafb_783_dcv_probability_v6.zarr.part*.zip; do unzip -q -n "$f" -d volumes/; done
```

```python
import zarr
a = zarr.open("volumes/fafb_dcv_pred_wholecell_v6_10192026.zarr", mode="r")   # (x, y, z)
crop = a[40000:40512, 40000:40512, 3000]            # one section, 512 x 512 voxels
```

```r
library(reticulate)
zarr <- import("zarr")
a <- zarr$open("volumes/fafb_dcv_pred_wholecell_v6_10192026.zarr", mode = "r")
```

## Related files

- `fafb_cell_dcv_instance_16nm_v6_thr0.8.zarr.zip`: the instance segmentation made from this volume.
- `fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet`: the per-detection measurements.

## Notes

- The store is large and holds many small chunk files. Unzip to a disk with room for the whole store.
- Probabilities are stored as 8-bit values (0-255).
