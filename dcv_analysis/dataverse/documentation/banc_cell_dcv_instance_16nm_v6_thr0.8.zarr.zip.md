---
filename: banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.zip
size_bytes: null
size_human: not measured (du timed out at 60 s, 2026-11-04)
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: BANC whole-cell DCV instance segmentation, 16 nm.
categories:
- Data
directoryLabel: dcv_detections/banc/volumes
restrict: false
tabIngest: false
---

# banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.zip

## Purpose

The BANC whole-cell DCV instance segmentation: the v6 probability volume thresholded at 0.8 and split into instances, at 16 nm in xy. Each nonzero value is a DCV instance label. The detection tables measure these instances. Terms are defined in the glossary in `README.md`.

## Provenance

Thresholded and labelled from `banc_888_dcv_probability_v6.zarr.zip` by the dcv-segmentation inference pipeline (github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/)). Packaged for the deposit by `dataverse/stage.py` (`zip_split`): the zarr store is zipped, uncompressed, into
5 numbered parts (`banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.part01.zip` ... `.part05.zip`), each under the 46.6 GB per-file
limit. The chunks inside are already blosc-compressed.

## Schema

One zarr v2 array (not a group) named `banc_cell_dcv_instance_16nm_v6_thr0.8.zarr` once unzipped.

| property | value |
|---|---|
| dimensions | (x, y, z), as `_ARRAY_DIMENSIONS` in `.zattrs` |
| shape | 65536 x 73728 x 7010 voxels |
| voxel size | 16 x 16 x 45 nm (`dimension_units`) |
| dtype | uint64 |
| chunks | 2048 x 2048 x 1 (one section per chunk), `dimension_separator` "/" |
| compressor | blosc lz4, level 5 |
| values | Instance label; 0 = background. |

Coordinates are in the BANC EM's own space (BANC space); `README.md`, "From a detection to the EM", gives the
conversion from nm.

## Usage

Unzip every part into the same folder; each part holds paths under `banc_cell_dcv_instance_16nm_v6_thr0.8.zarr/`, and part 1 holds the
top-level `.zarray` and `.zattrs`.

```bash
for f in banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.part*.zip; do unzip -q -n "$f" -d volumes/; done
```

```python
import zarr
a = zarr.open("volumes/banc_cell_dcv_instance_16nm_v6_thr0.8.zarr", mode="r")   # (x, y, z)
crop = a[40000:40512, 40000:40512, 3000]            # one section, 512 x 512 voxels
```

```r
library(reticulate)
zarr <- import("zarr")
a <- zarr$open("volumes/banc_cell_dcv_instance_16nm_v6_thr0.8.zarr", mode = "r")
```

## Related files

- `banc_888_dcv_probability_v6.zarr.zip`: the probability volume it was made from.
- `banc_888_cell_dcv_v2_subpixel_partNN.parquet`: the per-detection measurements.

## Notes

- The store is large and holds many small chunk files. Unzip to a disk with room for the whole store.
- Instance labels are not neuron ids. Use the detection tables to find the neuron each detection belongs to.
