---
filename: fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet
size_bytes: null
size_human: 86.9 GB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: group_id;root_id
description: 'Sub-pixel re-measurement of the same whole-cell detections (same rows, order and row groups
  as the plain export): continuous shape metrics from the probability map; binary-mask values kept as
  crop_<name>; one row per DCV flagged by is_rep_subpixel. Split into parts under the per-file limit.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet

## Purpose

Sub-pixel re-measurement of the same whole-cell detections (same rows, order and row groups as the plain export): continuous shape metrics from the probability map; binary-mask values kept as crop_<name>; one row per DCV flagged by is_rep_subpixel. Split into parts under the per-file limit.

## Provenance

- Producer: the authors, dcv-segmentation inference/pipeline/
- Ids and vintage: uint64; one row per 3D detection

## Schema

TODO

## Usage

```r
x <- arrow::read_parquet("fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet")  # cast id columns: as.character()
```

```python
import pandas as pd
x = pd.read_parquet("fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet")  # ids: .astype(str)
```

## Notes / gotchas

- Ids are 64-bit integers. Read them as text before joining (see the dataset README).
