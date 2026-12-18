---
filename: fafb_783_cell_dcv_reannot_v2_subpixel.json
size_bytes: 1800
size_human: 1.8 KB
md5: b652c3a076d1e52a608260ad7551eca9
nrows: null
ncols: null
content_type: application/json
id_columns: null
description: Column dictionary and build record of the sub-pixel whole-cell export (units, renamed crop_
  columns, is_rep_subpixel).
categories:
- Documentation
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_reannot_v2_subpixel.json

## Purpose

This file is the build record of `fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet`: it lists the columns in order and gives the row count and checksum of the table before it was split into parts. Terms are defined in the glossary in `README.md`.

## Provenance

- Producer: `dcv_segmentation/inference/pipeline/build_subpixel_export.py` in github.com/htem/drosophila_dense_core_vesicles, written beside the table when it was built.
- Ids and vintage: n/a.

## Schema

One JSON object.

| key | type | meaning |
|---|---|---|
| `source` | string | Path, on the cluster that built it, of the plain whole-cell export the table was made from (`fafb_783_cell_dcv_reannot_v2.parquet`). Not a deposit path. |
| `rows` | integer | Rows of the table: 260,848,787. |
| `row_groups` | integer | Parquet row groups: 462. |
| `columns` | list of strings | The 83 column names, in order. Meanings: `documentation/fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet.md`. |
| `md5` | string | md5 of the unsplit table (`fcc128ca80c9d3829d26f96b433c22c7`). Each deposited part has its own md5 in the deposit listing. |
| `producer` | string | The script that wrote the table. |

## Usage

```r
meta <- jsonlite::fromJSON("fafb_783_cell_dcv_reannot_v2_subpixel.json")
meta$columns
```

```python
import json
meta = json.load(open("fafb_783_cell_dcv_reannot_v2_subpixel.json"))
meta["columns"]
```

## Notes

- The md5 does not match any one part: the table was split after it was built.
