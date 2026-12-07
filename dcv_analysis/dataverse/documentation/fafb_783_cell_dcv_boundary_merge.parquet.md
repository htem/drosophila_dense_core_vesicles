---
filename: fafb_783_cell_dcv_boundary_merge.parquet
size_bytes: 7587019
size_human: 7.6 MB
md5: 00ad5872685921628e4d221e6701bf40
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: from_group_id;to_group_id
description: 'FAFB whole-cell detections merged at processing-block borders: from_group_id to to_group_id.
  Serves Methods, "DCV ground truth and detection". Producer: github.com/htem/drosophila_dense_core_vesicles
  (dcv_segmentation/). Ids are uint64: read them as text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_boundary_merge.parquet

## Purpose

The detector ran in blocks, so a DCV that crosses a block border can start as two detections. This table records each merge in FAFB, so a reader can trace an id back. Terms are defined in the glossary in `README.md`.

## Provenance

Written with the whole-cell export, from the instance segmentation.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `from_group_id` | uint64 | Detection id that was merged away. | id |
| `to_group_id` | uint64 | Detection id it was merged into. This is the `group_id` in the detection table. | id |
| `global_x_nm` | int64 | x position of the merged-away detection on this section. | nm |
| `global_y_nm` | int64 | y position of the merged-away detection on this section. | nm |
| `z` | int64 | Section index of this row. The table has one row per section of the merged-away detection. | section |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_cell_dcv_boundary_merge.parquet") |>
  mutate(from_group_id = cast(from_group_id, string()), to_group_id = cast(to_group_id, string())) |>
  select(from_group_id, to_group_id, global_x_nm, global_y_nm, z) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_cell_dcv_boundary_merge.parquet", columns=['from_group_id', 'to_group_id', 'global_x_nm', 'global_y_nm', 'z'])
for c in ['from_group_id', 'to_group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_reannot_v2.parquet`: its rows already carry `to_group_id`.

## Notes

- 468,833 rows. One merge can have several rows, one per section.
- You do not need this file to count vesicles. The detection table already holds the merged ids, and a position here need not match a row there.
- The instance segmentation still labels the merged-away half with `from_group_id`. Use this table if you view the segmentation at neuromaps.app.
- Read ids as text (README, "Identifiers").
