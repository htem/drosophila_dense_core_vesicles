---
filename: fafb_783_class_layout.parquet
size_bytes: null
size_human: 33.8 MB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: null
description: 'FAFB layout of the placement-class space: 948,629 detections from 685 neurons, with 6 principal
  components, UMAP positions and class. Serves Figure S8a and Methods, "Per-DCV measurements and metric
  classes". Producer: O2 cluster script oneshots/v2_kinds_chain.sh, step O2 cluster script figure5_d_layout.py.'
categories:
- Data
directoryLabel: dcv_data/derived/dcv_appearance
restrict: false
tabIngest: false
---

# fafb_783_class_layout.parquet

## Purpose

This table holds the sample on which the FAFB placement classes were found. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script oneshots/v2_kinds_chain.sh`, steps `O2 cluster script figure5_d_layout.py` and `figure5_layout2d_classes.py`, on the same recipe as `banc_888_class_layout.parquet`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `nucleus_id` | string | Holds the FAFB v783 root id, despite its name. | id |
| `cell_type` | string | Cell type. |  |
| `side` | string | Side. |  |
| `store_gidx` | int64 | -1: this layout has no row in a crop store. Do not use. | integer |
| `err` | bool | FALSE on every row: this layout has no error flag. Do not use. | logical |
| `ux` | float | UMAP x. | unitless |
| `uy` | float | UMAP y. | unitless |
| `pc1` | float | Principal component 1. | unitless |
| `pc2` | float | Principal component 2. | unitless |
| `pc3` | float | Principal component 3. | unitless |
| `pc4` | float | Principal component 4. | unitless |
| `pc5` | float | Principal component 5. | unitless |
| `pc6` | float | Principal component 6. | unitless |
| `discovered_class` | int16 | Placement class id (`cls` in the class table, `fafb_783_cell_dcv_np_class.parquet`), from Leiden on this layout. | integer |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_class_layout.parquet") |>
  mutate(nucleus_id = cast(nucleus_id, string())) |>
  select(nucleus_id, cell_type, ux, uy, discovered_class) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_class_layout.parquet", columns=['nucleus_id', 'cell_type', 'ux', 'uy', 'discovered_class'])
for c in ['nucleus_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_np_class.parquet`: the class of every detection.
- `banc_888_class_layout.parquet`: the BANC layout. Class numbers do not correspond between connectomes.

## Notes

- `nucleus_id` holds the root id.
- 948,629 rows from 685 neurons, in 14 classes.
- Every other detection took the class of its nearest sampled detection in the 6-component space.
- Read ids as text (README, "Identifiers").
