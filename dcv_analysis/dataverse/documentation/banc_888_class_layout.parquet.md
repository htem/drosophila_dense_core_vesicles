---
filename: banc_888_class_layout.parquet
size_bytes: null
size_human: 33.8 MB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: null
description: 'BANC layout of the placement-class space: 894,501 detections from 848 neurons, with 6 principal
  components, UMAP positions and class. Serves Figure 2a and Methods, "Per-DCV measurements and metric
  classes". Producer: O2 cluster script oneshots/v2_kinds_chain.sh, step O2 cluster script figure5_d_layout.py.'
categories:
- Data
directoryLabel: dcv_data/derived/dcv_appearance
restrict: false
tabIngest: false
---

# banc_888_class_layout.parquet

## Purpose

This table holds the sample on which the BANC placement classes were found. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script oneshots/v2_kinds_chain.sh`, steps `O2 cluster script figure5_d_layout.py` and `figure5_layout2d_classes.py`. Measurements: rank-Gaussian, a darkness column weighted threefold, first 6 components. UMAP: 30 neighbors, minimum distance 0.25. Leiden on a 30-nearest-neighbor graph of the layout.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `nucleus_id` | string | Holds the BANC root id, despite its name. | id |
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
| `discovered_class` | int16 | Placement class id (`cls` in the class table, `banc_888_cell_dcv_np_class.parquet`), from Leiden on this layout. | integer |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_class_layout.parquet") |>
  mutate(nucleus_id = cast(nucleus_id, string())) |>
  select(nucleus_id, cell_type, ux, uy, discovered_class) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_class_layout.parquet", columns=['nucleus_id', 'cell_type', 'ux', 'uy', 'discovered_class'])
for c in ['nucleus_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `banc_888_cell_dcv_np_class.parquet`: the class of every detection.
- `fafb_783_class_layout.parquet`: the FAFB layout. Class numbers do not correspond between connectomes.

## Notes

- `nucleus_id` holds the root id.
- Every other detection took the class of its nearest sampled detection in the 6-component space.
- 894,501 rows.
