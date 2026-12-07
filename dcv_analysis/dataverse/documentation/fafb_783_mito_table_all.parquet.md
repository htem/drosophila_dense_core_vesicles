---
filename: fafb_783_mito_table_all.parquet
size_bytes: 857932810
size_human: 857.9 MB
md5: 786a5e438f234a069eba68ecb0fabca3
nrows: 23829515
ncols: 20
content_type: application/vnd.apache.parquet
id_columns: mito_id;root_id
description: 'FAFB v783 mitochondria with their neuron, created by Noah Pettit: 23,829,515 mitochondria
  with root_id (v783), size, bounding box, centroid in nm (FlyWire space) and neuropil. Dice 0.80, and
  pale mitochondria are missed: compare within FAFB only. Methods, "Mitochondria detection and to-neuron
  mapping".'
categories:
- Data
directoryLabel: dcv_data/derived/mitochondria
restrict: false
tabIngest: false
---

# fafb_783_mito_table_all.parquet

## Purpose

Every detected FAFB mitochondrion with the FlyWire v783 neuron that holds it. Created by Noah Pettit (Harvard Medical School). The paper uses it for mitochondria per cable and for DCV placement relative to mitochondria in FAFB (Methods, "Mitochondria detection and to-neuron mapping").

## Provenance

File of 2026-10-25 by Noah Pettit. There is no build record beside it, so its version is that date and its md5. Objects under 100 voxels (0.001 um^3) were discarded, leaving 23,829,515 mitochondria. Segmentation quality against ground truth, from Noah Pettit: Dice 0.80, precision 0.91, recall 0.71. Checks made for this paper: for 60 neurons, the neuron's own mitochondria lie at a median of 0 nm outside its skeleton with the centroids read as FlyWire coordinates, against 106 to 119 nm with a FAFB14 offset applied; 76% of mitochondria inside a neuron's cable carry that neuron's `root_id`; 31 of 40 random centroids were visibly mitochondria in the EM.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `mito_id` | int64 | id | Mitochondrion id, 1 to 23,829,515. |
| `root_id` | int64 | id | FlyWire v783 root of the neuron that holds the mitochondrion. 0 when there is none. |
| `n_vox` | int64 | voxels | Size in voxels (minimum 100). Voxel size 16 x 16 x 40 nm, inferred here from `volume_um3 / n_vox`. NOT CONFIRMED by the table's creator. |
| `x_min, x_max, y_min, y_max, z_min, z_max` | int64 | voxels | Bounding box in voxels of the same grid. |
| `n_units` | int64 |  | Integer from 1 to 54. NOT DOCUMENTED: no description came with the table. Do not use it until the creator confirms its meaning. |
| `x_nm, y_nm, z_nm` | float64 | nm | Centroid, FlyWire space (not FAFB14). |
| `volume_um3` | float64 | um^3 | Volume. |
| `neuropil` | string |  | Neuropil of the centroid, or `outside`. |
| `super_class, cell_class, cell_type, hemibrain_type, side` | string |  | FlyWire annotations of the neuron, empty for segments without them. |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_mito_table_all.parquet") |>
  mutate(root_id = cast(root_id, string())) |>
  filter(root_id == "720575940647337524") |> collect()
```

```python
import pyarrow as pa, pyarrow.dataset as ds
t = ds.dataset("fafb_783_mito_table_all.parquet").to_table(filter=ds.field("root_id") == 720575940647337524)
x = t.set_column(t.schema.get_field_index("root_id"), "root_id", t["root_id"].cast(pa.string())).to_pandas()
```

## Notes and limits

FAFB ids are FlyWire v783 root ids (`root_783`). `root_id` is int64; cast to text before a join with tables that hold ids as text.

- Recall is about 0.71: pale mitochondria and mitochondria in dark montage tiles are missed, so counts and densities are underestimates and distances to the nearest mitochondrion are biased up.
- Compare within FAFB only. The BANC table comes from a different segmentation with different recall.
- Centroids are in FlyWire space. To draw them over the FAFB14 EM, transform with `fafbseg::flywire2fafb()`.
- The file is one row group: a filter still reads the whole column.
- Credit: Noah Pettit created this table. He is listed as a contributor to this deposit; cite the deposit and name him when you use it.
- Two items in the schema are marked NOT CONFIRMED or NOT DOCUMENTED (`n_vox` voxel size, `n_units`). The table came with no description of its own.
