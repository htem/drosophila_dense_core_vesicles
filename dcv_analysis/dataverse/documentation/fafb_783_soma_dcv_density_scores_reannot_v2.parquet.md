---
filename: fafb_783_soma_dcv_density_scores_reannot_v2.parquet
size_bytes: 10850465
size_human: 10.9 MB
md5: a53a4fb14e7a20c0aee509024e616feb
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: fafb_783_id;nucleus_id
description: 'FAFB cell body DCV scores, one row per cell body (112,610): DCV count, DCV voxels, cell
  body voxels and density. Source of the cell body DCV density in Figures 1 and 2 and Table S2. Methods,
  "DCV ground truth and detection". Producer: dcv-segmentation, inference/pipeline/assign_dcvs_to_somata.py.
  Ids are uint64: read them as text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_soma_dcv_density_scores_reannot_v2.parquet

## Purpose

This table gives a DCV score for each FAFB cell body. It is the input to the DCV-rich call. Terms are defined in the glossary in `README.md`.

## Provenance

`assign_dcvs_to_somata.py`. A detection counts if its position falls inside the soma mask. Density is DCV volume over soma volume. Input: the whole-cell detections and the soma masks.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `nucleus_id` | uint64 | Nucleus id of the soma. The table's key. | id |
| `fafb_783_id` | uint64 | FAFB neuron that owns the soma. | id |
| `dcv_voxels` | double | DCV voxels inside the soma mask, summed over detections. | 8 x 8 x 40 nm voxels |
| `dcv_vol_nm3` | double | `dcv_voxels` as volume. | nm3 |
| `soma_voxels` | double | Voxels of the soma mask (nucleus removed). | 64 x 64 x 40 nm voxels |
| `soma_vol_nm3` | double | `soma_voxels` as volume. | nm3 |
| `soma_vol_um3` | double | `soma_vol_nm3` / 1e9. | um3 |
| `dcv_density_score` | double | Soma DCV density: `dcv_vol_nm3` / `soma_vol_nm3`. The paper's primary metric. | fraction |
| `dcv_density_score_2d_count` | double | `dcv_2d_count` / `soma_vol_nm3`. | per nm3 |
| `dcv_density_score_3d_count` | double | `dcv_3d_count` / `soma_vol_nm3`. | per nm3 |
| `dcv_2d_per_um3` | double | `dcv_2d_count` / `soma_vol_um3`. | per um3 |
| `dcv_3d_per_um3` | double | `dcv_3d_count` / `soma_vol_um3`. | per um3 |
| `root_id_agrees` | double | Section rows of this soma whose detection has the same root as the soma. | count |
| `dcv_2d_count` | double | Section rows (2D detections) inside the soma mask. | count |
| `dcv_3d_count` | double | Distinct 3D detections inside the soma mask. `soma_dcv_count` in Tables S1 and S2. | count |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_soma_dcv_density_scores_reannot_v2.parquet") |>
  mutate(nucleus_id = cast(nucleus_id, string()), fafb_783_id = cast(fafb_783_id, string())) |>
  select(nucleus_id, fafb_783_id, dcv_3d_count, soma_vol_um3, dcv_density_score) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_soma_dcv_density_scores_reannot_v2.parquet", columns=['nucleus_id', 'fafb_783_id', 'dcv_3d_count', 'soma_vol_um3', 'dcv_density_score'])
for c in ['nucleus_id', 'fafb_783_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `table_s2_fafb_783_neuron_dcv.csv`: the same scores with neuron identity. Start there.
- `peptidergic_threshold.json`: the DCV-rich cut on `dcv_density_score`.
- `fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet`: the detections.

## Notes

- Empty scores mean the mask could not be read, not that the soma has no DCVs.
- The paper excludes neurons whose somata lie outside the volume: `flow` afferent, and FAFB ascending neurons.
- Section thickness is 40 nm, so a voxel is 2,560 nm3 for DCVs and 163,840 nm3 for somata. The voxel columns differ 64-fold, so use the `_vol_nm3` columns for density.
- The FAFB and BANC detectors do not share a scale. Compare by rank or percentile.
- Read ids as text (README, "Identifiers").
