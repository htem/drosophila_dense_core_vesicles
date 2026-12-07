---
filename: banc_888_soma_dcv_assignments_v2_merged.parquet
size_bytes: 1355761692
size_human: 1.4 GB
md5: e5bb8f7b0ffbf2d33c767dc25be2592c
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: nucleus_id;group_id;root_id
description: 'BANC soma DCV detections assigned to somata by position, merged across processing blocks:
  which detection lies in which soma. Serves figure 1 and Methods, "DCV ground truth and detection". Producer:
  dcv-segmentation, inference/pipeline/assign_dcvs_to_somata.py.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_soma_dcv_assignments_v2_merged.parquet

## Purpose

This light table says which DCVs lie in which BANC cell body, with position and size only. Terms are defined in the glossary in `README.md`.

## Provenance

`assign_dcvs_to_somata.py` walks the whole-cell detections in z order and tests each position against each soma's mask at 64 x 64 nm x section thickness. BANC rows were written with `--per-dcv-out` and merged. Input: the whole-cell detections and the soma masks.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `nucleus_id` | uint64 | Nucleus id of the soma whose mask contains the detection. | id |
| `group_id` | uint64 | Id of the 3D detection. A vesicle is the pair (root id, `group_id`). Repeats across the sections of a detection. | id |
| `root_id` | uint64 | BANC neuron of the detection, by majority vote. 0 when no neuron was assigned. It can differ from the soma's own neuron. | id |
| `global_x_nm` | int64 | Centroid of the mask on this section, x. | nm |
| `global_y_nm` | int64 | Centroid of the mask on this section, y. | nm |
| `global_z_nm` | int64 | Position of this section, z. | nm |
| `n_voxels_16nm` | int32 | Voxels in the whole 3D detection, on the 16 nm segmentation. Same value on each of its rows. | 16 x 16 nm x section voxels |
| `equivalent_diameter_area` | double | Diameter of a circle with the same area, sqrt(4 `area` / pi). 6.25 px is 50 nm. | 8 nm-equivalent px |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_soma_dcv_assignments_v2_merged.parquet") |>
  mutate(nucleus_id = cast(nucleus_id, string()), group_id = cast(group_id, string()), root_id = cast(root_id, string())) |>
  select(nucleus_id, group_id, root_id, global_x_nm, global_y_nm, global_z_nm) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_soma_dcv_assignments_v2_merged.parquet", columns=['nucleus_id', 'group_id', 'root_id', 'global_x_nm', 'global_y_nm', 'global_z_nm'])
for c in ['nucleus_id', 'group_id', 'root_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `banc_888_soma_dcv_coordinates_enriched_metrics_v2.parquet`: the same detections with all metrics.
- `banc_888_soma_dcv_density_scores_v2.parquet`: the per-soma totals.

## Notes

- 86,358,223 rows. A row is a section of a detection in a soma, so `group_id` repeats.
- A detection inside two soma masks appears once per soma.
- A soma can hold detections whose `root_id` is another neuron. That is what a geometric assignment measures.
- Coordinates: BANC nm, native. README, "From a detection to the EM", gives the conversion.
- Read ids as text (README, "Identifiers").
