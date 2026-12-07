---
filename: fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet
size_bytes: 6440967300
size_human: 6.4 GB
md5: db624339128fd4ce4e757d8e2ee816f9
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: group_id;fafb_783_id;nucleus_id
description: 'FAFB DCV detections inside soma masks, with position, shape and intensity; one row per 2D
  section and soma (63,815,936 rows). Serves figures 1 and S1 and Methods, "DCV ground truth and detection".
  Producer: dcv-segmentation, inference/pipeline/build_fafb_soma_dcv_coordinates.py. Ids are uint64: read
  them as text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet

## Purpose

This table gives the measurements of each DCV in each FAFB cell body. Terms are defined in the glossary in `README.md`.

## Provenance

`build_fafb_soma_dcv_coordinates.py` joins two products on `group_id`: the per-section metrics of the whole-cell pass, and the geometric assignment of detections to somata from `assign_dcvs_to_somata.py`. The assignment tests each detection's position against each soma's mask, so it does not depend on the neuron's segmentation.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `label` | uint64 | Id of this 2D piece within its processing block. Not unique across the file. Use `group_id`. |  |
| `z` | int64 | Section index in the EM volume. `global_z_nm` = `z` x section thickness. | section |
| `area` | double | Area of the mask on this section. 8 nm-equivalent pixels: `area` = 4 x 16 nm voxels. Volume of a vesicle = summed `area` x 8 x 8 nm x section thickness. | 8 nm-equivalent px |
| `eccentricity` | double | Eccentricity of the ellipse with the same second moments as the mask. 0 is a circle. | unitless, 0-1 |
| `perimeter` | double | Perimeter of the mask. | 8 nm-equivalent px |
| `equivalent_diameter_area` | double | Diameter of a circle with the same area, sqrt(4 `area` / pi). 6.25 px is 50 nm. | 8 nm-equivalent px |
| `major_axis_length` | double | Major axis of the same ellipse. | 8 nm-equivalent px |
| `minor_axis_length` | double | Minor axis of the same ellipse. | 8 nm-equivalent px |
| `mean_intensity` | double | Mean EM intensity inside the mask. EM is dark where stained, so a low value is dark. | gray level (0-255) |
| `std_intensity` | double | Standard deviation of intensity inside the mask. | gray level (0-255) |
| `min_intensity` | double | Minimum intensity inside the mask. | gray level (0-255) |
| `max_intensity` | double | Maximum intensity inside the mask. | gray level (0-255) |
| `p10_intensity` | double | 10th percentile of intensity inside the mask. | gray level (0-255) |
| `p90_intensity` | double | 90th percentile of intensity inside the mask. | gray level (0-255) |
| `ring_mean_intensity` | double | Mean intensity in the ring: the mask dilated by 32 nm, minus the mask and other vesicles. | gray level (0-255) |
| `ring_std_intensity` | double | Standard deviation of intensity in the ring. | gray level (0-255) |
| `contrast_mean` | double | `ring_mean_intensity` - `mean_intensity`. | gray level (0-255) |
| `contrast_ratio` | double | `ring_mean_intensity` / `mean_intensity`. | ratio |
| `contrast_cnr` | double | (`ring_mean_intensity` - `mean_intensity`) / `ring_std_intensity`. | ratio |
| `core_mean_intensity` | double | Mean intensity in the core: the mask eroded by 16 nm. Empty when erosion leaves no pixels. | gray level (0-255) |
| `shell_mean_intensity` | double | Mean intensity in the shell: the mask minus the core. | gray level (0-255) |
| `core_std_intensity` | double | Standard deviation of intensity in the core. | gray level (0-255) |
| `shell_std_intensity` | double | Standard deviation of intensity in the shell. | gray level (0-255) |
| `core_area` | double | Area of the core. | 8 nm-equivalent px |
| `group_id` | uint64 | Id of the 3D detection. A vesicle is the pair (root id, `group_id`). Repeats across the sections of a detection. | id |
| `global_x_nm` | int64 | Centroid of the mask on this section, x. | nm |
| `global_y_nm` | int64 | Centroid of the mask on this section, y. | nm |
| `global_z_nm` | int64 | Position of this section, z. | nm |
| `fafb_783_id` | uint64 | FAFB neuron the detection belongs to by majority vote. 0 when no neuron was assigned. It can differ from the neuron that owns the soma: see `nucleus_id`. | id |
| `nucleus_id` | uint64 | Nucleus id of the soma whose mask contains the detection. | id |
| `nucleus_position_nm` | list of int64 | Position of that nucleus, as (x, y, z). | nm |
| `purity` | float | Share of the 3D detection's 16 nm voxels that lie in `fafb_783_id`, its majority-vote neuron. | fraction, 0-1 |
| `low_purity` | bool | TRUE when `purity` is below 0.6. | logical |
| `n_voxels_16nm` | int32 | Voxels in the whole 3D detection, on the 16 nm segmentation. Same value on each of its rows. | 16 x 16 nm x section voxels |
| `z_extent` | int16 | Sections spanned by the 3D detection, last minus first plus 1. | sections |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet") |>
  mutate(fafb_783_id = cast(fafb_783_id, string()), group_id = cast(group_id, string()), nucleus_id = cast(nucleus_id, string())) |>
  select(fafb_783_id, group_id, nucleus_id, global_x_nm, global_y_nm, global_z_nm, equivalent_diameter_area) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet", columns=['fafb_783_id', 'group_id', 'nucleus_id', 'global_x_nm', 'global_y_nm', 'global_z_nm', 'equivalent_diameter_area'])
for c in ['fafb_783_id', 'group_id', 'nucleus_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_soma_dcv_density_scores_reannot_v2.parquet`: the same detections summed per soma.
- `fafb_783_soma_dcv_assignments_v6_merged.parquet`: which detections are in which soma, without the metrics.
- `fafb_783_cell_dcv_reannot_v2.parquet`: the whole-cell detections.

## Notes

- **One row per 2D section and soma.** Count vesicles with distinct (`nucleus_id`, `group_id`). There is no `is_rep` column here: use the row with the largest `area`.
- A detection inside two soma masks appears once per soma. Deduplicate on neuron id and `group_id` for one row per vesicle.
- `area` is in 8 nm-equivalent px (`area` = 4 x 16 nm voxels). A vesicle's volume is its summed `area` x 8 nm x 8 nm x section thickness (40 nm).
- Coordinates: FlyWire (FAFB14.1) nm. README, "From a detection to the EM", gives the conversion.
- Read ids as text (README, "Identifiers").
