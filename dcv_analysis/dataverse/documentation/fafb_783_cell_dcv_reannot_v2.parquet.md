---
filename: fafb_783_cell_dcv_reannot_v2.parquet
size_bytes: 23354213575
size_human: 23.4 GB
md5: e4b529b93452221cabdc34a337351eee
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: group_id;root_id
description: 'Every whole-cell DCV detection in FAFB, one row per 2D section, with position, shape and
  intensity. is_rep marks each vesicle''s widest section. Serves figures 1, 2, 3 and Methods, "DCV ground
  truth and detection" and "Per-DCV measurements". Producer: dcv-segmentation, inference/pipeline/generate_instance_seg_cell_level.py.
  Ids are uint64: read them as text.'
categories:
- Data
directoryLabel: detections
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_reannot_v2.parquet

## Purpose

This table lists every DCV the detector found in FAFB neurons, wherever it lies in the cell, so a reader can map, measure or re-count vesicles. Terms are defined in the glossary in `README.md`.

## Provenance

Detection pipeline, github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/), `inference/pipeline/`. `generate_instance_seg_cell_level.py` segments the probability maps, attributes each 3D instance to a neuron by majority vote over its voxels, and measures shape and intensity per section. Probabilities were thresholded at 0.8, instances were separated by seeded watershed at 16 nm, and detections below 50 nm in diameter were removed. Input: FAFB EM and the FAFB detector (`models/detector/dcv_unet_checkpoints.zip`). Neuron identity comes from the v783 segmentation.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `group_id` | uint64 | Id of the 3D detection. A vesicle is the pair (root id, `group_id`). Repeats across the sections of a detection. | id |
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
| `core_std_intensity` | double | Standard deviation of intensity in the core. | gray level (0-255) |
| `shell_mean_intensity` | double | Mean intensity in the shell: the mask minus the core. | gray level (0-255) |
| `shell_std_intensity` | double | Standard deviation of intensity in the shell. | gray level (0-255) |
| `core_area` | double | Area of the core. | 8 nm-equivalent px |
| `global_x_nm` | int64 | Centroid of the mask on this section, x. | nm |
| `global_y_nm` | int64 | Centroid of the mask on this section, y. | nm |
| `global_z_nm` | int64 | Position of this section, z. | nm |
| `root_id` | uint64 | FAFB neuron the detection belongs to, the v783 root. | id |
| `purity` | float | Share of the 3D detection's 16 nm voxels that lie in `root_id`, its majority-vote neuron. | fraction, 0-1 |
| `low_purity` | bool | TRUE when `purity` is below 0.6. | logical |
| `n_voxels_16nm` | int32 | Voxels in the whole 3D detection, on the 16 nm segmentation. Same value on each of its rows. | 16 x 16 nm x section voxels |
| `z_extent` | int16 | Sections spanned by the 3D detection, last minus first plus 1. | sections |
| `unassigned_reason` | string | Empty when the detection has a root. `background` or `out_of_bounds` when no neuron could be assigned. |  |
| `is_rep` | bool | TRUE on the detection's widest section. Count vesicles on these rows. | logical |
| `max_diameter_px` | double | Largest `equivalent_diameter_area` across the detection's sections. It equals `equivalent_diameter_area` on `is_rep` rows. It is not a Feret diameter. | 8 nm-equivalent px |
| `n_slices` | int64 | Rows (sections) this detection has in the table. | sections |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_cell_dcv_reannot_v2.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(root_id == "720575940647337524") |>
  select(root_id, group_id, z, area, is_rep, global_x_nm, global_y_nm, global_z_nm) |> collect()
```

```python
import pyarrow as pa, pyarrow.dataset as ds
f = ds.field("root_id") == pa.scalar(720575940647337524, pa.uint64())
t = ds.dataset("fafb_783_cell_dcv_reannot_v2.parquet").to_table(columns=['root_id', 'group_id', 'z', 'area', 'is_rep', 'global_x_nm', 'global_y_nm', 'global_z_nm'], filter=f)
for c in ["root_id", "group_id"]:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

A full scan: this takes minutes, because rows are in section order.

## Related files

- `fafb_783_cell_dcv_triage_call.parquet`: the NP-DCV call per DCV. Join on `root_id` and `group_id`.
- `fafb_783_cell_dcv_boundary_merge.parquet`: which detections were merged at slab borders.
- `fafb_783_cell_dcv_compartments.parquet`: compartment per detection.
- `fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet`: the soma table, a subset by position.
- `table_s2_fafb_783_neuron_dcv.csv`: per-neuron counts and densities from this file.

## Notes

- **One row per 2D section.** 260,848,787 rows hold 211,439,033 vesicles. Count vesicles on `is_rep` rows. (`root_id`, `group_id`) repeats across sections.
- Shape and intensity are measured per section, on the section's own row. Figures use the `is_rep` row. Rows with `is_rep` FALSE can have `equivalent_diameter_area` below 6.25 px, because the 50 nm floor applies to the widest section.
- `area` is in 8 nm-equivalent px (`area` = 4 x 16 nm voxels). A vesicle's volume is its summed `area` x 8 nm x 8 nm x section thickness (40 nm).
- `max_diameter_px` is not a Feret diameter. See Schema.
- Coordinates: FlyWire (FAFB14.1) nm. README, "From a detection to the EM", gives the conversion.
- Every metric is computed on the 16 nm instance segmentation.
- The two detectors do not share a scale. Compare the connectomes by rank or percentile.
- Read ids as text (README, "Identifiers").
