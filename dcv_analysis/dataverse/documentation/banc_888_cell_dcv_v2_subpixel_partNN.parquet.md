---
filename: banc_888_cell_dcv_v2_subpixel_partNN.parquet
size_bytes: null
size_human: 110.6 GB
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
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_cell_dcv_v2_subpixel_partNN.parquet

## Purpose

This table holds every whole-cell DCV detection in BANC neurons, as the plain export does, with each vesicle's shape measured again at sub-pixel precision and its appearance measured against the local cytoplasm. The paper's per-DCV shape and appearance analyses read this table. Terms are defined in the glossary in `README.md`.

## Provenance

- Producer: `dcv_segmentation/inference/pipeline/build_subpixel_export.py` in github.com/htem/drosophila_dense_core_vesicles, from the plain whole-cell export (`banc_888_cell_dcv_v2.parquet`, made by `generate_instance_seg_cell_level.py`) and the per-row-group measurements of `add_subpixel_geometry.py` (`subpixel_geometry.py`). Every row and every column that is not a shape is the plain export's, in the same order and row groups. The deposit's staging script (`dataverse/stage.py`) split the file by whole row groups into 3 parts under the per-file limit.
- Ids and vintage: uint64 ids, BANC v888 roots; one row per 2D section of a DCV.
- Build record: `banc_888_cell_dcv_v2_subpixel.json` (rows, row groups, columns, md5 of the unsplit file).

## Schema

253,749,465 rows in 448 row groups, 95 columns, over 3 parts. Lengths are in 8 nm px and areas in 8 nm px^2, for every shape column, whichever grid it was measured on; columns ending `_nm` are nanometers.

| column | type | meaning | units |
|---|---|---|---|
| `group_id` | uint64 | Id of the 3D detection. A vesicle is the pair (root id, `group_id`). Repeats across the sections of a detection. | id |
| `label` | uint64 | Id of this 2D piece within its processing block. Not unique across the file. Use `group_id`. |  |
| `z` | int64 | Section index in the EM volume. `global_z_nm` = `z` x section thickness. | section |
| `crop_area` | double | The plain export's `area`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
| `crop_eccentricity` | double | The plain export's `eccentricity`, measured on the 16 nm instance mask. | unitless, 0-1 |
| `crop_perimeter` | double | The plain export's `perimeter`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
| `crop_equivalent_diameter_area` | double | The plain export's `equivalent_diameter_area`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
| `crop_major_axis_length` | double | The plain export's `major_axis_length`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
| `crop_minor_axis_length` | double | The plain export's `minor_axis_length`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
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
| `crop_core_area` | double | The plain export's `core_area`, measured on the 16 nm instance mask. | 8 nm-equivalent px |
| `global_x_nm` | int64 | Centroid of the mask on this section, x. | nm |
| `global_y_nm` | int64 | Centroid of the mask on this section, y. | nm |
| `global_z_nm` | int64 | Position of this section, z. | nm |
| `root_id` | uint64 | BANC neuron the detection belongs to, the v888 root. | id |
| `purity` | float | Share of the 3D detection's 16 nm voxels that lie in `root_id`, its majority-vote neuron. | fraction, 0-1 |
| `low_purity` | bool | TRUE when `purity` is below 0.6. | logical |
| `n_voxels_16nm` | int32 | Voxels in the whole 3D detection, on the 16 nm segmentation. Same value on each of its rows. | 16 x 16 nm x section voxels |
| `z_extent` | int16 | Sections spanned by the 3D detection, last minus first plus 1. | sections |
| `unassigned_reason` | string | Empty when the detection has a root. `background` or `out_of_bounds` when no neuron could be assigned. |  |
| `is_rep` | bool | TRUE on the section with the largest binary (16 nm) area; the plain export's representative row. Use `is_rep_subpixel` with the sub-pixel shapes. | logical |
| `crop_max_diameter_px` | double | The plain export's `max_diameter_px`, measured on the 16 nm instance mask. Not a Feret diameter. | 8 nm-equivalent px |
| `n_slices` | int64 | Rows (sections) this detection has in the table. | sections |
| `area` | double | Area inside the sub-pixel outline: the iso-line of the detector probability at 0.8, traced with marching squares. | 8 nm px^2 |
| `perimeter` | double | Length of the sub-pixel outline. | 8 nm px |
| `equivalent_diameter_area` | double | Diameter of a circle with the same `area`, sqrt(4 `area` / pi). 6.25 px is 50 nm. | 8 nm px |
| `major_axis_length` | double | Major axis of the ellipse with the outline's second moments. | 8 nm px |
| `minor_axis_length` | double | Minor axis of the same ellipse. | 8 nm px |
| `eccentricity` | double | Eccentricity of the same ellipse. 0 is a circle. | unitless, 0-1 |
| `solidity` | double | `area` / area of the outline's convex hull. New; the plain export has no solidity. | fraction, 0-1 |
| `core_area` | double | Area of the outline inset by 2 px (16 nm). | 8 nm px^2 |
| `convexity` | double | Convex-hull perimeter / `perimeter`. 1 when convex, lower when lumpy or notched. | fraction, 0-1 |
| `shape_residual` | double | RMS radial distance of the outline from the ellipse with the same second moments, over the equivalent radius. 0 for an exact ellipse. | ratio |
| `diam_sensitivity` | double | Change of the equivalent diameter when the outline is traced at 0.875 and 1.125 times the probability level, over the diameter. High for a soft edge. | ratio |
| `max_diameter_px` | double | Copy of `equivalent_diameter_area` on the same row. Not a Feret diameter. | 8 nm px |
| `subpixel_ok` | bool | FALSE when no closed outline encloses the detection; the sub-pixel shape columns are then empty. | logical |
| `prob_max` | double | Largest detector probability over the detection's mask, 0-1. | probability |
| `prob_mean` | double | Mean detector probability over the mask. | probability |
| `em_area` | double | `area`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px^2 |
| `em_perimeter` | double | `perimeter`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px |
| `em_equivalent_diameter_area` | double | `equivalent_diameter_area`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px |
| `em_major_axis_length` | double | `major_axis_length`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px |
| `em_minor_axis_length` | double | `minor_axis_length`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px |
| `em_eccentricity` | double | `eccentricity`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | unitless, 0-1 |
| `em_solidity` | double | `solidity`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | fraction, 0-1 |
| `em_core_area` | double | `core_area`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | 8 nm px^2 |
| `em_convexity` | double | `convexity`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | fraction, 0-1 |
| `em_shape_residual` | double | `shape_residual`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | ratio |
| `em_diam_sensitivity` | double | `diam_sensitivity`, measured on an outline traced on the 4 nm EM at half the vesicle's own contrast against its cytoplasm. | ratio |
| `em_subpixel_ok` | bool | FALSE when the EM trace found no contrast or no closed outline; the `em_` shape columns are then empty. | logical |
| `cyto_ref` | double | Local cytoplasm reference: median EM intensity 16 to 48 nm outside the outline, other detections excluded. The denominator of the `cal_` columns. | gray level (0-255) |
| `cyto_ref_sd` | double | Spread of the cytoplasm reference, 1.4826 x its median absolute deviation. | gray level (0-255) |
| `cal_mean` | double | Mean EM intensity inside the outline / `cyto_ref`. Below 1 is darker than the cytoplasm. | ratio |
| `cal_p10` | double | 10th percentile of intensity inside the outline / `cyto_ref`. | ratio |
| `cal_p90` | double | 90th percentile of intensity inside the outline / `cyto_ref`. | ratio |
| `cal_core` | double | Mean intensity of the core (16 nm or more inside the outline) / `cyto_ref`. | ratio |
| `cal_shell` | double | Mean intensity of the shell (0 to 16 nm inside the outline) / `cyto_ref`. | ratio |
| `cal_ring` | double | Mean intensity of the ring (0 to 16 nm outside the outline) / `cyto_ref`. | ratio |
| `cal_halo` | double | Mean intensity of the halo (8 to 24 nm outside the outline) / `cyto_ref`. | ratio |
| `dense_ratio` | double | Core mean / ring mean. Below 1 means a dense core. | ratio |
| `edge_depth` | double | 1 - (darkest point of the radial profile within -12 to +8 nm of the outline) / `cyto_ref`. How dark the edge gets. | fraction |
| `membrane_thickness_nm` | double | Width of the dark band around that darkest point at half its depth. Empty when the darkest point is not a band with lighter values on both sides, as for most dense-cored vesicles. | nm |
| `edge_sharpness` | double | Steepest slope of the radial profile within 12 nm of the outline, over `edge_depth`. | per nm |
| `halo_extent_nm` | double | Distance outside the darkest point at which the profile returns to within 10% of the depth of `cyto_ref`. | nm |
| `core_cv` | double | Standard deviation / mean of intensity inside the core. | ratio |
| `spot_density` | double | Dark spots of a band-pass image (Gaussian 4 nm minus 8 nm) inside the core, per 1,000 nm^2. | per 1,000 nm^2 |
| `hf_fraction` | double | Variance of (EM - its 4 nm Gaussian blur) over the EM variance, inside the core. | fraction, 0-1 |
| `dark_frac` | double | Share of inside pixels darker than halfway from `cyto_ref` to the inside's 5th percentile. | fraction, 0-1 |
| `core_offset` | double | Distance from the darkness-weighted center to the outline's centroid, over the equivalent radius. | ratio |
| `core_fill` | double | Area of the dense core (the largest dark connected region at least 8 nm in from the outline) / area inside the outline. 0 when there is no core. | fraction, 0-1 |
| `core_gap_nm` | double | Equivalent radius of the inside minus that of the dense core: the mean width of the pale gap and membrane. Empty when there is no core. | nm |
| `membrane_frac` | double | Share of angular sectors of the band -8 to +4 nm around the outline that are darker than `cyto_ref` by half `edge_depth` and one `cyto_ref_sd`. How continuous the dark edge is. | fraction, 0-1 |
| `grain_nm` | double | Grain size of the core texture, from the Laplacian-of-Gaussian scale with the most energy. A value at either end of the searched range means the grain is at or beyond it. | nm |
| `grain_strength` | double | That energy over the same scale's energy in the cytoplasm. 1 is no more texture than cytoplasm. | ratio |
| `core_coherence` | double | (l1 - l2) / (l1 + l2) of the structure tensor over the core. 0 isotropic, 1 parallel stripes. | unitless, 0-1 |
| `core_coherence_rel` | double | `core_coherence` minus the same over as many cytoplasm pixels. | unitless |
| `cal_skew` | double | Skewness of intensity inside the outline. Negative means a dark minority, such as a compact core in a pale lumen. | unitless |
| `bimodality` | double | Otsu between-class share of the variance inside the outline. 1 is two clean levels; 0.64 (2/pi) is a single Gaussian level. | fraction, 0-1 |
| `lacunarity` | double | Gliding-box lacunarity of darkness in 12 nm boxes inside the outline, E[M^2] / E[M]^2. 1 is evenly spread; higher is clumped. | ratio |
| `appearance_outline` | int8 | Outline the appearance columns were measured against: 1, the EM outline; 2, the probability outline (when the EM trace failed). | code |
| `is_rep_subpixel` | bool | TRUE on one row per DCV: the section with the largest sub-pixel `area` (ties: higher `prob_mean`, then lower `z`). Count DCVs on these rows. | logical |

## Usage

Read the 3 parts as one dataset.

```r
library(arrow); library(dplyr)
parts <- sprintf("banc_888_cell_dcv_v2_subpixel_part%02d.parquet", 1:3)
x <- open_dataset(parts) |>
  filter(is_rep_subpixel) |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(root_id == "720575941655689945") |>
  select(root_id, group_id, z, area, eccentricity, solidity, cal_mean, global_x_nm, global_y_nm, global_z_nm) |> collect()
```

```python
import pyarrow as pa, pyarrow.dataset as ds
parts = [f"banc_888_cell_dcv_v2_subpixel_part{i:02d}.parquet" for i in range(1, 4)]
f = (ds.field("root_id") == pa.scalar(720575941655689945, pa.uint64())) & ds.field("is_rep_subpixel")
t = ds.dataset(parts).to_table(columns=["root_id", "group_id", "z", "area", "eccentricity", "solidity", "cal_mean"], filter=f)
for c in ["root_id", "group_id"]:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

A full scan takes minutes, because rows are in section order.

## Related files

- `banc_888_cell_dcv_v2_subpixel.json`: column list and build record.
- `banc_888_cell_dcv_triage_call.parquet`: the NP-DCV call per DCV. Join on `root_id` and `group_id`.
- `banc_888_cell_dcv_compartments.parquet`: compartment per detection.
- `table_s1_banc_888_neuron_dcv.csv`: per-neuron counts and densities.

## Notes

- **One row per 2D section.** 253,749,465 rows hold 225,168,143 DCVs. Count DCVs on `is_rep_subpixel` rows. (`root_id`, `group_id`) repeats across the sections of a DCV.
- `is_rep_subpixel` picks the section with the largest sub-pixel `area`; it differs from `is_rep` for 12% of the DCVs that span more than one section.
- Binary shapes moved in 16 nm steps, so which step a vesicle landed on depended on where it fell on the grid. The sub-pixel outline moves continuously. The binary values are kept as `crop_<name>`; there is no `crop_solidity`.
- Appearance columns are measured on the raw EM at 4 nm and normalized to the local cytoplasm, so staining and section brightness cancel within a vesicle.
- `em_` columns (BANC only): the same 11 shape measures and `em_subpixel_ok`, traced on the 4 nm EM, where the image, not the detector, sets the edge. The detector mask still places the cytoplasm reference and picks the object.
- `membrane_thickness_nm` and `halo_extent_nm` are often empty: most dense-cored vesicles have no dark membrane band apart from the core.
- Coordinates: BANC nm, native. README, "From a detection to the EM", gives the conversion.
- The two detectors do not share a scale. Compare the connectomes by rank or percentile.
- Read ids as text (README, "Identifiers").
