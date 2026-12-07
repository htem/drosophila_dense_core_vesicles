---
filename: fafb_783_population_rows.parquet
size_bytes: 460872781
size_human: 460.9 MB
md5: 793fa90816d31579e961c7e7cb25f2ae
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: null
description: 'FAFB NP-DCVs behind the contrastive CNN and the 4 nm mask features: one row per selected
  primary-neurite or linker NP-DCV of a DCV-rich cell type. Serves Figure 7 and Figure S20 and Methods,
  "4 nm mask features" and "Contrastive network of NP-DCVs". Producers: O2 cluster script fig2_step2p/select_2p.py,
  rows_2p.py.'
categories:
- Data
directoryLabel: dcv_data/derived/dcv_appearance
restrict: false
tabIngest: false
---

# fafb_783_population_rows.parquet

## Purpose

This table lists the FAFB DCVs in the primary neurite and linker that the appearance analyses use, with their measurements, splits and identity. Terms are defined in the glossary in `README.md`.

## Provenance

Producers `O2 cluster script fig2_step2p/select_2p.py` and `rows_2p.py`. A row is an `is_rep` whole-cell detection in the primary neurite or linker, in a placement class not enriched in DCV-poor neurons, below the clear-core cut, in a DCV-rich cell type, passing the artifact filter, in a neuron with at least 20 such DCVs. Compartments come from `fafb_783_cell_dcv_compartments.parquet` with `fafb_783_cell_dcv_efferent_compartments.parquet` and `fafb_783_cell_dcv_primary_neurite.parquet` on top.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `store_row` | int64 | Row of this DCV in the 4 nm crop store. The store is not deposited. | integer |
| `src_row` | int64 | Row in the store a reused crop came from; -1 if the crop was newly cut. | integer |
| `row_2b` | int64 | Row in the first crop store; -1 if none. Bookkeeping. | integer |
| `src` | string | `step2b`: crop reused. `add`: crop newly cut. |  |
| `in_2j` | bool | Bookkeeping for crop reuse. Do not use. | logical |
| `root_id` | int64 | Neuron. | id |
| `group_id` | int64 | Detection, as in the detection table. | id |
| `class_id` | int16 | Placement class id (README, glossary). | integer |
| `core_ring` | float | Core mean over ring mean. Rows pass the clear-core cut, below 1.00. | ratio |
| `compartment` | string | `primary_neurite` or `linker`. |  |
| `trunk_source` | string | How this neuron's primary neurite and linker were defined: `split`, `nerve_bundle` or `primary_neurite`. |  |
| `cell_type` | string | Cell type. |  |
| `ctype` | string | Cell type with connectivity types pooled. The unit of analysis. |  |
| `side` | string | Side. |  |
| `super_class` | string | Super class. |  |
| `cell_class` | string | Cell class. |  |
| `flow` | string | Flow. |  |
| `region` | string | Region. |  |
| `z` | int64 | Section. | section |
| `global_x_nm` | int64 | Position x. | nm |
| `global_y_nm` | int64 | Position y. | nm |
| `global_z_nm` | int64 | Position z. | nm |
| `equivalent_diameter_area` | double | From the detection table. | 8 nm-equivalent px |
| `ref` | float | Reference level: median gray level of the annulus around the DCV. | gray level |
| `ref_sd` | float | Robust spread of that annulus, (q75 - q25) / 1.349. | gray level |
| `n_ann` | float | Pixels in the annulus. | px |
| `a_half` | float | Pixels (16 nm2 each) of the region at half contrast to `ref`, with holes filled. | px |
| `n_own` | float | Pixels (16 nm2 each) in the DCV's own mask. | px |
| `in_mean` | float | Mean intensity inside the mask. | gray level |
| `diam_em_nm` | float | 8 x sqrt(`a_half` / pi). | nm |
| `log_diam` | float | log(`diam_em_nm`). | log nm |
| `log_diam_mask` | float | log(8 x sqrt(`n_own` / pi)). | log nm |
| `ratio_dens` | float | 1 - `in_mean` / `ref`. | ratio |
| `h_diameter` | float | Equivalent diameter of the mask, robust z-score on this connectome's training rows. | z |
| `h_darkness` | float | 1 minus the mean level of the mask rings, robust z-score on this connectome's training rows. | z |
| `h_centre_edge` | float | Center level minus edge level, robust z-score on this connectome's training rows. | z |
| `h_rim` | float | Level in a 12 nm band around the mask, robust z-score on this connectome's training rows. | z |
| `h_contrast` | float | Core-to-surround contrast, robust z-score on this connectome's training rows. | z |
| `h_core_frac` | float | Dense-core share of the mask, robust z-score on this connectome's training rows. | z |
| `h_halo_frac` | float | Lucent-halo share of the outer half, robust z-score on this connectome's training rows. | z |
| `h_edge_sharp` | float | Membrane sharpness, robust z-score on this connectome's training rows. | z |
| `h_axis_ratio` | float | Minor over major axis, robust z-score on this connectome's training rows. | z |
| `h_solidity` | float | Solidity of the mask, robust z-score on this connectome's training rows. | z |
| `h_tex_sd` | float | Texture beyond the profile, robust z-score on this connectome's training rows. | z |
| `h_tex_hf` | float | Fine-grain texture, robust z-score on this connectome's training rows. | z |
| `h_core_off` | float | Core offset over radius, robust z-score on this connectome's training rows. | z |
| `known_peptides` | string | Neuropeptides reported for the type. |  |
| `evidence` | string | `protein_expression` or `gene_expression`. |  |
| `ftype` | string | FAFB name of the type, connectivity types pooled. |  |
| `display_class` | int16 | Placement class number as printed in the figures. | integer |
| `tkey` | string | Key that assigns the type to a split. |  |
| `split` | string | Split of the cell type: `train`, `val` or `test`. |  |
| `guard` | bool | TRUE for a training-split type kept out of training because its FAFB match is held out. FALSE on every row in FAFB. | logical |
| `trainable` | bool | In the training split, not guarded, in a neuron with at least 8 such DCVs. | logical |
| `ph` | int8 | Crop phase, 2 x (y0 mod 2) + (x0 mod 2) of the crop origin. | 0 to 3 |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_population_rows.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  select(root_id, group_id, ctype, compartment, split, h_diameter) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_population_rows.parquet", columns=['root_id', 'group_id', 'ctype', 'compartment', 'split', 'h_diameter'])
for c in ['root_id', 'group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_reannot_v2.parquet`: the detections.
- `fafb_783_cell_dcv_triage_call.parquet`: the NP-DCV call per DCV.
- `peptidergic_threshold.json`: the DCV-rich cuts.

## Notes

- 4,638,672 rows, 7,846 neurons, 1,863 cell types. Figures draw the left and right neurons: 4,537,500 DCVs, 7,815 neurons, 1,843 cell types.
- `trunk_source`: `split` 4,186,390 rows, `primary_neurite` 238,336, `nerve_bundle` 213,946.
- Crops are not deposited. Cut them from the EM with `global_x_nm`, `global_y_nm` and `global_z_nm` (README, "From a detection to the EM").
- `root_id` and `group_id` are int64 here. Read them as text.
