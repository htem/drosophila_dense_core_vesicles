# Dense core vesicles map neuropeptide signaling across the fly brain-and-cord

**Dataset:** [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ)
**Paper:** Azatian, Delgado, et al. (2026), *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*.
**Code:** [github.com/htem/drosophila_dense_core_vesicles](https://github.com/htem/drosophila_dense_core_vesicles)
**License:** CC BY 4.0 for this deposit. FAFB images are CC BY-NC 4.0 (see "Electron microscopy data").

We detected dense core vesicles (DCVs) in two electron microscopy (EM) connectomes of the adult female fly: FAFB, a whole brain (FlyWire v783), and BANC, a brain and nerve cord (v888). This deposit holds the detections, per-neuron and per-cell-type tables, placement-class calls, the share of each neuron's DCVs called neuropeptidergic, ground truth, detector weights and the tables needed to redraw the figures.

## Where to start

| You want | Start with |
|---|---|
| DCV counts and densities for a neuron | `dcv_data/derived/supplemental_data/supplemental_data_file_1.csv` (BANC), `_2.csv` (FAFB) |
| Which cell types are DCV-rich | `dcv_data/derived/supplemental_data/supplemental_data_file_3.csv` |
| Every detected vesicle, with its position and measurements | `dcv_detections/banc/`, `dcv_detections/fafb/` |
| The share of a neuron's DCVs called NP-DCVs | `soma_np_share` in Supplemental Data 1 (BANC) and 2 (FAFB) |
| Each detection's placement class, and whether that class is enriched in DCV-poor neurons | `dcv_detections/banc/banc_888_cell_dcv_np_class.parquet`, `dcv_detections/fafb/fafb_783_cell_dcv_np_class.parquet` |
| A look at each DCV-rich cell type | `dcv_data/derived/supplemental_information/supplemental_information_2.pdf` |
| To redraw the figures | `dcv_data/derived/figure_inputs/figure_inputs.zip` and the analysis code (github.com/htem/drosophila_dense_core_vesicles) |

Each file has its own description in `documentation/`: its purpose, how it was made, every column and how to read it.

## Glossary

| Term | Meaning |
|---|---|
| DCV | Dense core vesicle: a vesicle at least 50 nm in diameter, bounded by an electron-dense elliptical membrane, whose lumen contains pixels darker than the surrounding cytoplasm. Neurons store neuropeptides in DCVs. |
| Detection | One DCV found by the detector: a 3D object with one row per 2D section in the detection files. |
| Whole-cell detections | All detections in a neuron, wherever they lie. |
| Soma detections | The same detector's detections whose position falls inside a soma mask. |
| Soma mask | The neuron's own segmentation around its cell body, with the nucleus removed. It is a geometric test, so a soma can hold a detection assigned to another neuron. It differs from the `soma` compartment, which is skeleton cable within 5 um geodesic distance of the root. |
| Soma model, whole-cell model | Names in the Supplemental Data columns and Methods for these two sets of measurements. There is one trained detector per connectome. Its soma scores come from the masks above and its whole-cell values from all detections. |
| Soma DCV density | `dcv_vol_nm3` / `soma_vol_nm3`, a unitless volume fraction. Do not divide `dcv_voxels` by `soma_voxels`: DCV voxels are 8 nm and soma voxels 64 nm in plane, so they differ 64-fold. |
| Excluded from soma analyses | Neurons whose somata lie outside the volume: `flow` afferent in both connectomes, and FAFB ascending neurons. Sensory neurons with a soma in the volume keep their score. |
| Placement class | A group of whole-cell detections with similar size, shape and intensity, fitted on 14 measurements of the 16 nm instance segmentation. BANC has 20 classes (4 enriched in DCV-poor neurons, 16 other classes) and FAFB 14 (3 enriched in DCV-poor neurons, 11 other classes). A class id is `cls` (the same number is `class_id` or `discovered_class` in some files). `display_id` (`display_class`) is the number printed in the figures. Classes are fitted per connectome, so numbers do not correspond between connectomes. |
| Class enriched in DCV-poor neurons | A placement class whose detections are enriched in DCV-poor neurons (log2 above 0.33, 95% interval above 0, and enriched in each hemisphere). The other placement classes are "other classes". In the class tables this verdict is `call_final` (`non-NP` for a class enriched in DCV-poor neurons, `NP` for the others) and `is_np` (TRUE for the others); those column names predate the terms used here and do not mean the detection is an NP-DCV. The whole-cell analyses of Figure 3 and its supplements use the detections in the other classes. |
| NP-DCV | NP means neuropeptidergic. An NP-DCV is a DCV that the triage network, a classifier trained on DCVs of cell types of known status, calls neuropeptidergic. The network scored a sample of each neuron's DCVs; `soma_np_share` in Supplemental Data 1 and 2 is the share of the sampled DCVs it called NP, taken over the soma DCVs where 10 or more were sampled (`soma_np_share_source`). Soma NP-DCV density is soma DCV density x `soma_np_share` (`soma_np_dcv_density`). Soma detections have no placement class of their own: to give one a class, join it to the whole-cell class table on neuron id and `group_id`. |
| DCV-rich | A property of a cell type, not of a neuron: the median soma NP-DCV density of its neurons exceeds its connectome's NP-DCV cut, 0.007137 in BANC and 0.006439 in FAFB, which make 1,833 BANC and 1,748 FAFB cell types DCV-rich (`dcv_detections/thresholds/`). Supplemental Data 3 groups BANC neurons under a FAFB name where one exists and leaves out groups named only by BANC's provisional `auto:` FAFB guesses, so it has 1,814 BANC rows above the cut. Sensory types have no soma in the volume, so they use axonal detections per um3 of axon, cut at 28 in BANC and 17.1 in FAFB. The two detectors do not share a scale. Compare connectomes by rank or percentile. `fafb_rich` and `banc_rich` in Supplemental Data 3 are soma calls, so a sensory type called only on the axonal cut reads FALSE there. `dcv_rich` in Supplemental Data 1 and 2 uses the axonal call for afferent neurons and the soma call for all others. Axonal calls are in `sensory_types` of `dcv_detections/thresholds/cell_dcv_threshold.rds` and `cell_dcv_threshold_banc.rds`. |
| DCV-poor | A cell type whose median soma DCV density is below the 5th percentile of cell-type medians, pooling connectivity types: below 0.0026 in BANC (543 of 10,861 types) and 0.0014 in FAFB (395 of 7,900). |

## File names

`_v2` and `_reannot_v2` name the detector behind a file: `_reannot_v2` is the FAFB detector, trained on re-annotated FAFB soma ground truth, and `_v2` is the BANC detector. `_v2_merged` and `_v6_merged` mark soma assignments merged across processing blocks. These suffixes are part of a name. Each table here has one version.

Inside the zips, file names keep their code prefixes. `data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv`, `supplemental_data_2_cluster_membership.csv` and `supplemental_data_3_peptide_receptor_pairs.csv` hold or feed Supplemental Data 3, 4 and 5. The `f6_`, `fig6_` and `screen_` files in `neuromodulation_model_inputs.zip` are the inputs of the neuromodulation model (Figure 7); their prefixes are file names, not figure numbers.

## Identifiers

Ids are 64-bit integers. Read them as text, or as unsigned 64-bit integers, because a double loses digits and joins then fail without an error. A vesicle is the pair (neuron id, `group_id`).

| Column | Means | Files |
|---|---|---|
| `root_id` | The v888 root in BANC, the v783 root in FAFB | whole-cell detections, class and compartment tables, soma assignments, Supplemental Data 1 and 2, cluster tables, `banc_888_annotations_cache.feather` |
| `root_id` (live) | The root in the live BANC segmentation when the table was made. Do not join on it. | `banc_888_meta.feather` |
| `banc_888_id` | The v888 root, the same value as `root_id` above | BANC soma scores and soma detections, `banc_888_meta.feather`, `banc_888_metrics.feather` |
| `fafb_783_id` | The v783 root, the same value as `root_id` above | FAFB soma scores and soma detections, `fafb_783_meta.feather`, `fafb_783_verified_annotations.csv` |
| `root_783` | The v783 root | `fafb_783_meta_np.csv` |
| `id` | The neuron's root | `banc_888_axonal_dcv_density.csv`, `fafb_783_axonal_dcv_density.csv` |
| `nucleus_id` | The nucleus of a soma. One neuron can have more than one, and a soma table is keyed on this | soma tables, Supplemental Data 1 and 2 |
| `group_id` | One detection, unique only within a neuron, so always join on neuron id and `group_id`. `from_group_id` and `to_group_id` are `group_id` values in the boundary merge tables | detection, class and compartment tables |
| `pre`, `post`, `pre_root_id`, `post_root_id` | Presynaptic and postsynaptic neurons | edgelists and synapse tables |

## Which rows are vesicles
The whole-cell detection files have one row per 2D section. A vesicle spans one or more sections. Count vesicles with `is_rep_subpixel`, which marks each vesicle's widest section. `area` is the sub-pixel area in 8 nm-equivalent pixels (the 16 nm binary-mask value is `crop_area`), so a vesicle's volume is its summed `area` x 8 nm x 8 nm x the section thickness (40 nm in FAFB, 45 nm in BANC).

## Electron microscopy data
We do not re-host the EM. Find it here, and see each source's page for its terms:

| Dataset | Where | Resolution | Coordinate frame of our files |
|---|---|---|---|
| BANC | BossDB, [bossdb.org/project/bates_phelps_kim_yang2025](https://bossdb.org/project/bates_phelps_kim_yang2025), [doi:10.60533/boss-2025-941r](https://doi.org/10.60533/boss-2025-941r) | 4 x 4 x 45 nm | BANC, nanometers |
| FAFB | BossDB, [bossdb.org/project/flywire](https://bossdb.org/project/flywire); FlyWire's aligned images: `precomputed://gs://microns-seunglab/drosophila_v0/alignment/image_rechunked`. Original release: Zheng, Lauritzen et al. 2018, [temca2data.org](https://temca2data.org) | 4 x 4 x 40 nm | FlyWire (FAFB14.1), nanometers |

### From a detection to the EM
Positions are in nanometers in the columns `global_x_nm`, `global_y_nm`, `global_z_nm`.

- **BANC, 4 nm.** Divide by the voxel size: x / 4, y / 4, z / 45.
- **BANC, public bucket** (`precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0`, 8 nm at its finest scale). x / 8, y / 8, z / 45.
- **FAFB, FlyWire images.** At 4 nm resolution, x / 4, y / 4, z / 40. At 8 nm (`mip=1`), x / 8, y / 8, z / 40. Both are true. In the public volume the 4 nm scale is a placeholder with no image data, so read `mip=1`. CloudVolume indexes these images in absolute coordinates, with no further offset. We checked this on 80 DCVs from the public volume: the center was darker than its surround by 31.8 gray levels at the computed section, and by 17.0 and 16.6 one section either side.
- **FAFB, FAFB14 images** (for example CATMAID, or the CLAHE volume at `gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe`). These are a different alignment, offset from FlyWire by a median of about 719 nm in xy. Convert first, with `fafbseg::flywire2fafb()` in R (`method = "mapmany"`), then divide by the voxel size.

Detection masks are in `dcv_detections/<dataset>/volumes/`: the detector's probability volume and the instance segmentation (16 nm, threshold 0.8), as zarr stores zipped in numbered parts. Unzip every part of one store into the same folder. The segmentation can also be viewed in Neuroglancer through [neuromaps.app](https://neuromaps.app).

### From ground truth to the EM
`dcv_data/ground_truth/` holds annotated cutouts as Zarr. Each has the EM at `volumes/em` and the annotation at `volumes/dcv_annot`, indexed (z, y, x). `documentation/` says which set trained which model.

A per-cutout position index is coming from the authors, for FAFB and BANC together. Until then, `center` in the tables at [github.com/htem/dcv-gt](https://github.com/htem/dcv-gt) gives each FAFB cutout's center in FlyWire voxels (4 x 4 x 40 nm), and the webKnossos links there give BANC positions.

## Worked example: one neuron, from detections to EM

This takes one BANC neuron, reads every section row, computes each vesicle's volume, joins the NP call and cuts an EM crop. Each read scans a large file, because rows are in section order, so expect minutes.

### Python

```python
import glob
import pandas as pd, pyarrow as pa, pyarrow.dataset as ds
from cloudvolume import CloudVolume

root = 720575941655689945              # a BANC L2 neuron, 88 vesicles
is_root = ds.field("root_id") == pa.scalar(root, pa.uint64())

# Every section row of this neuron
parts = sorted(glob.glob("dcv_detections/banc/banc_888_cell_dcv_v2_subpixel_part*.parquet"))
rows = ds.dataset(parts).to_table(
    columns=["group_id", "z", "area", "is_rep_subpixel", "global_x_nm", "global_y_nm", "global_z_nm"],
    filter=is_root).to_pandas()

# One row per vesicle. BANC sections are 45 nm; FAFB sections are 40 nm
vesicles = rows.groupby("group_id").agg(n_sections=("z", "size"), summed_area=("area", "sum"))
vesicles["volume_nm3"] = vesicles.summed_area * 8 * 8 * 45

# The final NP call. A vesicle with no row has no class and counts as not NP
calls = ds.dataset("dcv_detections/banc/banc_888_cell_dcv_np_class.parquet").to_table(
    columns=["group_id", "display_id", "is_np"], filter=is_root).to_pandas().set_index("group_id")
vesicles = vesicles.join(calls)
vesicles["is_np"] = vesicles.is_np.fillna(False).astype(bool)

# Position of each vesicle: its widest section
positions = rows[rows.is_rep_subpixel].set_index("group_id")
v = positions.loc[vesicles.index[vesicles.is_np][0]]

# BANC EM, 8 nm: a 512 nm square centered on the vesicle
em = CloudVolume("precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0",
                 mip=0, use_https=True, fill_missing=True)
x, y, z = int(v.global_x_nm / 8), int(v.global_y_nm / 8), int(v.global_z_nm / 45)
crop = em[x - 32:x + 32, y - 32:y + 32, z].squeeze()
```

For FAFB, read `dcv_detections/fafb/fafb_783_cell_dcv_reannot_v2_subpixel_part*.parquet` and `dcv_detections/fafb/fafb_783_cell_dcv_np_class.parquet`, and a root such as `720575940647337524`. Use 40 nm in the volume, and read FlyWire's images at their 8 nm scale, which is `mip=1`.

```python
em = CloudVolume("precomputed://gs://microns-seunglab/drosophila_v0/alignment/image_rechunked",
                 mip=1, use_https=True, fill_missing=True)
x, y, z = int(v.global_x_nm / 8), int(v.global_y_nm / 8), int(v.global_z_nm / 40)
crop = em[x - 32:x + 32, y - 32:y + 32, z].squeeze()
```

### R

```r
library(arrow); library(dplyr)
root <- "720575941655689945"

# Every section row of this neuron, with ids as text
rows <- open_dataset(Sys.glob("dcv_detections/banc/banc_888_cell_dcv_v2_subpixel_part*.parquet")) |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(root_id == root) |>
  select(group_id, z, area, is_rep_subpixel, global_x_nm, global_y_nm, global_z_nm) |>
  collect()

# One row per vesicle. BANC sections are 45 nm; FAFB sections are 40 nm
vesicles <- rows |>
  group_by(group_id) |>
  summarise(n_sections = n(), summed_area = sum(area)) |>
  mutate(volume_nm3 = summed_area * 8 * 8 * 45)

# The final NP call. A vesicle with no row has no class and counts as not NP
calls <- open_dataset("dcv_detections/banc/banc_888_cell_dcv_np_class.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(root_id == root) |>
  select(group_id, display_id, is_np) |>
  collect()
vesicles <- vesicles |>
  left_join(calls, by = "group_id") |>
  mutate(is_np = coalesce(is_np, FALSE))

# EM through CloudVolume in Python. Use the FAFB path, mip and 40 nm above for FAFB
v <- rows |> filter(is_rep_subpixel, group_id == vesicles$group_id[vesicles$is_np][1])
cv <- reticulate::import("cloudvolume")
em <- cv$CloudVolume("precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0",
                     mip = 0L, use_https = TRUE, fill_missing = TRUE)
x <- as.integer(v$global_x_nm / 8); y <- as.integer(v$global_y_nm / 8); z <- as.integer(v$global_z_nm / 45)
s <- reticulate::import_builtins()$slice
crop <- em$`__getitem__`(reticulate::tuple(s(x - 32L, x + 32L), s(y - 32L, y + 32L), s(z, z + 1L)))
```

## From a figure to its files

Every page and panel is in `dcv_data/derived/figures/figures.zip`. This table says which deposited files feed each page. The Tables column counts the tables each page reads from `dcv_data/derived/figure_inputs/figure_inputs.zip`. Every page also reads neuron identity through the metadata in `reproducibility/connectome/` and the annotations in `reproducibility/annotations/`.

| Page | Panels | Files outside the zip | Tables in `figure_inputs.zip` | Note |
|---|---|---|---|---|
| Figure 1 | 13 | `banc_888_cell_dcv_v2.parquet`, `banc_888_soma_dcv_density_scores_v2.parquet`, `cell_dcv_threshold.rds`, `cell_dcv_threshold_banc.rds`, `fafb_783_cell_dcv_reannot_v2.parquet`, `fafb_783_soma_dcv_density_scores_reannot_v2.parquet`, `fafb_783_synapses.parquet`, `np_negative_types.csv`, `peptidergic_threshold.rds` | 8 |  |
| Figure 2 | 9 | `banc_888_cell_dcv_compartments.parquet`, `banc_888_cell_dcv_np_class.parquet`, `banc_888_class_layout.parquet`, `banc_888_meta.feather`, `banc_888_population_rows.parquet`, `primary_neurite_skeletons.zip` | 62 |  |
| Figure 3 | 10 | `fafb_783_cell_dcv_compartments.parquet`, `fafb_783_cell_dcv_np_class.parquet`, `fafb_783_meta.feather`, `fafb_783_synapses.parquet`, `peptidergic_threshold.rds` | 35 |  |
| Figure 4 | 11 | `banc_888_annotations_cache.feather`, `cell_dcv_threshold.rds`, `peptidergic_threshold.rds` | 11 |  |
| Figure 5 | 5 | `banc_888_annotations_cache.feather`, `banc_888_axonal_dcv_density.csv`, `banc_888_peptide_map.csv`, `banc_influence_calculator.rds`, `cell_dcv_threshold.rds`, `cell_dcv_threshold_banc.rds`, `efferent_subclass_backward_influence_silenced.parquet`, `fafb_783_axonal_dcv_density.csv`, `fafb_783_peptide_map.csv`, `peptidergic_threshold.rds`, `sensory_modality_region_influence_all_targets_silenced.parquet` | 22 |  |
| Figure 6 | 7 | `banc_cluster_to_effector_influence.rds`, `banc_dcv_connectivity_umap.rds`, `banc_dcv_connectivity_umap_joint.rds`, `cell_dcv_threshold.rds`, `fafb_783_simple_edgelist.feather`, `peptidergic_threshold.rds` | 5 | Also reads the BANC edgelist from the BANC deposit. |
| Figure 7 | 10 | `neuromodulation_model_inputs.zip` | 0 | Reads only the model files. |
| Figure S1 | 11 | `banc_888_annotations_cache.feather`, `banc_888_soma_dcv_coordinates_enriched_metrics_v2.parquet`, `dcv_ground_truth_*.zip`, `fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet`, `fafb_783_synapses.parquet`, `peptidergic_threshold.rds` | 18 |  |
| Figure S2 | 18 | `fafb_783_synapses.parquet`, `peptidergic_threshold.rds` | 1 |  |
| Figure S3 | 2 | `peptidergic_threshold.rds` | 16 |  |
| Figure S4 | 8 | `banc_888_axonal_dcv_density.csv`, `banc_888_metrics.feather`, `cell_dcv_threshold.rds`, `peptidergic_threshold.rds` | 24 | Also reads the BANC edgelist from the BANC deposit, and single-cell atlases. |
| Figure S5 | 9 | `banc_888_axonal_dcv_density.csv`, `banc_888_peptide_map.csv`, `cell_dcv_threshold.rds`, `cell_dcv_threshold_banc.rds`, `fafb_783_axonal_dcv_density.csv`, `fafb_783_peptide_map.csv`, `peptidergic_threshold.rds` | 27 | Also reads the single-cell atlases, not deposited here. |
| Figure S6 | 1 | `cell_dcv_threshold.rds`, `peptidergic_threshold.rds` | 7 | Also reads the single-cell atlases, not deposited here. |
| Figure S7 | 2 | none | 4 | Also reads the single-cell atlases, not deposited here. |
| Figure S8 | 7 | `fafb_783_cell_dcv_compartments.parquet`, `fafb_783_cell_dcv_efferent_compartments.parquet`, `fafb_783_cell_dcv_primary_neurite.parquet`, `fafb_783_cell_dcv_np_class.parquet`, `fafb_783_class_layout.parquet`, `fafb_783_population_rows.parquet`, `primary_neurite_skeletons.zip` | 62 |  |
| Figure S9 | 6 | `banc_888_population_rows.parquet`, `banc_888_meta.feather`, `fafb_783_population_rows.parquet` | 56 |  |
| Figure S10 | 6 | none | 0 | Drawn from classifier outputs. Its crops and weights are not deposited, and the panels are in `figures.zip`. |
| Figure S11 | 12 | `fafb_783_meta.feather`, `fafb_783_synapses.parquet`, `peptidergic_threshold.rds` | 41 |  |
| Figure S12 | 6 | `fafb_783_meta.feather`, `fafb_783_synapses.parquet` | 24 |  |
| Figure S13 | 5 | `peptidergic_threshold.rds` | 6 |  |
| Figure S14 | 2 | `peptidergic_threshold.rds` | 16 |  |
| Figure S15 | 4 | `peptidergic_threshold.rds` | 3 |  |
| Figure S16 | 6 | none | 4 | Also reads the BANC edgelist from the BANC deposit. |
| Figure S17 | 5 | `banc_888_annotations_cache.feather`, `banc_influence_calculator.rds`, `cell_dcv_threshold.rds`, `cell_dcv_threshold_banc.rds`, `efferent_subclass_backward_influence_silenced.parquet`, `peptidergic_threshold.rds`, `sensory_modality_region_influence_all_targets_silenced.parquet` | 9 |  |
| Figure S18 | 5 | `banc_dcv_connectivity_umap.rds`, `banc_dcv_connectivity_umap_joint.rds`, `fafb_783_simple_edgelist.feather`, `peptidergic_threshold.rds` | 3 | Also reads the BANC edgelist from the BANC deposit. |
| Figure S19 | 8 | `banc_cluster_to_effector_influence.rds`, `cell_dcv_threshold.rds`, `cluster_names.csv`, `peptidergic_threshold.rds` | 5 |  |
| Figure S20 | 7 | `neuromodulation_model_inputs.zip` | 0 | Reads only the model files. |

## Other resources
| Resource | Where |
|---|---|
| BANC connectome | Harvard Dataverse, [doi:10.7910/DVN/7WTH1N](https://doi.org/10.7910/DVN/7WTH1N); [Codex](https://codex.flywire.ai/banc) |
| FAFB connectome | [FlyWire Codex](https://codex.flywire.ai) |
| The DCV detector as a Python package, `dcvdetect`: runs the trained detectors on new EM and fine-tunes them | [GitHub](https://github.com/htem/dcvdetect); Zenodo [doi:10.5281/zenodo.24693671](https://doi.org/10.5281/zenodo.24693671) (v1.0.0) |
| Literature annotation of neuropeptide expression, `drosophila_neuropeptides` | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.24693672](https://doi.org/10.5281/zenodo.24693672) (v1.2.0) |
| Single-cell atlases | Not deposited here. GEO and Zenodo accessions are in the code repository's `data/sources/single_cell_sources.csv`, and `python/fetch/fetch_single_cell_atlases.py` downloads them. A few authors' files are not public; the code names them and says to contact those authors |
| Mitochondrion tables | Not deposited here. Per-neuron summaries used in figures are in `dcv_data/derived/figure_inputs/figure_inputs.zip` |

## Folders
| Folder | Holds |
|---|---|
| `dcv_detections/banc/`, `dcv_detections/fafb/` | Every detection: soma per-vesicle tables, whole-cell detections (sub-pixel measurements, in parts), soma assignments, block-boundary merges, each detection's compartment and placement class, per-soma scores and axonal density per neuron |
| `dcv_detections/<dataset>/volumes/` | Probability and instance volumes (zarr, zipped in parts) |
| `dcv_detections/thresholds/` | DCV-rich cuts |
| `dcv_detections/models/` | Detector weights |
| `dcv_data/ground_truth/` | Annotated EM cutouts (zarr, zipped) |
| `dcv_data/derived/` | Supplemental Data and Information, clusters, neuropeptide ground truth as applied, figure inputs, figures, `numbers.csv` (every statistic the paper quotes), and inputs that are slow to recompute |
| `dcv_data/connectome_snapshots/` | Connectome tables as the paper read them |
| `drosophila_neuropeptides/` | flyconnectome/drosophila_neuropeptides at the commit used, and its `gt_np_data.csv` |
| `documentation/` | One description per file |

**Files in parts.** Files over the 46.6 GB per-file limit are split. A parquet split into `_part01`, `_part02`, ... keeps the original row order and row groups: read all parts as one table (`pyarrow.dataset.dataset(sorted(parts))`, or `arrow::open_dataset(parts)` in R). A zarr store split into `.part01.zip`, `.part02.zip`, ... rebuilds when every part is unzipped into the same folder.

## Citing
Cite the paper and this deposit, and the EM and connectome sources: BANC, Bates et al. (2026), [doi:10.1038/s41586-026-10735-w](https://doi.org/10.1038/s41586-026-10735-w); FlyWire, Dorkenwald et al. (2024), [doi:10.1038/s41586-024-07558-y](https://doi.org/10.1038/s41586-024-07558-y), and Schlegel et al. (2024), [doi:10.1038/s41586-024-07686-5](https://doi.org/10.1038/s41586-024-07686-5); FAFB, Zheng et al. (2018), [doi:10.1016/j.cell.2018.06.019](https://doi.org/10.1016/j.cell.2018.06.019). Please cite `drosophila_neuropeptides` if you use the neuropeptide annotations.

Suggested citation for this deposit: Azatian, Y., Delgado, K.M., et al. (2026). Data for: Dense core vesicles map neuropeptide signaling across the fly brain-and-cord. Harvard Dataverse. [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ).
