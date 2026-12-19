# Dense core vesicles map neuropeptide signaling across the fly brain-and-cord

**Dataset:** [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ)
**Paper:** Azatian, Delgado, et al. (2026), *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*.
**Code:** [github.com/htem/drosophila_dense_core_vesicles](https://github.com/htem/drosophila_dense_core_vesicles)
**License:** CC BY 4.0 for this deposit. FAFB images are CC BY-NC 4.0 (see "Electron microscopy data").

We detected dense core vesicles (DCVs) in two electron microscopy (EM) connectomes of the adult female fly: FAFB, a whole brain (FlyWire v783), and BANC, a brain and nerve cord (v888). This deposit holds the detections, the call on each whole-cell DCV as neuropeptidergic (NP-DCV) or not, per-neuron and per-cell-type tables, the compartment of each whole-cell DCV, mitochondrion to neuron tables for both connectomes, ground truth, the weights of the trained networks (detector, triage network and the appearance networks of Figure 7) and the tables needed to redraw the figures.

## Where to start

| You want | Start with |
|---|---|
| DCV counts and densities for a neuron | `dcv_data/derived/supplemental_data/table_s1_banc_888_neuron_dcv.csv` (BANC, Table S1), `table_s2_fafb_783_neuron_dcv.csv` (FAFB, Table S2) |
| Which cell types are DCV-rich | `dcv_data/derived/supplemental_data/table_s3_cell_type_census.csv` (Table S3) |
| Every detected vesicle, with its position and measurements | `dcv_detections/banc/`, `dcv_detections/fafb/` |
| Whether a DCV is an NP-DCV | `dcv_detections/banc/banc_888_cell_dcv_triage_call.parquet`, `dcv_detections/fafb/fafb_783_cell_dcv_triage_call.parquet` (`is_np`) |
| NP-DCV counts for a neuron | `dcv_detections/banc/banc_888_np_dcv_per_neuron.csv.gz`, `dcv_detections/fafb/fafb_783_np_dcv_per_neuron.csv.gz` |
| The share of a neuron's DCVs called NP-DCVs, and its cell body NP-DCV density | `soma_np_share` and `soma_np_dcv_density` in Table S1 (BANC) and Table S2 (FAFB); `*_np_dcv_soma_density.csv.gz` |
| NP-DCVs by compartment, and NP-DCVs per um of cable | `dcv_data/derived/compartments/` |
| Cytonemes (cell body processes carrying NP-DCVs) | `dcv_data/derived/cytoneme_census/` |
| Mitochondria and the neuron that holds each | `dcv_data/derived/mitochondria/` (two tables, created by Noah Pettit) |
| The compartment (axon, dendrite, linker, primary neurite, cell body) of each whole-cell DCV | `dcv_detections/banc/banc_888_cell_dcv_compartments.parquet`, `dcv_detections/fafb/fafb_783_cell_dcv_compartments.parquet` |
| A look at each DCV-rich cell type | `dcv_data/derived/supplemental_information/data_s1_dcv_rich_cell_type_gallery.pdf` (Data S1) |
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
| Soma DCV density | `dcv_vol_nm3` / `soma_vol_nm3`, a unitless volume fraction. Do not divide `dcv_voxels` by `soma_voxels`: DCV voxels are 8 nm and soma voxels 64 nm in plane, so they differ 64-fold. |
| Excluded from soma analyses | Neurons whose somata lie outside the volume: `flow` afferent in both connectomes, and FAFB ascending neurons. Sensory neurons with a soma in the volume keep their score. |
| Placement class | A group of whole-cell detections with similar size, shape and intensity, fitted on 14 measurements of the 16 nm instance segmentation. BANC has 20 classes (4 enriched in DCV-poor neurons, 16 other classes) and FAFB 14 (3 enriched in DCV-poor neurons, 11 other classes). A class id is `cls` (`discovered_class` in the layout tables). Classes are fitted per connectome, so numbers do not correspond between connectomes. A placement class is a measure of appearance and is not the NP-DCV call. |
| NP-DCV | NP means neuropeptidergic. An NP-DCV is a DCV that the triage network, a classifier trained on DCVs of cell types of known status, calls neuropeptidergic. For the whole-cell analyses of Figure 3 and its supplements, the network called every whole-cell DCV, and those analyses use the DCVs it calls NP (`is_np` in `*_cell_dcv_triage_call.parquet`). For the soma measure it scored a sample of each neuron's DCVs; `soma_np_share` in Tables S1 and S2 is the share of the sampled DCVs it called NP, taken over the soma DCVs where 10 or more were sampled (`soma_np_share_source`). Soma NP-DCV density is soma DCV density x `soma_np_share` (`soma_np_dcv_density`). |
| DCV-rich | A property of a cell type, not of a neuron: the median soma NP-DCV density of its neurons exceeds its connectome's NP-DCV cut, 0.007137 in BANC and 0.006439 in FAFB, which make 1,748 FAFB cell types DCV-rich (`dcv_detections/thresholds/`). BANC has 1,834 DCV-rich cell types: `dcv_rich` in Table S1, with connectivity subtypes pooled and afferent types called on their axons (below); placeholder names for the fragments of a cut nerve (`_cut`) are not cell types and have no call. Table S3 groups BANC neurons under a FAFB name where one exists and leaves out groups named only by BANC's provisional `auto:` FAFB guesses, so it has 1,814 BANC rows above the cut. Sensory types have no soma in the volume, so they use axonal detections per um3 of axon, cut at 29.1 in BANC and 19.5 in FAFB. The two detectors do not share a scale. Compare connectomes by rank or percentile. `fafb_rich` and `banc_rich` in Table S3 are soma calls, so a sensory type called only on the axonal cut reads FALSE there. `dcv_rich` in Tables S1 and S2 uses the axonal call for afferent neurons and the soma call for all others. In Table S1 each BANC neuron takes the call of its own BANC cell type, connectivity subtypes pooled, so it can differ from the Table S3 row of its FAFB name; a neuron with no cell type is empty. Axonal calls are in `sensory_types` of `dcv_detections/thresholds/cell_dcv_threshold.rds` and `cell_dcv_threshold_banc.rds`. |
| DCV-poor | A cell type whose median soma DCV density is below the 5th percentile of cell-type medians, pooling connectivity types: below 0.0026 in BANC (543 of 10,861 types) and 0.0014 in FAFB (395 of 7,900). |

## File names

`_v2` and `_reannot_v2` name the detector behind a file: `_reannot_v2` is the FAFB detector, trained on re-annotated FAFB soma ground truth, and `_v2` is the BANC detector. `_v2_merged` and `_v6_merged` mark soma assignments merged across processing blocks. These suffixes are part of a name. Each table here has one version.

Inside the zips, file names keep their code prefixes. `data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv`, `supplemental_data_2_cluster_membership.csv` and `supplemental_data_3_peptide_receptor_pairs.csv` hold or feed Tables S3, S5 and S4.

## Names of the supplemental items

Each file of a supplemental item carries the paper's item name. Version 1.0 of this deposit held the same files under other names:

| Paper | File | Name in version 1.0 |
|---|---|---|
| Table S1 | `dcv_data/derived/supplemental_data/table_s1_banc_888_neuron_dcv.csv` | `supplemental_data_file_1.csv` |
| Table S2 | `dcv_data/derived/supplemental_data/table_s2_fafb_783_neuron_dcv.csv` | `supplemental_data_file_2.csv` |
| Table S3 | `dcv_data/derived/supplemental_data/table_s3_cell_type_census.csv` | `supplemental_data_file_3.csv` |
| Table S4 | `dcv_data/derived/supplemental_data/table_s4_neuropeptide_receptor_pairs.csv` | `supplemental_data_file_5.csv` |
| Table S5 | `dcv_data/derived/supplemental_data/table_s5_shared_connectivity_groups.csv` | `supplemental_data_file_4.csv` |
| Methods S1 | `dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf` | `supplemental_information_1.pdf` |
| Data S1 | `dcv_data/derived/supplemental_information/data_s1_dcv_rich_cell_type_gallery.pdf` | `supplemental_information_2.pdf` |

The file of Methods S1 holds the same bytes as in version 1.0; Table S5 has changed (`CHANGELOG.md`).

## Mitochondria

`dcv_data/derived/mitochondria/` holds the two mitochondrion tables the paper used. Noah Pettit (Harvard Medical School) created them and is listed as a contributor to this deposit. Please name him when you use them.

| File | Rows | Use |
|---|---|---|
| `banc_mito_hosts_v888.parquet` | 39,388,244 BANC mitochondria | Join to neurons on `host_root_id` (BANC v888 root). Keep `confidence == "high"` (host share 0.6 or more) where misassignment matters. Do not use the root under the mitochondrion (`own_root_id`, or the CAVE `mitochondria_v1` table): it names the right neuron for about 6% of mitochondria |
| `fafb_783_mito_table_all.parquet` | 23,829,515 FAFB mitochondria | Join to neurons on `root_id` (FlyWire v783 root). Centroids are in FlyWire space, in nm |

The two connectomes have different mitochondrion segmentations. The FAFB table has a Dice score of 0.80 (recall 0.71), and pale mitochondria are missed. Compare mitochondria within a connectome, not between connectomes.

## Skeletons

DCV positions within a neuron are measured on a skeleton whose nodes are labeled axon, dendrite, linker or primary neurite. For BANC, each neuron's mesh was skeletonized with skeletor and split by flow centrality; `dcv_data/derived/skeletons/banc_888_skeleton_source.csv.gz` says, for every BANC v888 neuron, whether it has such a skeleton, why not if it has none, and whether its measures were used. Skeletor radii are written at half their value, so double them before use. For FAFB, the public FlyWire skeletons were split in the same way. The skeletons are not in this deposit. `dcv_data/derived/compartments/primary_neurite_skeletons.zip` holds 148 re-rooted skeletons with an added primary neurite path. The per-detection compartment tables (`*_cell_dcv_compartments.parquet`) give each whole-cell DCV the label of its nearest skeleton node; in them `soma` means within 5 um of the skeleton root, which is not the cell body mask behind the cell body DCV densities.

## Identifiers

Ids are 64-bit integers. Read them as text, or as unsigned 64-bit integers, because a double loses digits and joins then fail without an error. A vesicle is the pair (neuron id, `group_id`).

| Column | Means | Files |
|---|---|---|
| `root_id` | The v888 root in BANC, the v783 root in FAFB | whole-cell detections, class and compartment tables, soma assignments, Tables S1 and S2, cluster tables, `banc_888_annotations_cache.feather` |
| `root_id` (live) | The root in the live BANC segmentation when the table was made. Do not join on it. | `banc_888_meta.feather` |
| `banc_888_id` | The v888 root, the same value as `root_id` above | BANC soma scores and soma detections, `banc_888_meta.feather`, `banc_888_metrics.feather` |
| `fafb_783_id` | The v783 root, the same value as `root_id` above | FAFB soma scores and soma detections, `fafb_783_meta.feather`, `fafb_783_verified_annotations.csv` |
| `root_783` | The v783 root | `fafb_783_meta_np.csv` |
| `id` | The neuron's root | `banc_888_axonal_dcv_density.csv`, `fafb_783_axonal_dcv_density.csv` |
| `nucleus_id` | The nucleus of a soma. One neuron can have more than one, and a soma table is keyed on this | soma tables, Tables S1 and S2 |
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

Cutout positions are in the tables of the ground-truth folder (`dcv_gt/`) of [github.com/htem/drosophila_dense_core_vesicles](https://github.com/htem/drosophila_dense_core_vesicles): `center` gives each FAFB cutout's center in FlyWire voxels (4 x 4 x 40 nm), and the webKnossos links give BANC positions.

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

# The NP-DCV call: one row per vesicle
calls = ds.dataset("dcv_detections/banc/banc_888_cell_dcv_triage_call.parquet").to_table(
    columns=["group_id", "call", "is_np"], filter=is_root).to_pandas().set_index("group_id")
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

For FAFB, read `dcv_detections/fafb/fafb_783_cell_dcv_reannot_v2_subpixel_part*.parquet` and `dcv_detections/fafb/fafb_783_cell_dcv_triage_call.parquet`, and a root such as `720575940647337524`. Use 40 nm in the volume, and read FlyWire's images at their 8 nm scale, which is `mip=1`.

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

# The NP-DCV call: one row per vesicle
calls <- open_dataset("dcv_detections/banc/banc_888_cell_dcv_triage_call.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(root_id == root) |>
  select(group_id, call, is_np) |>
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

Every page and panel is in `dcv_data/derived/figures/figures.zip`. This table says which deposited files the scripts behind each page name, beside the tables they read from `dcv_data/derived/figure_inputs/figure_inputs.zip` (counted in the last column). Every page also reads neuron identity and the DCV-rich calls through the loaders: the metadata in `dcv_data/connectome_snapshots/`, the annotations in `dcv_data/derived/annotations/` and the thresholds in `dcv_detections/thresholds/`. The large tables in `dcv_detections/` feed the figures through the per-neuron tables in the zip. For a panel made by a cluster script, which is not in the code release, the tables counted are those whose provenance row names that script, and files outside the zip are not traced.

<!-- figure_files: begin -->
| Page | Panels | Files outside the zip | Tables in `figure_inputs.zip` |
|---|---|---|---|
| Figure 1 | 13 | `fafb_783_synapses.parquet` | 44 |
| Figure 2 | 12 | `fafb_783_synapses.parquet` | 11 |
| Figure 3 | 12 | `fafb_783_meta.feather`, `fafb_783_synapses.parquet` | 95 |
| Figure 4 | 12 | none | 27 |
| Figure 5 | 8 | `banc_888_edgelist_simple_v3_dcv_paper.feather`, `fafb_783_simple_edgelist.feather` | 13 |
| Figure 6 | 6 | `banc_888_annotations_cache.feather`, `banc_influence_calculator.rds`, `efferent_subclass_backward_influence_silenced.parquet`, `sensory_modality_region_influence_all_targets_silenced.parquet` | 17 |
| Figure 7 | 5 | none | 25 |
| Figure S1 | 7 | `banc_888_annotations_cache.feather` | 12 |
| Figure S2 | 8 | none | 32 |
| Figure S3 | 18 | `fafb_783_synapses.parquet` | 5 |
| Figure S4 | 2 | none | 4 |
| Figure S5 | 8 | `banc_888_edgelist_simple_v3_dcv_paper.feather`, `banc_888_metrics.feather` | 17 |
| Figure S6 | 10 | none | 22 |
| Figure S7 | 3 | none | 4 |
| Figure S8 | 1 | none | 3 |
| Figure S9 | 7 | none | 47 |
| Figure S10 | 13 | none | 83 |
| Figure S11 | 5 | none | 39 |
| Figure S12 | 4 | none | 18 |
| Figure S13 | 7 | `banc_888_annotations_cache.feather` | 9 |
| Figure S14 | 2 | none | 4 |
| Figure S15 | 4 | none | 1 |
| Figure S16 | 6 | `banc_888_edgelist_simple_v3_dcv_paper.feather` | 6 |
| Figure S17 | 8 | `banc_888_edgelist_simple_v3_dcv_paper.feather`, `fafb_783_simple_edgelist.feather` | 8 |
| Figure S18 | 8 | none | 9 |
| Figure S19 | 7 | none | 25 |
| Figure S20 | 12 | none | 25 |
<!-- figure_files: end -->

## Trained networks
`dcv_detections/models/` holds the weights of every network the paper uses, each with a model card. Each network is for its own connectome: the staining of BANC and FAFB differs, and no network is validated on other EM.

| File | Network | Used for |
|---|---|---|
| `dcv_unet_checkpoints.zip` | DCV detector: one 2.5D U-Net per connectome | Every detection |
| `dcv_triage_checkpoints.zip` | Triage network: three ResNet-18 per connectome (seeds 42, 1, 2), probabilities averaged, on a 256 nm crop of one DCV | The NP-DCV call (`*_cell_dcv_triage_call.parquet`) |
| `dcv_appearance_network_checkpoints.zip` | Contrastive network trained without labels (three seeds) and supervised neuropeptide network (3 x 6 fold models), per connectome | Figure 7 and Figure S20 |

The detector and the triage network run on new EM with the Python package `dcvdetect` (`dcvdetect detect`, then `dcvdetect triage`). The NP-DCV call is enriched for neuropeptide DCVs and is not a pure set: neurons with known neuropeptides hold mostly, but not only, neuropeptide DCVs. The appearance networks are not part of `dcvdetect`; their model definitions are in the code repository.

## Producers named in the documentation

Each file's documentation names the script that made it. A path such as `R/process/build_supplemental_data.R` is a file of the analysis code (`dcv_analysis`). A producer written as "O2 cluster script <path>" ran on the computing cluster where the per-detection tables live; those cluster scripts are not part of the code release, and the path only identifies the script to the authors. What such a script computed is described in the file's documentation and in the Methods.

## Other resources
| Resource | Where |
|---|---|
| BANC connectome | Harvard Dataverse, [doi:10.7910/DVN/7WTH1N](https://doi.org/10.7910/DVN/7WTH1N); [Codex](https://codex.flywire.ai/banc) |
| FAFB connectome | [FlyWire Codex](https://codex.flywire.ai) |
| The DCV detector as a Python package, `dcvdetect`: runs the trained detectors on new EM, fine-tunes them, and runs the triage network on the detected DCVs | [GitHub](https://github.com/htem/dcvdetect); Zenodo [doi:10.5281/zenodo.24693670](https://doi.org/10.5281/zenodo.24693670) (all versions) |
| Literature annotation of neuropeptide expression, `drosophila_neuropeptides` | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818143](https://doi.org/10.5281/zenodo.20818143) (all versions). The paper read v1.2.1, [doi:10.5281/zenodo.25422080](https://doi.org/10.5281/zenodo.25422080) |
| Single-cell atlases | Not deposited here. GEO and Zenodo accessions are in the code repository's `data/sources/single_cell_sources.csv`, and `python/fetch/fetch_single_cell_atlases.py` downloads them. A few authors' files are not public; the code names them and says to contact those authors |
| BANC split skeletons | Not deposited here: they are BANC data (see "Skeletons") |

**Which BANC edgelist.** The paper's BANC connection and influence analyses read `dcv_data/connectome_snapshots/banc/banc_888_edgelist_simple_v3_dcv_paper.feather` (13,507,098 connections), and the influence calculator and influence tables in `dcv_data/derived/influence/` were computed on it. The analysis code reads this file under the name `banc_888_edgelist_simple_v3.feather`. The file of that name in the BANC deposit is a different file: it has 114,197 further connections (0.85%) on 6,884 further nodes, 6,072 of them glia. Connections present in both files have the same synapse counts.

## Folders
| Folder | Holds |
|---|---|
| `dcv_detections/banc/`, `dcv_detections/fafb/` | Every detection: soma per-vesicle tables, whole-cell detections (sub-pixel measurements, in parts), soma assignments, block-boundary merges, the NP-DCV call and the compartment of each whole-cell DCV, per-neuron NP-DCV counts, per-soma scores and axonal density per neuron |
| `dcv_detections/<dataset>/volumes/` | Probability and instance volumes (zarr, zipped in parts) |
| `dcv_detections/thresholds/` | DCV-rich cuts |
| `dcv_detections/models/` | Weights of the trained networks: the detector, the triage network and the appearance networks of Figure 7 |
| `dcv_data/ground_truth/` | Annotated EM cutouts (zarr, zipped) |
| `dcv_data/derived/` | Tables S1 to S5, Methods S1 and Data S1, clusters, neuropeptide ground truth as applied, figure inputs, figures, `numbers.csv` (every statistic the paper quotes), and inputs that are slow to recompute |
| `dcv_data/derived/compartments/`, `dcv_data/derived/cytoneme_census/`, `dcv_data/derived/skeletons/` | Per-neuron NP-DCVs and cable by compartment, the cytoneme census and its rule, and the source of each BANC skeleton |
| `dcv_data/derived/mitochondria/` | Mitochondrion to neuron tables for BANC and FAFB, created by Noah Pettit |
| `dcv_data/derived/dcv_appearance/` | Placement class layouts and per-neuron class counts, and the DCVs behind the contrastive network |
| `dcv_data/connectome_snapshots/` | Connectome tables as the paper read them |
| `drosophila_neuropeptides/` | flyconnectome/drosophila_neuropeptides at the commit used, and its `gt_np_data.csv` |
| `documentation/` | One description per file |

**Files in parts.** Files over the 46.6 GB per-file limit are split. A parquet split into `_part01`, `_part02`, ... keeps the original row order and row groups: read all parts as one table (`pyarrow.dataset.dataset(sorted(parts))`, or `arrow::open_dataset(parts)` in R). A zarr store split into `.part01.zip`, `.part02.zip`, ... rebuilds when every part is unzipped into the same folder.

## Citing
Cite the paper and this deposit, and the EM and connectome sources: BANC, Bates et al. (2026), [doi:10.1038/s41586-026-10735-w](https://doi.org/10.1038/s41586-026-10735-w); FlyWire, Dorkenwald et al. (2024), [doi:10.1038/s41586-024-07558-y](https://doi.org/10.1038/s41586-024-07558-y), and Schlegel et al. (2024), [doi:10.1038/s41586-024-07686-5](https://doi.org/10.1038/s41586-024-07686-5); FAFB, Zheng et al. (2018), [doi:10.1016/j.cell.2018.06.019](https://doi.org/10.1016/j.cell.2018.06.019). Please cite `drosophila_neuropeptides` if you use the neuropeptide annotations.

Suggested citation for this deposit: Azatian, Y., Delgado, K.M., et al. (2026). Data for: Dense core vesicles map neuropeptide signaling across the fly brain-and-cord. Harvard Dataverse. [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ).
