# Data manifest for a future Harvard Dataverse deposit

## 0. Layout (ASB 2026-11-24)

Top-level folders mirror the code repo (htem/drosophila_dense_core_vesicles) plus three data folders:
`dcv_analysis/`, `dcv_gt/`, `dcv_segmentation/` (one code snapshot zip each, cut at the preprint release; the Zenodo DOI is the
citable code archive); `dcv_detections/` (FAFB and BANC detections, per-detection labels, per-neuron scores, thresholds, the v6
detector weights, and the voxel volumes: probability, instance and soma-mask zarrs); `dcv_data/` (the annotated ground-truth
cutouts, `derived/` paper tables and figure inputs, `connectome_snapshots/`); `drosophila_neuropeptides/` (the flyconnectome
repo at a pinned commit, plus `gt_np_data.csv`). Section 2-4 item locations below predate this layout; `manifest.csv`
`deposit_dir` is authoritative. Files over the 46.6 GB per-file limit (the sub-pixel whole-cell exports, any large zarr zip)
are split into parts.

## 1. Purpose and how to use this file

This file lists the data to deposit on Harvard Dataverse when the paper is released. The deposit
has two jobs: (1) to release our results as tables that other people can reuse, and (2) to let
other people re-run this repo, including the derived products that are expensive to compute.
**Drafted 2026-10-24; rows A10-A17, B14-B32 and C2-C15 re-measured 2026-11-04** (`stat` on O2 for each `o2`
row, `gcsfs` metadata for `gs://` objects, anonymous `curl -I` for public objects, `ls` for local files).
**Check every location and size again before you upload anything.** Files move, and exports have been
overwritten in place before. The manifest holds no bytes: nothing has been created on Dataverse.

How to use it, in order:
1. Pick a release commit and tag it, after the figure 2 and 3 cut-off. Deposit tracked tables as they
   are at the tag, not as they are on disk.
2. Archive the git repo at that tag (Zenodo, `wilson-lab-skills:zenodo-code-archiving`). The
   tracked figure inputs (Tier B, row B0) come with that archive, so the Dataverse deposit does
   not need to copy them again.
3. Upload Tier A and the Tier B rows marked **DEPOSIT**. Use `wilson-lab-skills:harvard-dataverse`
   and `wilson-lab-skills:data-deposit-docs`. The scripts beside this file do it:
   `manifest.csv` is the machine form of the tables below (keep the two in step), and
   `README.md` gives the stage, describe, validate and upload commands in order.
4. Tier C is cite-only. Put its DOIs and accessions in the deposit README and in the Methods.

Conventions used in the tables:
- **Status** is one of: `tracked` (in git), `gitignored local` (on ASB's laptop only),
  `GCS` (in a bucket), `O2` (on the HMS cluster only), or `UNKNOWN`.
- Local paths are relative to the repo root. `ASB-machine:` means a path that exists only on ASB's
  laptop.
- `$DCV_SSL_DATA1` = `/n/data1/hms/neurobio/wilson/dcv_ssl` on O2. The O2 checkout of this repo
  is `/home/ab714/dcv`.
- **Ids.** FAFB is v783 (`root_783` / `fafb_783_id`). BANC is v888 (`banc_888_id`, `nucleus_id`).
  BANC `root_id` in the banc_888 meta is the LIVE root, not the v888 id. **KMD's v2
  exports store ids as `uint64`, and the v1 exports used `int64`.** Store ids as TEXT in every CSV
  we release, and say so in the README. A join through float64 fans out or drops rows without
  any error.
- `>2 GB` marks a file that needs `stage.py --allow-large` and direct-to-S3 upload. The BANC deposit
  holds single files up to 45.5 GB, so splitting should not be needed. The quota for a new DOI still
  needs confirming with Harvard.

---

## 2. Tier A — data release for future users

These are the paper's results, as tables that a reader can reuse without our code.

| # | Item | What it is | Current location(s) | Size | Format | Producer / origin | Ids, vintage | Status |
|---|---|---|---|---|---|---|---|---|
| A1 | FAFB soma DCV, per neuron (v2) | Soma DCV count, voxels and density per soma (112,610 somata). This is the primary metric for FAFB. | `gs://brain-and-nerve-cord_exports/dcv/fafb_783_soma_dcv_density_scores_reannot_v2.parquet` (also cached at `data/fafb/` locally) | 10.9 MB | parquet | KMD, dcv-segmentation (github.com/htem/dcv-segmentation); read by `R/startup/fafb_load_meta.R` | `fafb_783_id`, `nucleus_id`; uint64; v783 | GCS + gitignored local |
| A2 | BANC soma DCV, per neuron (v2) | The same quantity for BANC (153,008 somata). | `gs://brain-and-nerve-cord_exports/dcv/banc_888_soma_dcv_density_scores_v2.parquet` (local copy `data/banc/`) | 14.3 MB | parquet | KMD; read by `R/startup/banc_load_meta.R` | `banc_888_id`, `nucleus_id`; uint64; v888 | GCS + gitignored local |
| A3 | FAFB whole-cell DCV, per neuron (v2) | Per root: detections, cored and core-darker counts, low-purity count, 16 nm voxels, area sum, soma percentile. | `data/fafb/fafb_783_cell_dcv_reannot_v2_per_neuron.csv.gz`; companion `data/fafb/fafb_783_cell_dcv_v2_agg.csv` | 5.2 MB + 5.6 MB | csv.gz, csv | `O2 cluster script cell_dcv_ingest.py` (O2 job 57139949); `python/process/build_fafb_cell_dcv_v2_agg.py` | root as text; v783 | tracked |
| A4 | BANC whole-cell DCV, per neuron (v2) | The same quantity for BANC (186,954 roots, afferents included). | `data/banc/banc_888_cell_dcv_per_neuron.csv.gz` | 7.5 MB | csv.gz | `O2 cluster script cell_dcv_ingest.py` (O2 job 57148865) | root as text (= v888 id); v888 | tracked |
| A5 | Axonal (compartment) DCV density, per neuron | DCV per um3 of axon and dendrite. These tables are the input to the sensory DCV-rich calls. The BANC table counts NP-kind detections only (ASB ruling, 2026-10-22). | `data/banc/banc_888_axonal_dcv_density.csv`; `data/fafb/fafb_783_axonal_dcv_density.csv` | 43.9 MB; 3.8 MB | csv | BANC: `O2 cluster script banc_cell_compartments.py --merge --np-flags` (SLURM 57367568). FAFB: `R/process/cell_dcv_threshold.R` | v888; v783 | tracked |
| A6 | DCV-rich thresholds | The soma DCV-rich cut per dataset, with its Youden derivation. Also the axonal cuts for sensory types (FAFB, BANC) and the mean vesicle diameter. **The whole paper is calibrated on these files.** | `data/thresholds/peptidergic_threshold.rds` + `data/thresholds/peptidergic_threshold.json`; `data/thresholds/cell_dcv_threshold.rds`; `data/thresholds/cell_dcv_threshold_banc.rds`; `data/thresholds/dcv_vesicle_size.rds` | 834 KB + 1.0 KB; 98 KB; 170 KB; 0.1 KB | rds (R-only), json | `R/process/compute_threshold.R`; `R/process/cell_dcv_threshold.R`; `R/text/numbers.R` | per dataset | tracked (exact-path exceptions in `.gitignore`) |
| A7 | Supplemental Data 1: DCV-rich census per cell type | The per-cell-type DCV-rich call: n, median, percentile and call for FAFB and BANC, with known peptides and citations. | `data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv` | 312 KB (2,176 types) | csv | `R/process/discovery_table.R` | `cell_type` | tracked |
| A8 | Supplemental Data 2 and 3 | SD2: membership of the DCV-rich connectivity clusters, per cell type. SD3: the neuropeptide-to-receptor pairs, with PMIDs and DOIs. | `data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv`; `data/derived/supplemental_data/supplemental_data_3_peptide_receptor_pairs.csv` | 345 KB; 29 KB | csv | `R/process/cluster_membership_table.R`; `R/process/peptide_receptor_table.R` (source `data/reference/peptide_receptor_pairs.csv`) | `cell_type` | tracked (**SD2 has uncommitted edits, 2026-10-24**) |
| A9 | Cluster membership and names | Neuron-to-cluster maps for BANC and FAFB, the approved cluster names, and a summary table. | `data/derived/clusters/{banc_neuron_clusters,fafb_neuron_clusters,cluster_names,cluster_membership_summary}.csv` | 1.6 MB, 5 files | csv | `R/process/cluster_names.R`; names hand-authored in `manuscript/cluster_names_proposal.md` | BANC `root_id` + `nucleus_id`; FAFB `root_783` | tracked (**uncommitted edits, 2026-10-24**) |
| A10 | Vesicle kind assignments, per neuron | NP-kind-filtered density and kind shares per neuron. Listed: `fafbsomav2`, `fafbcellv2`, `bancsomaruled`, `banccelldark3`. **Re-decide the list after the figure 2 cut-off:** no `kind_filtered_density_banccellcore3` exists (`ls`, 2026-11-04), and `bancsomaruled` is reached only through the constructed name in `kind_filtered_density.py`. The other 8 files in the directory are alternative recipes. | `data/derived/dcv_appearance/kind_filtered_density_<family>.csv.gz` | ~47 MB for the four | csv.gz | `O2 cluster script kind_filtered_density.py` via `O2 cluster script oneshots/v2_kinds_chain.sh` | per neuron | tracked |
| A11 | NP flag, per detection | One row per detection with its class and NP call. **Current for whole cell:** `fig2_step1/flags/detection_np_flag_fig3final_{banccellcore3,fafbcellv2}.parquet` (O2, 2026-11-04; `is_np`, `is_np_strict`, `cls`, `call_final`), keyed on the 10-27 `group_id`; the JSON summaries are tracked in `data/derived/dcv_appearance/`. Soma flags `_fafbsomav2`, `_bancsomaruled` stay aligned, because soma detection counts did not change between the 10-21 and 10-27 exports. **HOLD:** `_fafbcellv2_current` and `_banccelldark3_current` are on the 10-21 keys and are not row-aligned with the 10-27 exports, yet `panels_lmem_galleries.R`, `panels_chosen_cell_types.R` and `panels_example_neuron_mesh.R` still read the FAFB one, and the O2 cluster `fig2_step1` chain reads both as its starting classes. | O2 `$DCV_SSL_DATA1/fig2_step1/flags/`; `gs://brain-and-nerve-cord_exports/dcv/kinds_v2/` | fig3final 930 MB, 887 MB; soma 429 MB, 705 MB; 10-21 cell 2.18 GB, 2.37 GB | parquet | `O2 cluster script fig3_write_flags.py`; `O2 cluster script detection_np_flag.py` | `group_id`, `root_id`; uint64 | O2 + GCS. **Freeze only after the figure 2 and 3 cut-off** |
| A12 | Learned-encoder vesicle classes and families | **SKIP.** `data/vesicle_classes/` is gone: its last 3 files had no reader. `v3_ct_*` is reached only by `dcv_appearance_space.py --stratify type`, which no page uses. | `data/vesicle_classes/`; `data/derived/dcv_appearance/v3_ct_*` | small | csv | see PROVENANCE | v1 detections | tracked |
| A13 | Neuropeptide ground-truth snapshot | The literature truth that every "known peptidergic" call uses, as it was deployed into this repo, and the known-negative types. | Upstream: `gt_np_data.csv` in github.com/flyconnectome/drosophila_neuropeptides (HEAD `c7043e8`, 2026-10-24) and `inst/extdata/cell_type_cross_matching.csv`. Deployed: `data/{fafb/fafb_783,banc/banc_888}_peptide_map.csv`, `data/reference/np_negative_types.csv` | 44 KB + 562 KB; 16 KB x2, 0.4 KB | csv | upstream `R/organise_np_data.R`; here `R/process/build_np_labels.R` | `cell_type` (FAFB nomenclature) | tracked (here); upstream repo is public |
| A14 | Manuscript numbers | Every statistic that the text quotes, with a description of each (1,444 rows on 2026-11-04). Regenerate on O2 at the tag. | `manuscript/preprint/numbers.csv` | 370 KB | csv | `R/text/numbers.R` | variable name | tracked |
| A15 | FlyWire Codex somatic DCV exports | **SKIP.** Source and producer are absent at the tip (`data/codex/` pruned; `export_codex_somatic_dcv.R` only in `a710af922`), and the bucket copies are dated 2026-08-31, before the current exports. Rebuild only if Codex wants them. | `gs://brain-and-nerve-cord_exports/dcv/codex_*.csv` | 7.9 MB + 7.6 MB | csv | see left | `root_783`; BANC ids | GCS |
| A16 | Per-detection DCV exports, KMD (2026-10-27 vintage) | Every detection with coordinates and about 70 morphology and intensity metrics, soma and whole cell, in both connectomes. **Whole-cell files are ONE ROW PER 2D SECTION** with a boolean `is_rep` (one representative row per detection), read with the boundary merge (`from_group_id` -> `to_group_id`); `(root_id, group_id)` repeats across a detection's sections. Row counts: FAFB cell 260,848,787, BANC cell 253,749,465, FAFB soma 64,029,432, BANC soma 86,763,850. Nothing derived from the 10-21 files is row-aligned with them. | `gs://brain-and-nerve-cord_exports/dcv/{fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2,fafb_783_cell_dcv_reannot_v2,banc_888_soma_dcv_coordinates_enriched_metrics_v2,banc_888_cell_dcv_v2}.parquet`, md5s equal to the O2 pin `$DCV_SSL_DATA1/pinned_exports_v2_20261027/` (`MD5SUMS`). **On the pin only:** `banc_888_soma_dcv_assignments_v2_merged` (the bucket's `_assignments_v2` is the older 10-21 file, md5 `36c7d4ec` vs `e5bb8f7b`), `fafb_783_soma_dcv_assignments_v6_merged`, `cell_dcv_boundary_merge_{banc,fafb}` | 6.44; 23.35; 9.38; 23.64 GB; 1.36 GB; 875 MB; 7.0 + 7.6 MB (64 GB in total) | parquet | KMD, dcv-segmentation `inference/pipeline/` | uint64 ids; FlyWire (FAFB14.1) and BANC nm space | GCS + O2 |
| A17 | DCV ground-truth annotation cutouts | Hand-annotated EM cutouts used to train and test the detector. State which set trained which model: the `fafb/soma` prefix has 420 entries, and `fafb/soma_relabeled` and `banc/cell` also exist. | `gs://brain-and-nerve-cord_exports/dcv/ground_truth/{fafb/soma,fafb/soma_relabeled,fafb/cell,banc/soma,banc/cell}/*.zarr`; O2 synapse GT `/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv/groundtruth/fafb/syn_gt_zarr/` | 3.1 GB for the three first measured, **188k zarr chunk objects**; the rest not measured | zarr | KMD / annotators | cutout ids | GCS + O2. **Zip each set before upload** |

**Decision needed on A16 and A17 (KMD's products).** These are the detector's output and its
training data. They need a permanent home, because per-detection work cannot be re-run without
them. Either this deposit (about 64 GB) or a deposit KMD owns, cited from ours and published the
same day. Harvard takes files this large: the BANC deposit holds single files of 45.5 and 19.7 GB
(live listing, 2026-11-04). **Do NOT deposit the v1 files** still on GCS
(`fafb_783_cell_dcv_thr0.5_all.parquet`, `banc_888_soma_dcv_coordinates_enriched_metrics.parquet`,
`fafb_783_soma_dcv_coordinates_enriched_metrics.parquet`, `fafb_soma_dcv_all_coordinates_10_27_24.csv`,
`banc_626cg/*`). The detector checkpoints are row B14.

**Gap to close before release.** No single table holds everything per neuron: soma density, whole-cell
density, axonal density, percentile, the cell type's DCV-rich call and the cluster. A user has to join
A1-A5, A7 and A9 on ids that are stored in three different types. A release table per dataset
(`fafb_783_dcv_per_neuron_release.csv`, `banc_888_dcv_per_neuron_release.csv`, ids as text) would
be the most useful single file in the deposit. **NOT BUILT YET. It needs a producer script and a
PROVENANCE row.**

---

## 3. Tier B — reproducibility: inputs and hard-to-compute derived products

These are the files that a person needs to re-run the repo, plus products that take hours or
O2 resources to compute. **DEPOSIT** means put it in the Dataverse dataset. **REPO** means it
comes with the code archive. **REGEN** means leave it out and document the recipe.

| # | Item | What it is | Current location(s) | Size | Format | Producer / origin; compute cost | Ids, vintage | Status / action |
|---|---|---|---|---|---|---|---|---|
| B0 | Tracked figure inputs (bundle) | All small derived tables that figures and `numbers.R` read. Each one has a row in `data/PROVENANCE.tsv`. | `data/` and `data/derived/`, tracked | tracked tree 1.38 GB on 2026-11-04, before removal | csv, parquet, json, npz | see PROVENANCE.tsv; `python3 python/checks/check_provenance.py` checks the set | mixed | tracked → **REPO**. Declare the UNKNOWN producers before release. |
| B1 | FAFB verified transmitter and peptide annotations | Literature curation with citations: 88,496 neurons with a verified transmitter, 7,849 with a verified neuropeptide. **NOT RE-FETCHABLE**: the columns were dropped from the published meta on 2026-08-21. | `data/fafb/fafb_783_verified_annotations.csv` | 7.1 MB | csv | extracted by `R/startup/fafb_load_meta.R`; no script re-creates it | `fafb_783_id`; v783 | tracked → **DEPOSIT as well** (it cannot be rebuilt) |
| B2 | FAFB supplement meta | Soma positions, morphology, synapse counts and NT predictions that the FAFB loader joins. The README says "No public download; ask ASB". | `data/fafb/fafb_783_meta_np.csv` | 217 MB | csv | UNKNOWN external pipeline (ASB) | `root_783`; v783 | gitignored local → **DEPOSIT** (or replace it with the public FAFB meta and record which columns are lost) |
| B3 | BANC annotation snapshot | Cached SeaTable annotation, including `fafb_alignment_cell_type`, which needs `BANCTABLE_TOKEN` and is refreshed upstream. Also the alignment table that is already tracked. | `data/banc/banc_888_annotations_cache.feather`; `data/banc/banc_seatable_alignment.csv` | 30.5 MB; 4.5 MB | feather, csv | `R/startup/banc_load_meta.R` (SeaTable via `bancr`) | `banc_888_id`, live `root_id`; snapshot date = file mtime | gitignored local / tracked → **DEPOSIT** the feather, because SeaTable is credentialed and changes |
| B4 | BANC influence calculator (count_thresh = 5) | The `influencer::influence_calculator_r` object, with its eigendecomposition. Every influence table reads it. | `data/banc/banc_influence_calculator.rds` | 16.4 MB | rds | `R/process/build_influence_calculator.R 5` (**absent at the tip; restore from `a710af922`**); hours of eigendecomposition | v888 edgelist v3, 151,949 neurons | gitignored local → **DEPOSIT** |
| B5 | BANC influence calculator (count_thresh = 0) | **SKIP.** No reader at the tip (`git grep influence_calculator_t0` over R, python, o2: 0), and no recorded O2 path. | O2, path not recorded | - | rds | as B4, arg 0 | v888 | dropped |
| B6 | Silenced sensory influence solves | Sensory channel → efferent influence under the silencing rule (`_sil`, ROADMAP §615), at thresholds 5 and 0. Also the all-targets table. | `data/banc/sensory_function_influence_to_efferent{,_silenced,_silenced_t0}.parquet`; `data/banc/sensory_modality_influence_all_targets_silenced.parquet` | 3.8 MB x3; 47.1 MB | parquet | `R/process/sensory_function_influence.R` (~65 min); t0 solve ~8 h on O2; `R/process/sensory_modality_rank_influence.R` | v888 | 3 tracked; all-targets file gitignored local → **DEPOSIT** the all-targets file |
| B7 | BANC sensory to DCV influence | **SKIP.** No reader at the tip: its last reader, `sensory_cluster_matrix()` in `panels_sensory_cluster_influence.R` (a panel dropped from figure S18, ASB 2026-11-03), was removed 2026-11-19 (§768 item 6) and its `data/PROVENANCE.tsv` row is RETIRED. Unsilenced: never compare with `_sil` tables. | `figures/figure_3/links/banc_sensory_to_dcv_influence.rds` | 149 MB | rds | **LOST**: no producer | v888 | gitignored local → dropped (not deposited; the local file is left on disk) |
| B8 | Spectral connectivity embeddings | BANC, FAFB and combined spectral features behind the connectivity UMAPs. The UMAP CSVs are tracked. | `data/banc/banc_spectral_embedding{,_celltype}.rds`; `data/fafb/fafb_spectral_embedding{,_celltype}.rds`; `data/combined_spectral_features.rds` | 7.7 + 1.1; 4.4 + 0.9; 43 MB | rds | `R/figures/panels_spectral_umap_dcv.R` | v888 / v783 | gitignored local → **DEPOSIT** (57 MB; it fixes the layouts) |
| B9 | Other BANC influence and connectivity products | Endocrine sensory modality table, cluster/effector influence objects. `banc_cluster_to_cluster_influence.rds` is read only by its own stage 1d. `banc_dcvrich_to_all_influence.rds` is **SKIP**: no reader at the tip. | `data/banc/endocrine_sensory_modality.feather` (57 MB), `banc_cluster_to_effector_influence.rds`, `banc_cluster_to_cluster_influence.rds`, `banc_dcv_connectivity_umap{,_joint}.rds` | ~58 MB | feather, rds | `python/influence/endocrine_sensory_modality.py`; `R/process/cluster_*_influence.R` | v888 | gitignored local → DEPOSIT |
| B10 | FAFB whole-cell detections, reshaped (v2) | The v2 cell export with one row per 3D detection (all, and NP kinds only), and per-detection neuropil assignment. | `data/fafb/fafb_783_cell_dcv_v2_detections_all.parquet`; `..._v2_detections.parquet`; `..._v2_neuropil.parquet` | **5.63 GB; 3.94 GB**; 989 MB | parquet | `python/process/build_fafb_cell_dcv_v2_detections.py`, `python/process/np_filter_detections.py`, `python/process/assign_cell_dcv_v2_neuropil.py` | v783; 211,624,826 rows (all) | gitignored local → **REGEN** from A16 + A11 (it is a reshape). Deposit the neuropil table if its run is long. Its cost is not recorded. |
| B11 | FAFB optic-lobe column assignment | **SKIP.** No reader at the tip (`git grep cell_dcv_column_assignment`: 0). Public on lee-lab if anyone wants it. | `compiled_data/fafb_783/fafb_783_cell_dcv_column_assignment.parquet` | 622 MB | parquet | `assign_dcv_columns.R`, only in `a710af922` | v783, v1 export | public |
| B12 | FAFB presynapse DCV load, per synapse | Per-synapse DCV-load geometry. The by-connection aggregate is tracked. | `data/fafb/fafb_783_presyn_dcv_load.parquet`; population tables `data/fafb/fafb_783_{presyn_load_by_compartment,presyn_load_by_neuropil}_all.csv` | 105 MB; 14.6 + 9.8 + 13.6 MB | parquet, csv | `python/presynapse/compute_presynapse_dcv_load.py --population` (~8 min) | v783 | gitignored local → **REGEN** |
| B13 | v1 per-vesicle feature tables | Distilled per-vesicle features from the v1 exports. **Still read by name** by `panels_chosen_cell_types.R`, `panels_dcv_spatial_density.R`, `numbers.R`, `np_filter_detections.py`, `export_chip_gallery_coords.R` and `O2 cluster script extract_crops.py`. | `data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet`, `banc_dcv_vesicle_features_all.parquet`, `fafb_dcv_vesicle_features.parquet` | 1.11 GB; 1.29 GB; 586 MB | parquet | see PROVENANCE | **v1**; nucleus_id | gitignored local → **HOLD**: migrate the readers to v2 or deposit; a SKIP would strand them |
| B14 | DCV detector (U-Net) checkpoints | The weights behind the current exports. `eval/scripts/run_final_eval.sh` names `train/checkpoints/bancsyn/unet_20261019_0908_...banc.../best_model.pt` and `..._0801_...fafbsoma.../best_model.pt`; `banc_cns_v6.yaml` and `fafb_cell_783_v6.yaml` agree. O2 also has `checkpoints/joint/` (23.4 MB each). | O2 `/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv/train/checkpoints/` | tens of MB | pt | KMD | — | O2 → HOLD: ask KMD which pair, deposit those two |
| B15 | Self-supervised vesicle encoder `ssl_segx1` | The learned encoder: 4.0 nm/px, 64 px crop, single plane, `--gate-interior seg_exact`. Only reader left is `O2 cluster script census_stream.py`. | O2: `$DCV_SSL_DATA1/merged700vv/ssl_segx1_encoder.pt` | 13,578,017 bytes | pt | `O2 cluster script ssl_train_eval.py --gate-interior seg_exact --single-plane --mask-mode subject --crop-px 64 --steps 4000 --seed 42` | crops keyed on nucleus_id + xyz | O2 → HOLD: deposit only if a page still uses it |
| B16 | Corpus two-tower encoder | The TIGHT tower of the corpus model. | O2: `$DCV_SSL_DATA1/corpus_run_ctx/checkpoint.pt`; `corpus_embeddings/`; `appearance_full/` | checkpoint 6,873,954 bytes; others not measured | pt, npy, parquet | `pilot_train_twotower.py`, `stream_cut_embed.py`, `collapse_encoder_embeddings.py --block tight`, `encoder_fused_space.py` | detection keys | O2 → HOLD |
| B17 | Encoder v2 | The v2 encoder run and its embeddings. | O2: `$DCV_SSL_DATA1/encoder_v2_run1/checkpoint.pt`; `encoder_v2_embeddings/` | checkpoint 6,544,776 bytes | pt, npy | O2 cluster encoder_v2 scripts | — | O2 → HOLD: deposit only if a figure uses it |
| B18 | EM crop stores | Crops of real EM around each detection. `merged700vv` is the encoder's training store (120,958 crops). The corpus store has 19.6M crops. | O2: `$DCV_SSL_DATA1/merged700vv/`; `$DCV_SSL_DATA1/corpus_store/merged/{tight,ctx,mask}.npy`; scratch `/n/scratch/users/a/ab714/dcv_ssl/crops/<dataset>/` (30-day purge) | merged700vv ~14 GB (ROADMAP §47); corpus store **~405 GB** (180 + 180 + 45); scratch ~112 GB | npy, parquet | `O2 cluster script extract_crops.py` and corpus scripts | nucleus_id, nm xyz | O2 → **do NOT deposit the corpus store**: it is re-cut from public EM. Consider merged700vv (14 GB) and the per-detection dense-core table (tracked, `data/derived/dcv_appearance/dense_core_check_banc_merged700vv.parquet`, 11.9 MB). |
| B19 | Census shards behind `v3_ct` families | **SKIP**, with A12. | O2 | - | parquet | O2 census run | per neuron | dropped |
| B20 | Per-detection BANC whole-cell compartments | The axon or dendrite label for each BANC cell detection, from the v888 split SWCs, on the 10-27 export. FAFB twin is B28t. | O2: `$DCV_SSL_DATA1/cell_dcv/banccell_compartments_20261027/banc_cell_dcv_compartments.parquet` | 2.13 GB | parquet | `O2 cluster script banc_cell_compartments.py` | v888, `group_id` | O2 → DEPOSIT: it needs 118 GiB of SWCs to rebuild |
| B21 | Kind fits | The fitted vocabulary per family. `data/derived/dcv_appearance/kind_vocab/` is now 4 tracked files, which travel with the code. | O2: `$DCV_SSL_DATA1/kinds_v2/<family>/` | not measured | parquet, json, csv | `O2 cluster script oneshots/v2_kinds_chain.sh`; `O2 cluster script kind_vocab_fit.py` is **absent at the tip** | v2 | O2 → HOLD |
| B22 | Figure-7 non-linear readout tables | Per-item column-dominance tables, one per model (LIF, traversal, linear, linear_w50). | O2: `$FIG7NL/readout_tables/` | 105-112 MB each | csv | `O2 cluster script fig7_nonlinear/readout.sbatch`, **absent at the tip**; restore it or name its replacement | v783 | O2 → HOLD |
| B23 | Derived single-cell per-cell tables | Per-cell gene panels distilled from atlases that are tens of GB. | `ASB-machine:<allen_root>/allen_percell_expr_brain.csv.gz` (36.5 MB) and `allen_percell_brain.csv.gz` (21.6 MB); `data/private/kurmangaliyev_sifar_percell.csv` | 58 MB; ~6 MB | csv.gz | `R/analysis/allen_brain_peptides.R` (reads the 51.8 GB Allen atlas) | cell barcodes | gitignored local → **DEPOSIT** the Allen extract: it saves a user from downloading 52 GB |
| B24 | Local caches (REGEN, do not deposit) | Mesh and skeleton caches and transit arrays. | `data/fafb/cluster_meshes/` 14 GB; `data/banc/cluster_meshes/` 8.5 GB; `data/fafb/swc_cache/` 2.5 GB; `data/cache/` 714 MB; `data/fafb/*.feather`, `data/banc/*.feather` GCS mirrors; `handoff/` | ~26 GB | rds, npy, feather | rebuilt by their loaders with `file.exists()` skips | — | gitignored local → **REGEN** |
| B25 | Connectome files as this paper read them, BANC | The merged meta (Dataverse base plus 18 spiracle labels), `metrics` and `edgelist_split_v3`: the Dataverse copies differ in bytes, and the BANC deposit is frozen. | `data/banc/banc_888_meta.feather`; exports bucket; public lee-lab with **equal md5** for metrics and split v3 | 57.6 MB; 12.3 MB; 941 MB | feather | `python/process/merge_banc_meta.py`; bancpipeline | v888 | **DEPOSIT**. `banc_888_synapses_v2_enriched.parquet` (10.32 GB, md5 `c25d7b56`) is on the exports bucket only, while lee-lab and Dataverse hold a different 17.15 GB file: HOLD, ASB to decide between moving `dcv_percentile_connectivity.py` to the public copy and depositing it |
| B26 | FAFB connectome files as this paper read them | Meta, simple edgelist, synapses. Public on lee-lab with **equal md5** (2026-11-04). No FAFB Dataverse deposit found. | exports bucket; `compiled_data/fafb_783/` on lee-lab | 13.5 MB; 303 MB; 2.04 GB | feather, parquet | fafbpipeline | v783 | HOLD: check FlyWire's licence, then deposit (about 2.4 GB), or cite lee-lab as mutable |
| B27 | Mitochondria, Noah Pettit (np123) | BANC mito to host neuron (39,388,244; **use `host_root_id`, never the CAVE root**), per-neuron BANC summary, FAFB mito table (23.8M; Dice 0.80, compare within FAFB only). The BANC deposit's CAVE mito CSV names the right neuron for only about 2-6%. | O2: `/n/groups/wilson/npettit/mito_demix_archive/{banc_mito_hosts_v888/banc_mito_hosts_v888.parquet,banc_mito_hosts_v888/banc_neuron_mitos_v888.parquet,fafb_mito_v783/mito_table_all.parquet}` | 2.05 GB; 43 MB; 858 MB | parquet | Noah Pettit; `provenance.json` beside it | v888; v783 | O2 → HOLD: Noah's deposit or ours, with his consent |
| B28 | Figure 2 chain outputs | What the O2-built pages (figure 2, S8-S10) redraw from: per-neuron class and proximity tables, UMAP samples and layouts, continuous axes and rows, gallery picks, CCV histograms, item-b layouts, FAFB compartments. **HOLD, needed only to refit:** `kinds_v2` appearance features and spaces, and the 10-21 to 10-27 keymaps. | O2: `$DCV_SSL_DATA1/{fig2_step1,fig2_step3/continuous/<ds>,fig2_step2b/ccv,fig2_build/item_b,kinds_v2/banccellcore3,kinds_v2/fafbcellv2,vision_supcon/v1027,cell_dcv/fafbcell_compartments}` | DEPOSIT rows about 3.4 GB incl. the 2.00 GB FAFB compartments; HOLD rows 9.76 + 11.28 + 5.63 + 9.39 + 7.97 + 7.16 GB | parquet, json | `O2 cluster script fig2_step1/{proximity,inclusion}.py`, `O2 cluster script fig2_step3/axes.py`, `O2 cluster script fig2_step2b/ccv_distributions.py`, `O2 cluster script oneshots/v2_kinds_chain.sh`, `O2 cluster script vision_arm/supcon/vintage_1027.py` | detection keys, 10-27 export | O2. **Freeze after the cut-off:** `fig2_step1/banccellcore3/` was rewritten on 2026-11-04 and another session holds figure 2 |
| B29 | Mask EM | 4 nm crops of DCVs in the primary neurite and linker, with masks, behind the vision arm; KMD's instance segmentations they were cut with; gated crops behind the supervised panels. | O2: `$DCV_SSL_DATA1/fig2_step2b/banc/store/`; `fig2_step2/fafb/store/` (symlinked from `fig2_step2b/fafb/store`); `.../kd193/banc_dcv/outputs/bancdcvvol/{banc,fafb}_cell_dcv_instance_16nm_v6_thr0.8.zarr`; `fig2_step2l/banc_gated.npy` | crops.u8 36.08 GB + manifest 286 MB; 67.33 GB + 510 MB; zarrs not measured (`du` timed out at 60 s); 3.50 GB | u8 memmap, parquet, zarr, npy | `O2 cluster script vision_arm/supcon/extract_pn_crops.py`, then `O2 cluster script fig2_step2b/combine_store.py` or `O2 cluster script fig2_step2/make_train_store.py` | 10-27 group_id | O2 → HOLD. ASB to choose: deposit stores, or zarrs (crops re-cut from public EM), or say plainly that the vision model is not re-runnable |
| B30 | Silenced influence tables | Efferent subclass backward influence, and sensory modality by region to all targets. | `data/banc/efferent_subclass_backward_influence_silenced.parquet`; `sensory_modality_region_influence_all_targets_silenced.parquet` | 202 MB; 146 MB | parquet | `R/process/efferent_class_backward_influence.R`; `R/process/sensory_modality_rank_influence.R` | v888 | gitignored local → **DEPOSIT** |
| B31 | Figure 7 solves | Solve inputs and outputs that `python/fig7_*.py` read as `handoff/f6_*.npz`. | `handoff/` | 2.5 GB, about 1,025 files | npz, csv | `R/figures/NEUROMODULATION_PRODUCERS.md` | v783 | gitignored local → HOLD until the solve order has been re-run; some named files are absent on disk |
| B32 | SI gallery extracts | Per-neuron DCV extracts behind the galleries. | `data/si_gallery/` | 289 MB | parquet | `python/si_gallery_extract_cell_dcv.py` | v783 | gitignored local → HOLD; regenerable from A16 |

Out of scope for this deposit: `data/image_data/` (6.5 GB of CZI/NRRD light microscopy; IHC belongs
to other authors), `data/gt_detected_vesicle_metrics.csv` (305 MB, gitignored; A16 holds the detections).

---

## 4. Tier C — cite, do not re-host

| # | Item | What it is | Where to fetch it | Size | Ids / vintage | How the code reaches it |
|---|---|---|---|---|---|---|
| C1 | BANC connectome v888 (frozen) | Meta, simple and split edgelists, enriched synapses, metrics: ~379 files, the same names and schemas as the bucket. | Harvard Dataverse **doi:10.7910/DVN/7WTH1N** (CC BY 4.0). Live mirrors: `gs://brain-and-nerve-cord_exports/processed_data/banc/banc_888/`, `gs://lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/banc_888/` | e.g. `banc_888_synapses_v2_enriched.parquet` 10.3 GB, `edgelist_simple_v3.feather` 359 MB, `edgelist_split_v3.feather` 941 MB, `meta.feather` 57.5 MB, `metrics.feather` 12.3 MB | v888 | `R/startup/banc_load_meta.R`, `python/common/dataverse_rangefile.py`; skill `connectome-agents:dataverse-access` |
| C2 | BANC compartment-split skeletons | One `<banc_888_id>_split.swc` per neuron (158,123 objects). **Not on Dataverse:** the BANC deposit has unsplit `banc_swc_skeletons.zip` only. | Public: `https://storage.googleapis.com/lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/banc_888/banc_banc_space_split_swc/`; O2 copy `connectomes/banc/banc_888/banc_banc_space_split_swc` | 118.4 GiB | v888 | `peptide_receptor_reach_connectome.R`, `sifa_axon_proximity_vnc.R`, `O2 cluster script banc_cell_compartments.py`. Ask bancpipeline for a zip, or cite as mutable |
| C3 | FAFB / FlyWire connectome v783 | Meta, simple and split edgelists, synapses. | Public: `https://storage.googleapis.com/lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/fafb_783/`, **md5s equal to the exports bucket** on 2026-11-04. Origin: FlyWire Codex v783. The DOI to cite is UNKNOWN: confirm it from the FlyWire papers. | meta 13.5 MB, simple edgelist 303 MB, split edgelist 532 MB, synapses 2.04 GB parquet / 4.61 GB feather | v783 | `data/sources/data_sources.csv` through `R/startup/fafb_load_meta.R` |
| C4 | BANC SeaTable annotation | Live cell typing, including `fafb_alignment_cell_type`. | `bancr::banc_meta()` (needs `BANCTABLE_TOKEN`) | — | live | `banc_load_meta.R`; snapshot = B3 |
| C5 | Neuropeptide ground truth | The upstream repo for A13. | github.com/flyconnectome/drosophila_neuropeptides (cite the commit, `c7043e8` on 2026-10-24) | <1 MB | `cell_type` | `dcv_path("np_ground_truth")` |
| C6 | KMD's DCV pipeline | Code for detection, segmentation and metrics. | github.com/htem/dcv-segmentation | — | — | `dcv_path("dcv_segmentation")` |
| C7 | Single-cell atlases that the code reads | Each atlas is in one folder under `singlecell_root`. Catalogue: `data/DATASET_CATALOG.md`. | GEO: **GSE296540** Allen 2026 (51.8 GB); **GSE218661** Lu 2023 Aging FCA (2.55 GB); **GSE156455** Kurmangaliyev 2020 (1.07 GB, plus processed V1.1a release 0.36 GB); **GSE142787** Özel 2021 (0.15 GB per catalogue); **GSE161228** Xie 2021 (0.29 GB); **GSE162121** McLaughlin 2021 (0.29 GB); **GSE298900** Elkahlah 2026 (`GSE298900_Final_integrated.rds`, 865 MB); **GSE202987** Seroka 2022 (size UNKNOWN); **GSE135810** Cocanougher 2020 (size not measured); **GSE100058** Li 2017 (0.01 GB); **GSE134722** Brunet Avalos 2019 (size UNKNOWN). Not in GEO: Li 2022 Fly Cell Atlas (flycellatlas.org, 15.4 GB); Cachero 2026 VNC (Zenodo record 19051788, `VNC.neurons.loom`, ~2.9 GB) | ~76 GB | cell barcodes | `dcv_ext()`, `singlecell_root()`; keys in `settings/paths.example.csv` |
| C8 | Published supplementary tables | Shiu et al. 2025 (Nature) ESM table; Deng et al. 2019 colour-MIP lines; GO consortium files for the S3(e) test. | `data/shiu_et_al_2025/41586_2024_7763_MOESM2_ESM.xlsx` (tracked); `data/derived/vignettes/deng_colormip_master_augmented_celltypes.csv` (tracked, derived); `data/reference/go/{fb.gaf.gz,go-basic.obo}` (gitignored; recipe in `data/reference/go/README`) | 2.4 MB; small; 35 MB | — | — | direct reads |
| C9 | Brain templates and EM | JRC2018F and other templates (`nat.templatebrains`); FAFB14 and BANC EM through CloudVolume. Needed only to re-cut crops (B18) or render meshes. | public | — | — | `fafbseg`, `bancr` |
| C10 | FAFB v783 skeletons | One SWC per neuron, in FAFB and in BANC space. | Public: `.../compiled_data/fafb_783/fafb_fafb_space_swc/<root_783>.swc`, `fafb_banc_space_swc/<root_783>_skeleton.swc` | not measured | v783 | `R/process/axonal_dcv_density.R`; `offsynapse_pool_by_compartment.py:45` hard-codes the O2 copy |
| C11 | Volumes readable anonymously | HTTP 200 on each `info`, 2026-11-04. | `gs://seunglab_lee_fly_cns_001_alignment/aligned/v0` (BANC EM); `gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe` (FAFB EM); `gs://flywire_v141_m783` (FAFB meshes); `gs://lee-lab_brain-and-nerve-cord-fly-connectome/nuclei/seg_v1` (BANC nuclei) and `.../neuron_meshes` (BANC meshes); `gs://zetta_lee_fly_cns_001_mito/250423_mito/seg` (BANC mitochondria) | - | v14; v888 | CloudVolume |
| C12 | Honeybee and pharaoh ant brain atlases | Li et al. 2022, Nat Ecol Evol. `Amel.rds`, `Mpha.rds`. | figshare 16616353 | not measured (online-only locally) | LOC gene ids in the bee | no script; `data/derived/fig2_{bee_vs_fly_per_gene,ant_rates}.csv` are tracked, UNKNOWN producer |
| C13 | Spider atlas | Jin et al. 2023, *Hylyphantes graminicola*. Double-gzipped: `gzip -dc` first. | GEO GSE241696; `Jin_etal2023_Spider_scRNA_Seurat.harmony.rds.gz` | not measured | custom assembly | as C12; `spider_detection_rates.csv` |
| C14 | *Aedes aegypti* atlas | Goldman et al. 2025. Brain t010 and thoracic ganglia t011. Read by HTTP byte range; a naive read fails. | `https://mosquito.cells.ucsc.edu/mosquito/t010/t010.h5ad`, `t011/t011.h5ad` | 30,698,193,370 bytes; 3.99 GB | - | as C12; `aedes_detection_rates.csv` |
| C15 | Cachero et al. 2026 nerve cord atlas | Nature. Read the paper's data statement for terms. 13 literal `dcv_ext("cachero_et_al_2026", ...)` derived tables are not tracked and have no row. | Zenodo record 19051788, `VNC.neurons.loom` | ~2.9 GB | - | `dcv_ext()` |

---

## 5. Totals (approximate, 2026-11-04)

From the manifest: 153 rows, DEPOSIT 77, HOLD 46, CITE 15, SKIP 15.

| group | size | note |
|---|---|---|
| DEPOSIT rows | about 11 GB | connectome rows, tables, flags, figure 2 chain, compartments, influence |
| A16 + A17, if ours | about 64 GB + 3-5 GB | ASB's decision |
| B28 HOLD (refit-only) | about 51 GB | leave out unless refitting is promised |
| B29 mask EM | about 108 GB of stores, or the zarrs (not measured) | ASB's decision |
| Mito (B27) | about 2.95 GB | Noah's consent |
| Tier C | cited | atlases about 76 GB plus arthropods; SWCs 118 GiB on public buckets |

## 6. Not located, or not verified (checked 2026-11-04)

- Sizes of the v6 instance zarrs (B29c, d): `du` timed out at 60 s on the login node. Use a SLURM job.
- `fafb_783_meta_np.csv` (B2): no producer is recorded, and its `FAFB_nucleus_id` is written as a float, so
  validate.py FAILS it until the ids are rewritten as text. ASB to say what produced it.
- `banc_sensory_to_dcv_influence.rds` (B7): no producer, and since 2026-11-19 no reader (row RETIRED; not deposited).
- Producers named by rows but absent at the tip: `O2 cluster script kind_vocab_fit.py` (B21a),
  `O2 cluster script fig7_nonlinear/readout.sbatch` (B22). `validate.py` lists these.
- The FlyWire v783 DOI to cite (C3), FlyWire's licence for re-hosting (B26), figshare 16616353 resolving (C12),
  sizes of the arthropod atlases (online-only in Dropbox). Whether Dataverse quotas a new DOI below 200 GB.
- PROVENANCE rows with an UNKNOWN producer (B0), including the four arthropod rate tables.

## Changes pending the sub-pixel rebuild (2026-11-11, ROADMAP 738b)

- The whole-cell exports (A16b, A16d) ship as `<stem>_subpixel.parquet`: continuous shape metrics, the binary-mask values kept as
  `crop_<name>`, appearance columns, and `is_rep_subpixel`. The original files then ship no more.
- Rows derived from the figure 2(a) classes or the NP flags are rebuilt on the refit and re-pointed: A11 (both), B28a, B28b, B28m,
  B28m_fafb, B28u (both), B21a (HOLD), B33 (HOLD; models become supervised q64b + Network A), A7a, A7b, A8d; and, keyed on the
  exports' group_id/root_id, A16g/A16h, B20, B28t, B28v, B28w, A5a/A5b, A6c/A6d. A14, B0 and B0b move with them.
- Not shipped (usage audit 2026-11-11, no reader in the paper's code): A9b, A9d, A17a, A17d, B9e, B25c.
