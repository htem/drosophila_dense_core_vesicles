# Changelog

## Version 2.0
With the revised manuscript.

Added
- The NP-DCV call for every whole-cell DCV: `dcv_detections/banc/banc_888_cell_dcv_triage_call.parquet` and `dcv_detections/fafb/fafb_783_cell_dcv_triage_call.parquet`. An NP-DCV is a DCV that the triage network calls neuropeptidergic.
- Per-neuron NP-DCV counts and cell body NP-DCV density: `*_np_dcv_per_neuron.csv.gz` and `*_np_dcv_soma_density.csv.gz` in `dcv_detections/banc/` and `dcv_detections/fafb/`.
- NP-DCVs and cable by compartment, and NP-DCVs per um of cable: `dcv_data/derived/compartments/`.
- The cytoneme census and its rule: `dcv_data/derived/cytoneme_census/`.
- The source of each BANC skeleton: `dcv_data/derived/skeletons/banc_888_skeleton_source.csv.gz`.
- Weights of the triage network that makes the NP-DCV call, three networks per connectome: `dcv_detections/models/dcv_triage_checkpoints.zip`.
- Weights of the appearance networks of Figure 7 and Figure S20, the contrastive network and the supervised neuropeptide network, per connectome: `dcv_detections/models/dcv_appearance_network_checkpoints.zip`.
- Mitochondrion to neuron tables for BANC and FAFB, created by Noah Pettit, who is now listed as a contributor: `dcv_data/derived/mitochondria/`.
- The BANC simple edgelist that the paper's connection and influence analyses read: `dcv_data/connectome_snapshots/banc/banc_888_edgelist_simple_v3_dcv_paper.feather`. It differs from the file named `banc_888_edgelist_simple_v3.feather` in the BANC deposit (README, "Which BANC edgelist").

Changed
- The compartment of each whole-cell DCV (`banc_888_cell_dcv_compartments.parquet`, `fafb_783_cell_dcv_compartments.parquet`) is now labeled on the skeletons that the paper's placement analyses use. Labels differ from version 1.0 for the neurons whose skeleton changed.
- `primary_neurite_skeletons.zip` holds 148 skeletons (17 BANC, 131 FAFB). Version 1.0 held 295. The other BANC neurons now carry a primary neurite label in their own split skeleton. Members are under `trunks/`.
- `figure_inputs.zip`, `figures.zip` and `numbers.csv` follow the revised figures.
- Data S1 (the gallery of DCV-rich cell types) is rebuilt on the revised DCV-rich calls.
- The files of the supplemental items take the paper's item names: Tables S1 to S5, Methods S1 and Data S1 (README, "Names of the supplemental items"). Methods S1 holds the same bytes as in version 1.0.
- The description and the documentation of every file name the revised figures and Methods sections.
- Table S1 (`table_s1_banc_888_neuron_dcv.csv`): `dcv_rich` is the call of the neuron's own BANC cell type, connectivity subtypes pooled (the type's median cell body NP-DCV density above the BANC cut; afferents on the axonal cut; NA for a neuron with no cell type). One row whose id was not a BANC v888 root is dropped (188,507 rows), a `nucleus_id` of 1 is NA, and `soma_np_share` and its source are NA where the cell body has no DCV sample. 41,405,215 bytes.
- Table S2 (`table_s2_fafb_783_neuron_dcv.csv`): `soma_np_share` and its source are NA where the cell body has no DCV sample (28,461 rows); `dcv_rich` and the other columns are unchanged. 30,962,159 bytes.
- Table S3 (`table_s3_cell_type_census.csv`): 30 citation strings in `peptide_citation` and `peptide_evidence` corrected at their source (author names, years, punctuation). No call or number changed. 471,141 bytes.
- Table S5 (`table_s5_shared_connectivity_groups.csv`), `banc_neuron_clusters.csv` and `cluster_names.csv` name the groups as the revised figures do ("neuroendocrine" where version 1.0 said "neurosecretory").
- `peptidergic_threshold.json` and `cluster_names.csv`: text only. Two fields of the first held a file path of the machine that wrote it, and the evidence column of the second cited working notes. No number changed.

Removed
- `banc_888_cell_dcv_np_class.parquet` and `fafb_783_cell_dcv_np_class.parquet`, the placement class of each detection. Their `is_np` column was not the NP-DCV call, and no analysis of the paper reads them. Use the `*_cell_dcv_triage_call.parquet` tables for the NP-DCV call. Version 1.0 keeps both files.
- `banc_888_neuron_class_proximity.parquet` and `fafb_783_neuron_class_proximity.parquet`, the per-neuron counts by placement class. No figure or number of the paper reads them. The placement class layouts stay in `dcv_data/derived/dcv_appearance/`. Version 1.0 keeps both files.

Unchanged
- Detections, cell body tables, probability and instance volumes, ground truth, detector weights, thresholds, connectome tables, cluster membership and influence tables.

## Version 1.0
First release, with the preprint.
