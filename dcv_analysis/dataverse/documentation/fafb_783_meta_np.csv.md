---
filename: fafb_783_meta_np.csv
size_bytes: 177645212
size_human: 177.6 MB
md5: 5452f9f23acc74ef26ef790f2b460ad1
nrows: 137670
ncols: 224
content_type: text/csv
id_columns: root_783
description: 'FAFB neuron table: root ids, annotation, soma position, morphology, synapse counts, transmitter
  predictions and the paper''s DCV scores (soma and whole-cell DCV count and density, percentile brackets
  within FAFB, and the DCV-rich cell-type call), as read by the FAFB loader R/startup/fafb_load_meta.R
  and the figure 7 model. Producer: R/process/refresh_fafb_meta_dcv.R.'
categories:
- Data
directoryLabel: dcv_data/derived/annotations
restrict: false
tabIngest: false
---

# fafb_783_meta_np.csv

## Purpose

This table is the FAFB neuron table the paper's code reads: annotation, soma position, morphology, synapse counts and transmitter predictions for each FAFB v783 neuron, with the paper's DCV scores alongside. The FAFB loader takes the per-neuron measures that the published FAFB metadata does not carry, such as soma position and synapse counts, from this table. Terms are defined in the glossary in `README.md`.

## Provenance

The 22 March 2026 FAFB annotation snapshot, with its DCV columns replaced by `R/process/refresh_fafb_meta_dcv.R`. DCV counts, densities, the per-neuron NP-DCV columns and the DCV-rich call are copied from Supplemental Data 2, which is built from the v2 detection tables. Percentile brackets are computed within FAFB over every neuron in Supplemental Data 2. DCV columns with no current equivalent were removed, as were two empty embargoed columns and the annotation database's own bookkeeping columns. Neurons absent from Supplemental Data 2 (1,304) have NA DCV values. Id columns hold whole numbers; read them as text.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_783` | text (id) | FlyWire v783 root id. Join on this column. | id |
| `fafb_id` | text (id) | Same value as `root_783`. | id |
| `root_id` | text (id) | Root id in the annotation source, equal to `root_783` for 78% of neurons. Do not join on it. | id |
| `banc_id` | text (id) | Matched BANC neuron, where one is recorded; blank for most neurons. | id |
| `nucleus_id` | text (id) | Nucleus id; blank where there is none. | id |
| `side` | text | Soma side: left, right or center. |  |
| `nerve` | text | Entry or exit nerve, where annotated. |  |
| `flow` | text | Afferent, intrinsic or efferent. |  |
| `super_class` | text | Super class. |  |
| `cell_class` | text | Cell class. |  |
| `cell_type` | text | Cell type. |  |
| `cell_function_detailed` | text | Annotated function, where known. |  |
| `hemilineage` | text | Hemilineage. |  |
| `ito_lee_hemilineage` | text | Hemilineage in Ito-Lee nomenclature. |  |
| `top_nt` | text | Predicted transmitter. |  |
| `FAFB_top_nt` | text | Predicted transmitter in the FAFB source annotation. |  |
| `neurotransmitter_verified` | text | Transmitter reported in the literature, where known. |  |
| `soma_x`, `soma_y`, `soma_z` | double | Soma position, in voxels of 4 x 4 x 40 nm (inferred from the value range). | voxels |
| `soma_volume` | double | Soma volume in source units. Use `soma_volume` in Supplemental Data 2 for calibrated values. | source units |
| `cable_length` | double | Total cable length. | um |
| `axon_length`, `dend_length`, `pd_length` | double | Cable in the axon, the dendrite and the primary dendrite. | um |
| `segregation_index` | double | Separation of inputs and outputs between axon and dendrite, 0 to 1. |  |
| `projection_score` | double | Cable-derived projection score from the source pipeline. |  |
| `branchpoints`, `endpoints` | double | Skeleton branch points and end points. | count |
| `total_outputs`, `total_inputs` | double | Synapses made and received. | count |
| `axon_outputs`, `dend_outputs`, `axon_inputs`, `dend_inputs` | double | The same counts per compartment. | count |
| `total_outputs_density`, `total_inputs_density`, `axon_outputs_density`, `dend_outputs_density`, `axon_inputs_density`, `dend_inputs_density` | double | The same counts per unit of cable. | per um |
| `gaba`, `acetylcholine`, `glutamate`, `octopamine`, `serotonin`, `dopamine` | double | Predicted probability of each transmitter. | 0 to 1 |
| `conf_nt_p` | double | Confidence of the transmitter prediction. | 0 to 1 |
| `top_p` | double | Probability of the top prediction. | 0 to 1 |
| `soma_dcv_density` | double | Soma DCV density: DCV volume / soma volume (soma model). NA for afferent and ascending neurons, whose somata lie outside the volume. | fraction |
| `soma_np_share` | double | Share of the neuron's sampled whole-cell DCVs that the triage network calls neuropeptidergic. NA with no sampled DCVs. | fraction |
| `soma_np_share_source` | text | `soma` if the share is taken over the neuron's soma DCVs (10 or more sampled), `whole` if over all its sampled DCVs. | |
| `soma_np_dcv_density` | double | Soma NP-DCV density, `soma_dcv_density` x `soma_np_share`: the density the DCV-rich call is made on. | fraction |
| `soma_dcv_count` | double | Soma DCV count (3D vesicles). | count |
| `dcv_density` | double | Whole-cell DCV density: DCV volume / cell volume. | fraction |
| `dcv_count` | double | Whole-cell DCV count. | count |
| `soma_dcv_99` ... `soma_dcv_01` | logical | Soma DCV density at or above the 99th, 95th, 75th, 50th, 25th, 5th and 1st percentile of FAFB. |  |
| `soma_dcv_bracket` | text | Highest of those percentiles reached: 99th to 1st, or <1st. |  |
| `dcv_99` ... `dcv_01`, `dcv_bracket` | logical, text | The same for whole-cell DCV density. |  |
| `dcv_rich` | logical | The neuron's cell type is DCV-rich, a cell-type call: its median soma NP-DCV density (soma DCV density times the share of its soma DCVs the triage network calls neuropeptidergic) is above the paper's threshold. Afferent neurons, which have no soma score, are called on whole-cell DCV density in the axon instead. |  |
| `known_peptides`, `known_peptides_evidence` | text | Neuropeptides reported for the cell type, and the kind of evidence. |  |
| `neuropeptide_verified`, `neuropeptide_verified_source`, `neuropeptide_verified_evidence`, `neuropeptide_verified_confidence`, `neuropeptide_verified_evidence_type` | text | Neuropeptide ground truth as compiled from the literature, with source, evidence and confidence. |  |
| `neurotransmitter_verified_source` | text | Source of `neurotransmitter_verified`. |  |
| `FAFB_*` | mixed | Annotation copied from the FAFB (FlyWire) release, e.g. `FAFB_cell_type`, `FAFB_side`, `FAFB_nucleus_id`. |  |
| `MANC_*` | mixed | Annotation of the matched MANC neuron, where one exists; blank for most neurons. |  |
| `franken_*` | text | Annotation from the cross-dataset consensus table. |  |
| `seed`, `seed_00` ... `seed_12`, `cluster` | text | Annotation-pipeline grouping fields. |  |
| `nodes`, `segments`, `n_trees`, `connectors` | double | Skeleton statistics. | count |
| `*_side_index` | double | Laterality of synapses, overall and per compartment. | -1 to 1 |
| `pd_*`, `pn_*`, `*_width` | double | Synapse counts, cable and calibre of the primary dendrite and primary neurite, and calibre per compartment. | count, um |
| other columns | text | Further annotation from the snapshot (for example `region`, `origin`, `sez_class`, `hemibrain_type`, `status`). |  |

## Usage

```r
x <- readr::read_csv("fafb_783_meta_np.csv", col_types = readr::cols(root_783 = "c", fafb_id = "c", root_id = "c", banc_id = "c", nucleus_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("fafb_783_meta_np.csv", dtype={"root_783": str, "fafb_id": str, "root_id": str, "banc_id": str, "nucleus_id": str})
```

## Related files

- `fafb_783_meta.feather`: the published FAFB metadata.
- `supplemental_data_file_2.csv`: the source of the DCV columns here.

## Notes

- 137,670 rows, 224 columns.
- The DCV columns equal Supplemental Data 2 for every neuron the two share.
