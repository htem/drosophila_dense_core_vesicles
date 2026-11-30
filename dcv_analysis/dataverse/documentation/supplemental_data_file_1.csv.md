---
filename: supplemental_data_file_1.csv
size_bytes: 41614646
size_human: 41.6 MB
md5: f72357484e1f14e25822cae2e603595d
nrows: 188508
ncols: 23
content_type: text/csv
id_columns: root_id;nucleus_id
description: 'Supplemental Data 1: every BANC v888 neuron (188,508), with identity, whole-cell and soma
  DCV counts and densities, the same for NP-DCVs, and volumes. Start here for per-neuron numbers. Methods,
  "DCV ground truth and detection". Producer: R/process/build_supplemental_data.R, with counts from O2 cluster script supplemental_data_np_counts.py.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# supplemental_data_file_1.csv

## Purpose

This table gives each BANC neuron's DCV counts and densities, so a reader can look up any neuron or cell type without the large detection files. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/build_supplemental_data.R`. Whole-cell counts come from `data/derived/supplemental_data/supplemental_data_np_banc.csv.gz` (in `figure_inputs.zip`), written by `O2 cluster script supplemental_data_np_counts.py` from `banc_888_cell_dcv_v2.parquet`, `banc_888_cell_dcv_np_class.parquet` and `banc_888_cell_dcv_compartments.parquet`. That table has `root_id`, `dcv_count`, `dcv_voxels`, `np_dcv_count`, `np_dcv_voxels`, `whole_cell_soma_dcv_count`, `np_soma_dcv_count`, `np_soma_dcv_voxels`, `n_core` and `n_core_darker`, with voxels in 8 nm-equivalent px. NP shares come from `data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz` (in `figure_inputs.zip`), written by `O2 cluster script fig2_final/triage/np_soma_density.py`. Soma columns come from `banc_888_soma_dcv_density_scores_v2.parquet`. Volume = voxels x 8 x 8 x 45 nm.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | text (id) | BANC neuron id, the v888 root. | id |
| `nucleus_id` | text (id) | Nucleus id of the soma. Empty if none. | id |
| `cell_type` | text | Cell type. |  |
| `fafb_cell_type` | text | FAFB name of the cell type. Use it to match types across connectomes. |  |
| `super_class` | text | Super class. |  |
| `cell_class` | text | Cell class. |  |
| `flow` | text | `intrinsic`, `afferent` or `efferent`. |  |
| `side` | text | Side of the neuron. |  |
| `region` | text | CNS region. |  |
| `hemilineage` | text | Hemilineage. |  |
| `neurotransmitter_predicted` | text | Predicted transmitter. |  |
| `known_peptides` | text | Neuropeptides reported for the cell type in `drosophila_neuropeptides`. Empty if none. |  |
| `dcv_rich` | boolean | TRUE if the neuron's cell type is called DCV-rich: on the axonal cut for afferent neurons, on the soma cut for all others. See Notes. | logical |
| `dcv_count` | integer | Whole-cell DCV detections of the neuron (`is_rep` rows). | count |
| `dcv_density` | double | DCV volume / `cell_volume`, whole cell. | fraction |
| `soma_dcv_count` | double | Soma model: 3D DCV detections in the soma mask. Empty with no soma score, including afferents. | count |
| `soma_dcv_density` | double | Soma model: DCV volume / `soma_volume`. Empty with no soma score. | fraction |
| `soma_np_share` | double | Share of the neuron's sampled whole-cell DCVs that the triage network calls neuropeptidergic. Neurons of the network's training cell types are scored by the cross-validation model that did not see them. Empty with no sampled DCVs. | fraction |
| `soma_np_share_source` | text | `soma` if the share is taken over the neuron's soma DCVs (10 or more sampled), `whole` if over all its sampled DCVs. | |
| `soma_np_dcv_density` | double | Soma NP-DCV density, `soma_dcv_density` x `soma_np_share`: the density the DCV-rich threshold is set on (Supplemental Data 3). Empty if either is empty. | fraction |
| `soma_volume` | double | Soma mask volume, nucleus removed. | um3 |
| `cell_volume` | double | Neuron volume, from `banc_888_metrics.feather`. | um3 |
| `cable_length_um` | double | Cable length, from `banc_888_meta.feather` (`l2_cable_length_um`). | um |

## Usage

```r
x <- readr::read_csv("supplemental_data_file_1.csv", col_types = readr::cols(root_id = "c", nucleus_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("supplemental_data_file_1.csv", dtype={"root_id": str, "nucleus_id": str})
```

## Related files

- `banc_888_soma_dcv_density_scores_v2.parquet`: the soma scores.
- `banc_888_cell_dcv_v2.parquet`: every detection.
- `banc_888_cell_dcv_np_class.parquet`: the class call per detection.
- `supplemental_data_file_3.csv`: the same neurons summarized by cell type.
- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, Zenodo doi:10.5281/zenodo.24693672): the literature annotation of neuropeptide expression. Not deposited here.

## Notes

- 188,508 rows. Median `dcv_density` is 0.0013. 3 neurons have no density because they have no positive volume.
- `dcv_density` and `soma_dcv_density` are volume fractions, not counts per volume. The detector's `area` is in 8 nm-equivalent px and this connectome's sections are 45 nm.
- The two detectors do not share a scale. Compare the connectomes by rank or percentile.
- Neurons with detections but no row in the neuron table are left out.
- `dcv_rich` is the paper's call on the basis used for the neuron. Afferent neurons take the axonal cut, listed in `sensory_types` of `cell_dcv_threshold_banc.rds`. All others take the soma cut in Supplemental Data 3. Cell types are matched by name, so a few afferent neurons with a shared name can differ from the type's listed call. 295 afferent neurons in 36 cell-type names read TRUE.
- Read ids as text (README, "Identifiers").
