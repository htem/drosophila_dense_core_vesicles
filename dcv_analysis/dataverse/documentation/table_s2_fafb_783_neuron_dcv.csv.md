---
filename: table_s2_fafb_783_neuron_dcv.csv
size_bytes: 30962159
size_human: 31.0 MB
md5: 25d792ae0e43c0c9f3b7b45e3479c502
nrows: 137992
ncols: 22
content_type: text/csv
id_columns: root_id;nucleus_id
description: 'Table S2. DCV counts and densities for every FAFB v783 neuron (137,992), with the columns
  of Table S1 except fafb_cell_type. Related to Figure 2. Methods, "DCV ground truth and detection". Producer:
  R/process/build_supplemental_data.R, with counts from O2 cluster script supplemental_data_np_counts.py.
  Ids are text.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# table_s2_fafb_783_neuron_dcv.csv

## Purpose

This table gives each FAFB neuron's DCV counts and densities, so a reader can look up any neuron or cell type without the large detection files. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/build_supplemental_data.R`. Whole-cell counts come from `data/derived/supplemental_data/supplemental_data_np_fafb.csv.gz` (in `figure_inputs.zip`), written by `O2 cluster script supplemental_data_np_counts.py` from `fafb_783_cell_dcv_reannot_v2.parquet`, the triage network's per-DCV NP call (an NP-DCV is a DCV it calls neuropeptidergic) and `fafb_783_cell_dcv_compartments.parquet`. That table has `root_id`, `dcv_count`, `dcv_voxels`, `np_dcv_count`, `np_dcv_voxels`, `whole_cell_soma_dcv_count`, `np_soma_dcv_count`, `np_soma_dcv_voxels`, `n_core` and `n_core_darker`, with voxels in 8 nm-equivalent px. NP shares come from `data/derived/dcv_calls/np_dcv_soma_density_fafb.csv.gz` (in `figure_inputs.zip`), written by `O2 cluster script fig2_final/triage/np_soma_density.py`. Soma columns come from `fafb_783_soma_dcv_density_scores_reannot_v2.parquet`. Volume = voxels x 8 x 8 x 40 nm.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | text (id) | FAFB neuron id, the v783 root. | id |
| `nucleus_id` | text (id) | Nucleus id of the soma. Empty if none. | id |
| `cell_type` | text | Cell type. |  |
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
| `soma_dcv_count` | double | Whole-cell DCV detections whose position falls in the soma mask, counted whichever neuron each detection is assigned to, so it can exceed `dcv_count`. Empty with no soma score, including afferents. | count |
| `soma_dcv_density` | double | Volume of the DCVs in `soma_dcv_count` / `soma_volume`. Empty with no soma score. | fraction |
| `soma_np_share` | double | Share of the neuron's sampled whole-cell DCVs that the triage network calls neuropeptidergic. Neurons of the network's training cell types are scored by the cross-validation model that did not see them. Empty where the cell body has no DCV sample. | fraction |
| `soma_np_share_source` | text | `soma` if the share is taken over the neuron's soma DCVs (10 or more sampled), `whole` if over all its sampled DCVs. | |
| `soma_np_dcv_density` | double | Soma NP-DCV density, `soma_dcv_density` x `soma_np_share`: the density the DCV-rich threshold is set on (Table S3). Empty if either is empty. | fraction |
| `soma_volume` | double | Soma mask volume, nucleus removed. | um3 |
| `cell_volume` | double | Neuron volume, from `fafb_783_meta.feather` (`volume_nm3`). | um3 |
| `cable_length_um` | double | Cable length, from `fafb_783_meta_np.csv` (`cable_length`). | um |

## Usage

```r
x <- readr::read_csv("table_s2_fafb_783_neuron_dcv.csv", col_types = readr::cols(root_id = "c", nucleus_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("table_s2_fafb_783_neuron_dcv.csv", dtype={"root_id": str, "nucleus_id": str})
```

## Related files

- `fafb_783_soma_dcv_density_scores_reannot_v2.parquet`: the soma scores.
- `fafb_783_cell_dcv_reannot_v2.parquet`: every detection.
- `fafb_783_cell_dcv_triage_call.parquet`: the NP-DCV call per DCV.
- `table_s3_cell_type_census.csv`: the same neurons summarized by cell type.
- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.0, Zenodo doi:10.5281/zenodo.24693672): the literature annotation of neuropeptide expression. Not deposited here.

## Notes

- 137,992 rows. Median `dcv_density` is 0.00079. The columns match Table S1, without `fafb_cell_type`.
- `dcv_density` and `soma_dcv_density` are volume fractions, not counts per volume. The detector's `area` is in 8 nm-equivalent px and this connectome's sections are 40 nm.
- The two detectors do not share a scale. Compare the connectomes by rank or percentile.
- Neurons with detections but no row in the neuron table are left out.
- `dcv_rich` is the paper's call on the basis used for the neuron. Afferent neurons take the axonal cut, listed in `sensory_types` of `cell_dcv_threshold.rds`. All others take the soma cut in Table S3. Cell types are matched by name, so a few afferent neurons with a shared name can differ from the type's listed call. 204 afferent neurons in 30 cell-type names read TRUE.
- Read ids as text (README, "Identifiers").
