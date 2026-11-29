---
filename: supplemental_data_file_4.csv
size_bytes: 327156
size_human: 327.2 KB
md5: 0214e4eca9815d4270c232b696d34121
nrows: null
ncols: null
content_type: text/csv
id_columns: dataset;cell_type
description: 'Supplemental Data 4: membership of the DCV-rich connectivity clusters, one row per connectome
  and cell type. Serves Figure 6b, Figure S21 and Methods, "DCV-percentile wiring and connectivity clusters".
  Producer: R/process/cluster_membership_table.R, copied by R/process/build_supplemental_data.R.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# supplemental_data_file_4.csv

## Purpose

This table says which connectivity cluster each DCV-rich cell type belongs to. We embedded the DCV-rich types of both connectomes in one space by their wiring and cut it into 35 clusters. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cluster_membership_table.R` (`data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv`); `R/process/build_supplemental_data.R` copies it. Input: `banc_dcv_connectivity_umap_joint.rds` and `cluster_names.csv`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `dataset` | text | `BANC` or `FAFB`. |  |
| `cell_type` | text | Cell type, as named in that connectome. |  |
| `cluster` | text | Cluster, `C1` to `C35`. The stable key. |  |
| `cluster_name` | text | Name of the cluster. |  |
| `n_neurons` | integer | Neurons of the type. | count |
| `median_soma_dcv_density` | double | Median soma DCV density of the type, counting all soma DCVs. Descriptive. | fraction |
| `median_soma_np_dcv_density` | double | Median soma NP-DCV density of the type: the density the DCV-rich call uses. | fraction |
| `top_nt` | text | Most common predicted transmitter. |  |
| `flow` | text | `intrinsic` or `efferent`. |  |
| `cross_connectome_matched` | boolean | TRUE if the type is embedded in both connectomes. | logical |
| `known_peptides` | text | Neuropeptides reported for the type. |  |

## Usage

```r
x <- readr::read_csv("supplemental_data_file_4.csv")
```

```python
import pandas as pd
x = pd.read_csv("supplemental_data_file_4.csv")
```

## Related files

- `banc_neuron_clusters.csv`, `fafb_neuron_clusters.csv`: the same clusters per neuron.
- `cluster_names.csv`: names with evidence.
- `banc_dcv_connectivity_umap_joint.rds`: the embedding.

## Notes

- 3,138 rows: 1,491 BANC and 1,647 FAFB.
- Afferent neurons are not in the embedding.
- Use `cluster`, not the name, as a key.
