---
filename: table_s5_shared_connectivity_groups.csv
size_bytes: 361645
size_human: 361.6 KB
md5: 742b4ef2dc5bcb0e306872166a0b46b1
nrows: 3138
ncols: 11
content_type: text/csv
id_columns: dataset;cell_type
description: 'Table S5. Membership of the shared connectivity groups (SCGs), one row per connectome and
  cell type. Related to Figure 5. Methods, "DCV-percentile wiring and connectivity groups". Producer:
  R/process/cluster_membership_table.R, copied by R/process/build_supplemental_data.R.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# table_s5_shared_connectivity_groups.csv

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
| `median_soma_np_dcv_density` | double | Median soma NP-DCV density of the type (median over its neurons of the soma density counting only DCVs classed as neuropeptidergic, NP-DCVs). This is the density the DCV-rich call uses: a type is DCV-rich when this median lies above the threshold in `peptidergic_threshold.rds` (column `density_col_fafb` / `density_col_banc` there names the per-neuron column). Neurons with no scored soma or a density of 0 are left out of the median; NA where no neuron of the type is scored. | fraction of soma volume |
| `top_nt` | text | Most common predicted transmitter. |  |
| `flow` | text | `intrinsic` or `efferent`. |  |
| `cross_connectome_matched` | boolean | TRUE if the type is embedded in both connectomes. | logical |
| `known_peptides` | text | Neuropeptides reported for the type. |  |

## Usage

```r
x <- readr::read_csv("table_s5_shared_connectivity_groups.csv")
```

```python
import pandas as pd
x = pd.read_csv("table_s5_shared_connectivity_groups.csv")
```

## Related files

- `banc_neuron_clusters.csv`, `fafb_neuron_clusters.csv`: the same clusters per neuron.
- `cluster_names.csv`: names with evidence.
- `banc_dcv_connectivity_umap_joint.rds`: the embedding.

## Notes

- 3,138 rows: 1,491 BANC and 1,647 FAFB.
- Afferent neurons are not in the embedding.
- Use `cluster`, not the name, as a key.
