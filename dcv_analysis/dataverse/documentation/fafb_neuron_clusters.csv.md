---
filename: fafb_neuron_clusters.csv
size_bytes: 647737
size_human: 647.7 KB
md5: f56a195e63b230a18f5cedb88709d7ac
nrows: null
ncols: null
content_type: text/csv
id_columns: root_id
description: 'FAFB neuron to DCV-rich connectivity cluster map, one row per neuron. Serves Figure 6b and
  Figure S21. Producer: R/process/cluster_names.R.'
categories:
- Data
directoryLabel: clusters
restrict: false
tabIngest: false
---

# fafb_neuron_clusters.csv

## Purpose

This table gives the connectivity cluster of each neuron of a DCV-rich type in FAFB. It is keyed on neuron ids, which are stable where type names are not. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cluster_names.R`. Input: `banc_dcv_connectivity_umap_joint.rds`, `cluster_names.csv` and the FAFB neuron table.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | text (id) | FAFB neuron id. | id |
| `cell_type` | text | Cell type. |  |
| `side` | text | Side. |  |
| `super_class` | text | Super class. |  |
| `cluster` | text | Cluster, `C1` to `C35`. |  |
| `cluster_name` | text | Name of the cluster. |  |
| `confidence` | text | Confidence in the name: `ok` or `low`. |  |

## Usage

```r
x <- readr::read_csv("fafb_neuron_clusters.csv", col_types = readr::cols(root_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("fafb_neuron_clusters.csv", dtype={"root_id": str})
```

## Related files

- `table_s5_shared_connectivity_groups.csv`: the same clusters per cell type.
- `cluster_names.csv`: names with evidence.
- `banc_dcv_connectivity_umap_joint.rds`: the embedding.

## Notes

- 7,918 rows. Neurons of DCV-rich types only.
- Clusters are fitted on cell types, so every neuron of a type has one cluster.
- FAFB is a brain, so clusters confined to the nerve cord have no FAFB rows.
- Read ids as text (README, "Identifiers").
