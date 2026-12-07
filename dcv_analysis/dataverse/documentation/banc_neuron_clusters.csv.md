---
filename: banc_neuron_clusters.csv
size_bytes: 711274
size_human: 711.3 KB
md5: fdbc7703a23675c7f67d698a034b3137
nrows: 6664
ncols: 8
content_type: text/csv
id_columns: root_id;nucleus_id
description: 'BANC neuron to shared connectivity group (SCG) map, one row per neuron. Serves Figure 5
  and Figures S17 and S18. Producer: R/process/cluster_names.R.'
categories:
- Data
directoryLabel: dcv_data/derived/clusters
restrict: false
tabIngest: false
---

# banc_neuron_clusters.csv

## Purpose

This table gives the connectivity cluster of each neuron of a DCV-rich type in BANC. It is keyed on neuron ids, which are stable where type names are not. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cluster_names.R`. Input: `banc_dcv_connectivity_umap_joint.rds`, `cluster_names.csv` and the BANC neuron table.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | text (id) | BANC neuron id. | id |
| `nucleus_id` | text (id) | Nucleus id of the soma. | id |
| `cell_type` | text | Cell type. |  |
| `side` | text | Side. |  |
| `super_class` | text | Super class. |  |
| `cluster` | text | Cluster, `C1` to `C35`. |  |
| `cluster_name` | text | Name of the cluster. |  |
| `confidence` | text | Confidence in the name: `ok` or `low`. |  |

## Usage

```r
x <- readr::read_csv("banc_neuron_clusters.csv", col_types = readr::cols(root_id = "c", nucleus_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("banc_neuron_clusters.csv", dtype={"root_id": str, "nucleus_id": str})
```

## Related files

- `table_s5_shared_connectivity_groups.csv`: the same clusters per cell type.
- `cluster_names.csv`: names with evidence.
- `banc_dcv_connectivity_umap_joint.rds`: the embedding.

## Notes

- 7,854 rows. Neurons of DCV-rich types only.
- Clusters are fitted on cell types, so every neuron of a type has one cluster.
- Read ids as text (README, "Identifiers").
