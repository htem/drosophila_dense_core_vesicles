---
filename: cluster_membership_summary.csv
size_bytes: 1688
size_human: 1.7 KB
md5: d7b8c4073bdeb43ebd5264b640c45c38
nrows: null
ncols: null
content_type: text/csv
id_columns: null
description: 'Neurons and cell types per DCV-rich connectivity cluster and connectome. Serves Figure 6b
  and Figure S21. Producer: R/process/cluster_names.R.'
categories:
- Data
directoryLabel: clusters
restrict: false
tabIngest: false
---

# cluster_membership_summary.csv

## Purpose

This table gives the size of each connectivity cluster in each connectome. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cluster_names.R`, from `banc_neuron_clusters.csv` and `fafb_neuron_clusters.csv`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `cluster` | text | Cluster, `C1` to `C35`. |  |
| `cluster_name` | text | Name. |  |
| `confidence` | text | `ok` or `low`. |  |
| `n_neurons_BANC` | integer | BANC neurons. | count |
| `n_neurons_FAFB` | integer | FAFB neurons. | count |
| `n_cell_types_BANC` | integer | BANC cell types. | count |
| `n_cell_types_FAFB` | integer | FAFB cell types. | count |

## Usage

```r
x <- readr::read_csv("cluster_membership_summary.csv")
```

```python
import pandas as pd
x = pd.read_csv("cluster_membership_summary.csv")
```

## Related files

- `banc_neuron_clusters.csv`, `fafb_neuron_clusters.csv`: the rows counted here.
- `cluster_names.csv`: the names.

## Notes

- 35 rows.
