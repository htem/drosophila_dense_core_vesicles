---
filename: cluster_names.csv
size_bytes: 21050
size_human: 21.1 KB
md5: 68c50aa51598f17645332fdcc5c90b1d
nrows: 35
ncols: 4
content_type: text/csv
id_columns: null
description: Names of the 35 shared connectivity groups (SCGs), with confidence and evidence. Serves Figure
  5, Figures S17 and S18 and Methods, "DCV-percentile wiring and connectivity groups". Hand-written from
  each group's network, transmitters, neuropeptides, influence and member types.
categories:
- Data
directoryLabel: dcv_data/derived/clusters
restrict: false
tabIngest: false
---

# cluster_names.csv

## Purpose

This table gives each connectivity cluster its name and says why. Terms are defined in the glossary in `README.md`.

## Provenance

Written by hand, cluster by cluster, from network, transmitters, neuropeptides, influence and the best-studied member types (Methods). `R/process/cluster_names.R` reads it. No script produces it.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `cluster` | text | Cluster, `C1` to `C35`. The key. |  |
| `cluster_name` | text | Name of the cluster. |  |
| `confidence` | text | `ok` or `low`. |  |
| `evidence` | text | What the name rests on, in words. |  |

## Usage

```r
x <- readr::read_csv("cluster_names.csv")
```

```python
import pandas as pd
x = pd.read_csv("cluster_names.csv")
```

## Related files

- `table_s5_shared_connectivity_groups.csv`: cell types per cluster.
- `cluster_membership_summary.csv`: cluster sizes.

## Notes

- 35 rows.
- A name is a summary for readers. Use `cluster` as a key.
