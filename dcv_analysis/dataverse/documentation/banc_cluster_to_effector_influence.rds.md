---
filename: banc_cluster_to_effector_influence.rds
size_bytes: 531653
size_human: 531.7 KB
md5: 7d018c2741c64c008584fd7d0bc85fe7
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Influence of each BANC DCV-rich connectivity cluster onto effector neurons (R list). Serves
  Figure 6c and Methods, "DCV-percentile wiring and shared connectivity groups". Producer: R/process/cluster_effector_influence.R.'
categories:
- Data
directoryLabel: dcv_data/derived/influence
restrict: false
tabIngest: false
---

# banc_cluster_to_effector_influence.rds

## Purpose

This object says which efferent neurons each connectivity cluster drives. We compute influence as in the BANC connectome paper: the steady state of a linear model on the synaptic graph, with connections of at least 5 synapses weighted by their share of the target's input (Methods, "Influence"). Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cluster_effector_influence.R`. Input: `banc_dcv_connectivity_umap_joint.rds`, `banc_influence_calculator.rds`.

## Schema

| element | meaning |
|---|---|
| `influence` | One row per effector and cluster: `id`, `Influence_score_(unsigned)`, `adjusted_influence`, `cluster`. |
| `effectors` | One row per effector (1,021): `id`, `cell_type`, `super_class`, `flow`. |
| `cluster_size` | One row per cluster (35): `cluster`, `n_seeds`, `n_types`. |
| `n_clusters` | 35. |
| `min_count` | Synapse floor per edge, 5. |

## Usage

```r
x <- readRDS("banc_cluster_to_effector_influence.rds"); head(x$influence)
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `banc_dcv_connectivity_umap_joint.rds`: the clusters.
- `cluster_names.csv`: names.

## Notes

- Ids are text. Effectors are BANC `flow == efferent`, or super class motor or visceral circulatory.
