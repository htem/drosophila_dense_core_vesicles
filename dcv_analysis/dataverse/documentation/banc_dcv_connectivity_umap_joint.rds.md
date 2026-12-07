---
filename: banc_dcv_connectivity_umap_joint.rds
size_bytes: 115123
size_human: 115.1 KB
md5: 5148c5e1afa29009d5f60a46662e4c08
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Joint BANC and FAFB connectivity embedding of 3,531 DCV-rich cell types, with the 35 shared
  connectivity groups (SCGs) every panel names (R list). Serves Figure 5, Figure S17 and Methods, "DCV-percentile
  wiring and connectivity groups". Producer: R/figures/panels_dcv_connectivity_umap.R.'
categories:
- Data
directoryLabel: dcv_data/derived/influence
restrict: false
tabIngest: false
---

# banc_dcv_connectivity_umap_joint.rds

## Purpose

This object holds the map of DCV-rich cell types by wiring, and their clusters. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/figures/panels_dcv_connectivity_umap.R`. Input: partner synapse counts per type (connections of at least 5 synapses), normalized and concatenated, 100 PCA components, UMAP with cosine metric, Ward.D2 cut with dynamicTreeCut.

## Schema

| element | meaning |
|---|---|
| `df` | One row per connectome and type (3,531): `row`, `UMAP1`, `UMAP2`, `raw_cluster`, `cluster`, `dataset`, `cell_type`, `matched`, `n`, `dcv` (median soma DCV density), `nt`, `flw`. |
| `feat_dim` | Feature matrix size, 3,531 x 24,804. |
| `stability` | Adjusted Rand index over bootstrap resamples of features. |
| `joint` | TRUE. |
| `matched` | FAFB to BANC distances of 921 matched types against random pairings (`n`, `med_obs`, `med_null`, `p`, `obs`, `null_d`). |
| `n_clusters` | 35. |
| `n_neighbors` | 15. |
| `n_pcs` | 100. |
| `var_retained` | Variance kept, 0.259. |
| `rank_stat` | Rank of a matched type's partner in the other connectome, each direction. |

## Usage

```r
x <- readRDS("banc_dcv_connectivity_umap_joint.rds"); table(x$df$cluster, x$df$dataset)
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `table_s5_shared_connectivity_groups.csv`: the same clusters as a table.
- `cluster_names.csv`: names.

## Notes

- Do not regenerate. A rebuild renumbers the clusters that every panel and number names.
