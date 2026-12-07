---
filename: banc_dcv_connectivity_umap.rds
size_bytes: 29774
size_human: 29.8 KB
md5: 4b25325fa232cf5c58af2c8339330283
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'BANC-only connectivity embedding of 1,110 DCV-rich cell types (R list), with 37 clusters
  of its own. Producer: R/figures/panels_dcv_connectivity_umap.R.'
categories:
- Data
directoryLabel: reproducibility/influence
restrict: false
tabIngest: false
---

# banc_dcv_connectivity_umap.rds

## Purpose

This object holds a map of BANC DCV-rich cell types by wiring. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/figures/panels_dcv_connectivity_umap.R`. Input: partner synapse counts per type (connections of at least 5 synapses).

## Schema

| element | meaning |
|---|---|
| `df` | One row per type (1,110): `cell_type`, `UMAP1`, `UMAP2`, `raw_cluster`, `cluster`, `n`, `region`, `nt`, `flow_cls`, `dcv`, `peptide`. |
| `feat_dim` | 1,110 x 21,436. |
| `stability` | Adjusted Rand index over bootstrap resamples. |
| `n_clusters` | 37. |
| `n_neighbors` | 100. |

## Usage

```r
x <- readRDS("banc_dcv_connectivity_umap.rds"); str(x, max.level = 1)
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `banc_dcv_connectivity_umap_joint.rds`: the embedding the paper uses.

## Notes

- Its clusters are not the 35 clusters of `table_s5_shared_connectivity_groups.csv`. Numbers here do not correspond.
