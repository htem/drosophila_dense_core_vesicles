---
filename: banc_888_cytoneme_census_neurons.csv.gz
size_bytes: 692865
size_human: 692.9 KB
md5: 470950b0b6dfc169a7447af3a8f76b4a
nrows: 14692
ncols: 18
content_type: application/gzip
id_columns: id
description: 'Cytoneme census, one row per BANC v888 neuron of the census cohort: cell body radius, processes
  leaving the cell body, and NP-DCVs on them, before the cuts of cytoneme_definition.csv. Serves Figure
  3 and Figure S9. Producer: python/cytonemes/cytoneme_mesh_census.py. id is the root id, as text.'
categories:
- Data
directoryLabel: dcv_data/derived/cytoneme_census
restrict: false
tabIngest: false
---

# banc_888_cytoneme_census_neurons.csv.gz

## Purpose

A cytoneme is a cell body process that carries NP-DCVs. The cuts are in `cytoneme_definition.csv`: at least 5 NP-DCVs on a process at least 1.75 um long with an equivalent radius of at least 0.2 um. This table has one row per BANC v888 neuron of the census cohort: every neuron of the DCV-rich cell types scored, a reference sample of the same size from other cell types, and named cell types.

## Provenance

Producers `python/cytonemes/cytoneme_mesh_census.py` (measurement on the neuron mesh) and `python/cytonemes/cytoneme_census_summary.py` (merge). The mesh is cropped around the cell body, processes are segmented as tubes with a neck, and NP-DCVs up to 6 um past the cell body surface are put on the nearest mesh vertex within 1 um.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `id` | text | id | Neuron id (BANC v888 root). |
| `cell_type` | text |  | Cell type. |
| `side` | text |  | Hemisphere. |
| `group` | text |  | `rich` (neuron of a DCV-rich cell type), `reference`, or `named`. |
| `dcv_density_score` | number | volume fraction | The neuron's cell body DCV density (all DCVs, `dcv_density_score` of the cell body score table), read when the cohort was built. |
| `R_um` | number | um | Cell body radius. |
| `rich_type` | logical |  | TRUE when the cell type is DCV-rich. |
| `R_surf_um` | number | um | Radius taken as the cell body surface. |
| `status` | text |  | `ok`, `no_swc` (no skeleton, not measured) or `failed`. |
| `n_proc` | number | processes | Cell body processes found, before the length and radius cuts. |
| `n_proc_np` | number | processes | Processes carrying at least 1 NP-DCV. |
| `n_np_on_proc` | number | DCVs | NP-DCVs on processes. |
| `len_total_um` | number | um | Summed process length. |
| `len_median_um` | number | um | Median process length. |
| `n_np_window` | number | DCVs | NP-DCVs 0 to 6 um past the cell body surface. |
| `n_candidates` | number |  | Mesh pieces outside the cell body that were tested, before the process rule kept `n_proc` of them. |
| `sec` | number | s | Run time for the neuron. |
| `error` | text |  | Error text when the neuron failed. |

## Usage

```r
library(readr)
x <- read_csv("banc_888_cytoneme_census_neurons.csv.gz", col_types = cols(id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_cytoneme_census_neurons.csv.gz", dtype={"id": str})
```

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. A neuron is cytoneme-positive when at least one of its rows in `banc_888_cytoneme_census_processes.csv.gz` passes all three cuts. The `n_proc` columns here are before the length and radius cuts, so do not count cytonemes from this table alone.

- The process columns (`n_proc`, `n_proc_np`, `n_np_on_proc`, `len_total_um`, `len_median_um`) count every process, before the length and radius cuts of `cytoneme_definition.csv`. 22,101 of 26,006 processes fail those cuts. For neurons with a cytoneme, apply the rule to the process table, or read the type table.
