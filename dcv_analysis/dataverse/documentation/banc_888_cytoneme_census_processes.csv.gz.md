---
filename: banc_888_cytoneme_census_processes.csv.gz
size_bytes: 380313
size_human: 380.3 KB
md5: 0d6843ffc16a4530570a471bf3e8766e
nrows: 26006
ncols: 8
content_type: application/gzip
id_columns: id
description: 'Cytoneme census, one row per cell body process of a BANC v888 neuron: length, reach, equivalent
  radius, neck, elongation and NP-DCV count, before the cuts of cytoneme_definition.csv. Serves Figure
  3 and Figure S9. Producer: python/cytonemes/cytoneme_mesh_census.py. id is the root id, as text.'
categories:
- Data
directoryLabel: dcv_data/derived/cytoneme_census
restrict: false
tabIngest: false
---

# banc_888_cytoneme_census_processes.csv.gz

## Purpose

A cytoneme is a cell body process that carries NP-DCVs. The cuts are in `cytoneme_definition.csv`: at least 5 NP-DCVs on a process at least 1.75 um long with an equivalent radius of at least 0.2 um. This table has one row per cell body process of a BANC v888 census neuron, before the cuts.

## Provenance

Producers as for the neuron table. A process is a tube leaving the cell body, segmented on the neuron mesh.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `id` | text | id | Neuron id (BANC v888 root). |
| `proc` | integer |  | Process number within the neuron. |
| `length_um` | number | um | Length of the process from the cell body tissue. |
| `reach_um` | number | um | How far the process reaches past the cell body surface. |
| `r_eq_um` | number | um | Equivalent cross-section radius. |
| `neck_um` | number | um | Width of the neck where the process leaves the cell body. |
| `elong` | number | ratio | Elongation of the process. |
| `n_np` | integer | DCVs | NP-DCVs on the process. |

## Usage

```r
library(readr)
x <- read_csv("banc_888_cytoneme_census_processes.csv.gz", col_types = cols(id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_cytoneme_census_processes.csv.gz", dtype={"id": str})
```

Cytonemes: `n_np >= 5 & length_um >= 1.75 & r_eq_um >= 0.2`.

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. 26,006 processes.
