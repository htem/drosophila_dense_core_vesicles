---
filename: cytoneme_definition.csv
size_bytes: 1275
size_human: 1.3 KB
md5: b61042cfeadbee08e23cb8228483a863
nrows: 4
ncols: 3
content_type: text/csv
id_columns: null
description: 'The rule that makes a cell body process a cytoneme: at least 5 NP-DCVs, length at least
  1.75 um, equivalent radius at least 0.2 um; and the stricter cut of 10 NP-DCVs. Apply it to the process
  tables. Serves Figure 3 and Figure S9.'
categories:
- Data
directoryLabel: dcv_data/derived/cytoneme_census
restrict: false
tabIngest: false
---

# cytoneme_definition.csv

## Purpose

A cytoneme is a cell body process that carries NP-DCVs. The cuts are in `cytoneme_definition.csv`: at least 5 NP-DCVs on a process at least 1.75 um long with an equivalent radius of at least 0.2 um. This table is the one place the cuts are set.

## Provenance

Written by hand. The length and radius cuts are the tightest that keep every process of the known cytoneme-bearing cell types (s-LNv, DNc01, DNc02).

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `key` | text |  | `min_np`, `robust_np`, `min_length_um`, `min_radius_um`. |
| `value` | number | DCVs or um | The cut. |
| `note` | text |  | What the cut does and which scripts read it. |

## Usage

```r
x <- read.csv("cytoneme_definition.csv")
```

```python
import pandas as pd
x = pd.read_csv("cytoneme_definition.csv")
```

## Notes and limits

The `note` column names scripts of the code repository. `robust_np` (10) is the stricter cut reported as a robustness line in the Methods.
