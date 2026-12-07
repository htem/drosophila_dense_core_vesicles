---
filename: banc_888_cytoneme_census_types.csv
size_bytes: 137207
size_human: 137.2 KB
md5: 8bffb830157a4b5f5a4b338a0f8a68c7
nrows: 1803
ncols: 13
content_type: text/csv
id_columns: cell_type
description: 'Cytoneme census per BANC v888 cell type, after the cuts of cytoneme_definition.csv: neurons
  measured, neurons with a cytoneme, the share and its Wilson 95% interval, and whether the type is DCV-rich.
  Serves Figure 3 and Figure S9. Producer: python/cytonemes/cytoneme_census_summary.py.'
categories:
- Data
directoryLabel: dcv_data/derived/cytoneme_census
restrict: false
tabIngest: false
---

# banc_888_cytoneme_census_types.csv

## Purpose

A cytoneme is a cell body process that carries NP-DCVs. The cuts are in `cytoneme_definition.csv`: at least 5 NP-DCVs on a process at least 1.75 um long with an equivalent radius of at least 0.2 um. This table gives, for each BANC v888 cell type in the census, the share of its neurons with a cytoneme.

## Provenance

Producer `python/cytonemes/cytoneme_census_summary.py`, from the neuron and process tables with the cuts applied.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `cell_type` | text |  | Cell type. |
| `n` | integer | neurons | Neurons measured. |
| `n_pos` | integer | neurons | Neurons with at least one cytoneme. |
| `n_any` | integer | neurons | Neurons with at least one cell body process. |
| `med_proc` | number | processes | Median processes per neuron. |
| `med_proc_np` | number | processes | Median cytonemes per neuron. |
| `med_np_on_proc` | number | DCVs | Median NP-DCVs on processes. |
| `mean_proc` | number | processes | Mean processes per neuron. |
| `rich` | logical |  | TRUE when the cell type is DCV-rich. |
| `share` | number | share, 0 to 1 | `n_pos / n`. |
| `lo` | number | share | Lower Wilson 95% bound. |
| `hi` | number | share | Upper Wilson 95% bound. |
| `dataset` | text |  | `banc`. |

## Usage

```r
x <- read.csv("banc_888_cytoneme_census_types.csv")
```

```python
import pandas as pd
x = pd.read_csv("banc_888_cytoneme_census_types.csv")
```

## Notes and limits

`n_pos` counts neurons with a process that passes every cut of `cytoneme_definition.csv` (at least 5 NP-DCVs, length at least 1.75 um, equivalent radius at least 0.2 um). The summary json beside it records both cuts. Cell types with few neurons have wide intervals.
