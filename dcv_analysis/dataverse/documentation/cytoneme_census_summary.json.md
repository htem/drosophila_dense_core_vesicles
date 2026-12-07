---
filename: cytoneme_census_summary.json
size_bytes: 2017
size_human: 2.0 KB
md5: 2dfff6e0d8d6fd227baa99280271a624
nrows: null
ncols: null
content_type: application/json
id_columns: null
description: 'Summary of the cytoneme census in both connectomes: cohort sizes, shares of DCV-rich and
  reference neurons with a cytoneme (with intervals), and agreement between connectomes by cell type.
  Serves Figure 3 and Figure S9. Producer: python/cytonemes/cytoneme_census_summary.py.'
categories:
- Data
directoryLabel: dcv_data/derived/cytoneme_census
restrict: false
tabIngest: false
---

# cytoneme_census_summary.json

## Purpose

A cytoneme is a cell body process that carries NP-DCVs. The cuts are in `cytoneme_definition.csv`: at least 5 NP-DCVs on a process at least 1.75 um long with an equivalent radius of at least 0.2 um. This file holds the pooled census results for both connectomes.

## Provenance

Producer `python/cytonemes/cytoneme_census_summary.py`.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `<dataset>.min_np, robust_np, min_length_um, min_radius_um` | number | DCVs or um | The cuts applied. |
| `<dataset>.status, n_ok, n_types_measured` | integer | neurons, types | Cohort size and outcome. |
| `<dataset>.rich_share, ref_share` | 3 numbers | share | Share of DCV-rich and of reference neurons with a cytoneme: estimate, lower and upper Wilson 95% bound. |
| `<dataset>.rich_share_robust, ref_share_robust` | 3 numbers | share | The same at the stricter cut of 10 NP-DCVs. |
| `<dataset>.rich_any_proc, ref_any_proc` | number | share | Share of neurons with any cell body process. |
| `<dataset>.proc_len_median_um` | number | um | Median process length. |
| `fafb_banc.rho, p, n_types` | number |  | Spearman correlation of the cell type shares between connectomes, over cell types measured in both; `rho_w` weighted by neuron number; `_ge4` for cell types with at least 4 neurons. |

## Usage

```python
import json
x = json.load(open("cytoneme_census_summary.json"))
```

## Notes and limits

Datasets are keyed `fafb` and `banc`. Values per connectome are given separately and are not a comparison of the connectomes.
