---
filename: fafb_783_np_dcv_soma_density.csv.gz
size_bytes: 2177387
size_human: 2.2 MB
md5: f39cffa529211aece4d899e313209143
nrows: 137992
ncols: 7
content_type: application/gzip
id_columns: root_id
description: 'Per FAFB v783 neuron: cell body DCV density, the NP share of its sampled DCVs and their
  product, the cell body NP-DCV density on which the DCV-rich threshold is fitted (Figure 2). Producer:
  O2 cluster script fig2_final/triage/np_soma_density.py. Ids are text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_np_dcv_soma_density.csv.gz

## Purpose

Cell body NP-DCV density for each FAFB v783 neuron, the measure behind the DCV-rich call. DCV-rich is a property of a cell type: the median over its neurons exceeds the cut in `peptidergic_threshold.json`.

## Provenance

Producers `O2 cluster script fig2_final/triage/np_soma_density.py` and `np_soma_density_meta.R`. The cell body density comes from the cell body tables; the NP share comes from the triage network's calls on a sample of each neuron's DCVs.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `root_id` | text | id | Neuron id (FAFB v783 root). |
| `soma_dcv_density` | number | volume fraction | Cell body DCV density: DCV volume over cell body volume. Empty where the neuron has no scored cell body in the volume (afferent neurons; FAFB ascending neurons). |
| `np_share` | number | share, 0 to 1 | NP-called DCVs over called DCVs among the neuron's sampled DCVs (at most 256 per neuron). |
| `np_share_source` | text |  | `soma` when at least 10 sampled DCVs lie in the cell body and the share is taken there; `whole` when the share is over the whole neuron. |
| `np_share_scorer` | text |  | `oof` for neurons of cell types used to train the triage network, scored by a network that held that cell type out; `all` otherwise. |
| `n_sampled` | integer | DCVs | Sampled DCVs behind `np_share`. |
| `soma_np_dcv_density` | number | volume fraction | `soma_dcv_density` x `np_share`. The DCV-rich threshold is fitted on the cell type median of this value. |

## Usage

```r
library(readr)
x <- read_csv("fafb_783_np_dcv_soma_density.csv.gz", col_types = cols(root_id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("fafb_783_np_dcv_soma_density.csv.gz", dtype={"root_id": str})
```

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. FAFB ids are FlyWire v783 root ids (`root_783`). The same three NP columns appear in Tables S1 and S2 as `soma_np_share`, `soma_np_share_source` and `soma_np_dcv_density`. The share comes from a sample of at most 256 DCVs per neuron, so it differs slightly from the share over every DCV in `fafb_783_np_dcv_per_neuron.csv.gz`.
