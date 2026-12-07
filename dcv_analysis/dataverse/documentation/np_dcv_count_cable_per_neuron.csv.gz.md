---
filename: np_dcv_count_cable_per_neuron.csv.gz
size_bytes: 4735859
size_human: 4.7 MB
md5: 0a194334577cbcac8eef48d401d147cb
nrows: 280568
ncols: 6
content_type: application/gzip
id_columns: id
description: 'Per neuron, BANC and FAFB: whole-cell NP-DCV count and skeleton cable length (um), the inputs
  to NP-DCVs per um of cable. Serves Figure 3. Producer: O2 cluster script np_count_cable_per_neuron.py.
  id is the root id (BANC v888, FAFB v783), as text.'
categories:
- Data
directoryLabel: dcv_data/derived/compartments
restrict: false
tabIngest: false
---

# np_dcv_count_cable_per_neuron.csv.gz

## Purpose

NP-DCV count and skeleton cable length for every neuron with cable, in both connectomes. NP-DCVs per um of cable is `n_np / cable_um`. Neurons with zero NP-DCVs are kept.

## Provenance

Producer `O2 cluster script np_count_cable_per_neuron.py`, final run of 2026-12-04. NP-DCVs are `is_np` of the triage call tables. Cable comes from the split skeletons of the final run.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `dataset` | text |  | `BANC` or `FAFB`. |
| `id` | text | id | Neuron id: BANC v888 root or FAFB v783 root. |
| `n_np` | integer | DCVs | Whole-cell NP-DCVs. |
| `cable_um` | number | um | Skeleton cable length. |
| `complete` | logical |  | TRUE when every DCV of the neuron has a call. TRUE in every row. |
| `cable_source` | text |  | Which cable table the row used: `rerun` (the cable of the final skeleton tree) in all but 5 FAFB rows, which use the cable table tracked in the code repository (`committed`). |

## Usage

```r
library(readr)
x <- read_csv("np_dcv_count_cable_per_neuron.csv.gz", col_types = cols(id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("np_dcv_count_cable_per_neuron.csv.gz", dtype={"id": str})
```

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. FAFB ids are FlyWire v783 root ids (`root_783`). BANC 153,712 rows, FAFB 126,856. Do not compare densities per um between connectomes: the skeletons differ in how fine a branch they trace.
