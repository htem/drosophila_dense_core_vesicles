---
filename: banc_888_np_dcv_per_neuron.csv.gz
size_bytes: 4364724
size_human: 4.4 MB
md5: f539f0ca822dbd2511114f357a016942
nrows: 189740
ncols: 10
content_type: application/gzip
id_columns: root_id
description: 'Per BANC v888 neuron: whole-cell DCV and NP-DCV counts and summed areas, cell body counts,
  and the dense core test, on the triage NP-DCV call. Producer: O2 cluster script supplemental_data_np_counts.py.
  root_id is text.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_np_dcv_per_neuron.csv.gz

## Purpose

Whole-cell DCV and NP-DCV counts for every BANC v888 neuron with at least one detection. Use it for the number of NP-DCVs in a neuron. Tables S1 and S2 carry the per-neuron densities and the cell body NP share, and take `dcv_count` and `dcv_voxels` from this table.

## Provenance

Producer `O2 cluster script supplemental_data_np_counts.py`, final run. Detections: one row per DCV of the whole-cell export. NP-DCVs: `is_np` of `banc_888_cell_dcv_triage_call.parquet`. Cell body counts use the DCV's compartment label `soma` in `banc_888_cell_dcv_compartments.parquet`.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `root_id` | text | id | Neuron id (BANC v888 root). |
| `dcv_count` | integer | DCVs | Whole-cell DCVs of the neuron. |
| `dcv_voxels` | number | 8 nm-equivalent pixels | Sum of `area` over all sections of the neuron's DCVs. Volume in nm^3 = value x 8 x 8 x 45. |
| `np_dcv_count` | integer | DCVs | Whole-cell NP-DCVs (triage call). |
| `np_dcv_voxels` | number | 8 nm-equivalent pixels | As `dcv_voxels`, for NP-DCVs. |
| `whole_cell_soma_dcv_count` | integer | DCVs | Whole-cell DCVs with the label `soma` in `banc_888_cell_dcv_compartments.parquet`: nearest skeleton node within 5 um of the root, along the skeleton. Not the cell body DCV count of Tables S1 and S2 (every detection inside the cell body mask), and not the cell body count of Figure 3 (`banc_888_compartment_measures.csv.gz`, which also takes DCVs within 10 um of the root in a straight line). |
| `np_soma_dcv_count` | integer | DCVs | NP-DCVs with the same label. |
| `np_soma_dcv_voxels` | number | 8 nm-equivalent pixels | As `dcv_voxels`, for NP-DCVs labeled cell body. |
| `n_core` | integer | DCVs | DCVs with the dense core measurement on their widest section. |
| `n_core_darker` | integer | DCVs | Of those, DCVs whose core is darker than its ring (`core_ring_ratio` below 1). |

## Usage

```r
library(readr)
x <- read_csv("banc_888_np_dcv_per_neuron.csv.gz", col_types = cols(root_id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_np_dcv_per_neuron.csv.gz", dtype={"root_id": str})
```

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. 189,740 rows; some are not in the neuron tables (unannotated segments) and are left out of Tables S1 and S2. Counts are detections attributed to the neuron's own segment, so whole-cell counts are a lower bound.
