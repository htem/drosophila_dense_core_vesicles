---
filename: fafb_783_axonal_dcv_density.csv
size_bytes: 3793972
size_human: 3.8 MB
md5: ea4f4f360e6da716da6df56199273fb5
nrows: null
ncols: null
content_type: text/csv
id_columns: id
description: 'FAFB whole-cell DCV counts and densities in the axon, per neuron, for neurons of DCV-rich
  and DCV-poor types and sensory neurons. Input to the FAFB axonal cut. Serves Figure 5a and Methods,
  "The DCV-rich threshold". Producer: R/process/axonal_dcv_density.R.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_axonal_dcv_density.csv

## Purpose

This table gives axonal DCV density for the FAFB neurons used to set the sensory cut, and for all sensory neurons. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/axonal_dcv_density.R`. Detections from `fafb_783_cell_dcv_reannot_v2.parquet` are assigned to axon or dendrite by nearest node of the split skeleton (label 2 is axon). Volume comes from `fafb_783_meta.feather`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `id` | text (id) | Neuron root id. | id |
| `cell_type` | text | Cell type. |  |
| `grp` | text | Calibration group: `dcv_rich` (neurons of DCV-rich types), `dcv_poor` (clearly DCV-poor types), or `sensory`. |  |
| `n_dcv_total` | integer | Whole-cell DCV detections of the neuron (`is_rep`), all classes. | count |
| `n_dcv_axon` | integer | Detections whose nearest skeleton node is axon. Detections in the soma zone are not counted as axon. | count |
| `axon_um` | double | Axonal cable length: summed edge length over axon nodes. | um |
| `cable_um` | double | Total cable length of the skeleton. | um |
| `axon_vol_frac` | double | Axonal share of the skeleton volume, from frusta over its edges. | fraction |
| `dcv_per_um_axon` | double | `n_dcv_axon` / `axon_um`. | per um |
| `dcv_per_um_cable` | double | `n_dcv_total` / `cable_um`. | per um |
| `volume_nm3` | integer | Neuron volume. | nm3 |
| `axon_um3` | double | `volume_nm3` x `axon_vol_frac` / 1e9. | um3 |
| `dcv_per_um3_axon` | double | `n_dcv_axon` / `axon_um3`. The metric the sensory cut uses. | per um3 |

## Usage

```r
x <- readr::read_csv("fafb_783_axonal_dcv_density.csv", col_types = readr::cols(id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("fafb_783_axonal_dcv_density.csv", dtype={"id": str})
```

## Related files

- `cell_dcv_threshold.rds`: the cut fitted on `dcv_per_um3_axon`.
- `banc_888_axonal_dcv_density.csv`: the BANC table.
- `fafb_783_meta.feather`: neuron identity.

## Notes

- 22,844 neurons, not every neuron: 16,960 sensory, 2,940 `dcv_rich`, 2,944 `dcv_poor`.
- `n_dcv_total` counts all placement classes, with no class filter.
- Read ids as text (README, "Identifiers").
