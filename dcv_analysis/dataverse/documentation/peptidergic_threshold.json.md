---
filename: peptidergic_threshold.json
size_bytes: 971
size_human: 971 B
md5: 7da05976f8b7baf476f5055a6540ba2a
nrows: null
ncols: null
content_type: application/json
id_columns: null
description: 'The cell body DCV-rich cuts as JSON, readable without R (FAFB 0.006439 on soma_np_dcv_density,
  BANC 0.007137 on banc_soma_np_dcv_density). Serves Figure 2 and Methods, "The DCV-rich threshold". Producer:
  R/process/compute_threshold.R.'
categories:
- Data
directoryLabel: dcv_detections/thresholds
restrict: false
tabIngest: false
---

# peptidergic_threshold.json

## Purpose

This small file gives the two numbers that define a DCV-rich cell type. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/compute_threshold.R`, which also writes `peptidergic_threshold.rds`.

## Schema

| key | meaning |
|---|---|
| `fafb` | FAFB soma DCV-rich cut on `soma_np_dcv_density` (0.006439). |
| `banc` | BANC soma DCV-rich cut on `banc_soma_np_dcv_density` (0.007137). |
| `density_metric` | The density the cuts apply to (`soma_np_dcv_density`): soma DCV density times the neuron's share of sampled whole-cell DCVs called NP. |
| `all_dcv_fafb, all_dcv_banc` | The same fit on the all-DCV soma density (FAFB 0.006716, BANC 0.009476); the full all-DCV derivation is under `all_dcv` in `peptidergic_threshold.rds`. |
| `fafb_youden_check` | FAFB Youden maximum, for comparison. |
| `calibration_reference` | Connectome the FAFB cut is calibrated to. |
| `banc_youden_audit` | BANC Youden maximum, for comparison. |
| `banc_specmatched_audit` | Alternative BANC cut, for comparison. Not used. |
| `banc_concordance_kappa` | Cohen's kappa of FAFB and BANC calls over matched types. |
| `banc_calibration` | `CNS-wide`: brain and nerve cord together. |
| `source` | Producer script. |
| `soma_dcv_score` | Soma score file and column the NP-DCV density is built from. |
| `soma_md5_banc` | md5 of the BANC score file. |
| `soma_md5_fafb` | md5 of the FAFB score file. |
| `soma_file_banc` | Path of that file on our cluster. |
| `soma_file_fafb` | Path of that file on our cluster. |
| `np_carveout` | FALSE: no detections are removed before the fit; the NP weighting is in the density itself. |
| `np_share_md5_banc, np_share_md5_fafb` | md5 of the per-neuron NP-share tables used to build the NP-DCV density. |

## Usage

```r
jsonlite::fromJSON("peptidergic_threshold.json")$banc
```

```python
import json
json.load(open("peptidergic_threshold.json"))["banc"]
```

## Related files

- `peptidergic_threshold.rds`: the full derivation.
- `table_s3_cell_type_census.csv`: the calls per cell type.

## Notes

- The cuts apply to the median soma NP-DCV density of a cell type, not to a neuron.
- `soma_file_*` hold paths on our cluster. Use `soma_md5_*`.
