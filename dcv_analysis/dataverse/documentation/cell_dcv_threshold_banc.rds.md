---
filename: cell_dcv_threshold_banc.rds
size_bytes: 199951
size_human: 200.0 KB
md5: 4ac991c01cbf980444efd8b1e23b4cbc
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Axonal DCV-rich cut for BANC sensory cell types (R list): 29.1 DCVs per um3 of axon, with
  its ROC and the sensory-type calls. Serves Figure 4 and Methods, "The DCV-rich threshold". Producer:
  R/process/cell_dcv_threshold.R.'
categories:
- Data
directoryLabel: dcv_detections/thresholds
restrict: false
tabIngest: false
---

# cell_dcv_threshold_banc.rds

## Purpose

Sensory neurons have no soma in the volume, so they have no soma DCV density. This object holds the axonal cut used instead, and the call for each sensory type. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/cell_dcv_threshold.R`. Input: `banc_888_axonal_dcv_density.csv` and `peptidergic_threshold.rds`. Cut: Youden's J on cell-type medians, soma-DCV-rich types against clearly DCV-poor types.

## Schema

An R list of 19 elements.

| element | meaning |
|---|---|
| `dataset, metric, metric_long` | Connectome and metric: `dcv_per_um3_axon`, axonal whole-cell detections per um3 of axon. |
| `threshold` | The axonal cut (28 per um3). |
| `method` | How it was fit, as text. |
| `auc, tpr, fpr, roc_df` | Performance at the cut (AUC 0.893) and the ROC curve. |
| `n_pos_types, n_neg_types` | Calibration types (1507 soma-DCV-rich, 4639 clearly DCV-poor). |
| `alt` | The same fit on the per-um alternative `dcv_per_um_axon`. |
| `sensory_types` | One row per sensory type (337): `cell_type`, `f` (median `dcv_per_um3_axon`), `n` (neurons), `dcv_rich` (the call). |
| `sensory_ids, dropped_sensory_ids` | Neurons in the sensory set, and sensory neurons left out. |
| `n_sensory_types, n_sensory_rich` | 337 types, 35 DCV-rich. |
| `cell_dcv_model, fitted_at` | Model tag and fit time. |

## Usage

```r
x <- readRDS("cell_dcv_threshold_banc.rds"); x$threshold; head(x$sensory_types)
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `banc_888_axonal_dcv_density.csv`: the input table.
- `peptidergic_threshold.rds`: the soma cuts.

## Notes

- The metric is per unit axonal volume, not per unit cable.
- The detections are all placement classes, with no class filter and no NP-DCV call.
- `sensory_ids` are text.
