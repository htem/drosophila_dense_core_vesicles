---
filename: peptidergic_threshold.rds
size_bytes: 853619
size_human: 853.6 KB
md5: 68372edaef932d38442a06e08a1aff8b
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Cell body DCV-rich cut per connectome, with its derivation (R list). A cell type is DCV-rich
  if its median cell body NP-DCV density exceeds the cut. Serves Figure 2 and Methods, "The DCV-rich threshold".
  Producer: R/process/compute_threshold.R.'
categories:
- Data
directoryLabel: dcv_detections/thresholds
restrict: false
tabIngest: false
---

# peptidergic_threshold.rds

## Purpose

This object holds the two numbers that define a DCV-rich cell type, and the statistics behind them. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/compute_threshold.R`. Input: `banc_888_soma_dcv_density_scores_v2.parquet`, `fafb_783_soma_dcv_density_scores_reannot_v2.parquet`, and `drosophila_neuropeptides` protein-level annotations, Kenyon cells excluded. The density fitted is the soma NP-DCV density: a neuron's soma DCV density times the share of its sampled whole-cell DCVs called NP (soma-compartment share when at least 10 soma DCVs were sampled, otherwise whole-neuron). BANC: most inclusive cut with Youden J within one bootstrap standard error of the maximum. FAFB: the cut that best reproduces the BANC call by Cohen's kappa over matched types.

## Schema

An R list of 69 elements.

| element | meaning |
|---|---|
| `threshold` | FAFB soma DCV-rich cut on `soma_np_dcv_density` (0.006439). |
| `banc_threshold` | BANC soma DCV-rich cut on `banc_soma_np_dcv_density` (0.007137). |
| `density_col_fafb, density_col_banc, density_metric` | The density column each cut applies to, and how that density is computed, as text. |
| `log2_threshold, banc_log2_threshold` | The same cuts in log2. |
| `method, banc_cut_rule, calibration_reference, banc_calibration` | How the cuts were set, as text. |
| `banc_threshold_youden, fafb_threshold_youden` | Youden maxima, for comparison. |
| `banc_plateau_jmax, banc_plateau_se, banc_plateau_sens, banc_plateau_spec` | Youden J at its maximum, its bootstrap standard error, and sensitivity and specificity at the cut. |
| `banc_plateau_boot_rich_pct_lo, banc_plateau_boot_rich_pct_hi` | Bootstrap interval of the percent of DCV-rich BANC types (12.1, 23.8). |
| `banc_rich_pct_at_cut, fafb_rich_pct_at_cut, banc_youden_rich_pct, fafb_youden_rich_pct` | Percent of cell types DCV-rich at each cut. |
| `fafb_concordance_*, banc_concordance_*` | Agreement between the connectomes over matched types (kappa, agreement, sensitivity, specificity, `banc_concordance_n_shared` = 7,233). |
| `banc_auc, fafb_auc, banc_cv_auc, fafb_cv_auc, banc_cv_auc_sd, fafb_cv_auc_sd, banc_cv_sens, fafb_cv_sens, banc_sens, fafb_sens` | Separation of known peptidergic types from the rest. |
| `banc_n_pos_types, banc_n_pos_types_all, fafb_n_pos_types` | Cell types with protein-level evidence (BANC 72, FAFB 61). |
| `banc_brainonly_*, banc_n_heldout_pos, banc_heldout_recall` | The same fit on brain types only, and recall of the nerve-cord types held out. |
| `banc_threshold_specmatched_audit, banc_threshold_concordance_oldrule_audit, banc_matched_sens, banc_matched_target_spec` | Alternative cuts, for comparison. Not used. |
| `cross_dataset_celltype_spearman, cross_dataset_celltype_n` | Spearman of cell-type medians between connectomes (0.78, 7,233 types). |
| `celltypes_fafb, celltypes_banc` | Per cell type: median soma NP-DCV density (`med`), protein-level peptidergic (`is_pep`), neurons (`n`) and the call (`rich`). |
| `all_dcv` | The same fit on the all-DCV soma density (`soma_dcv_density`, `banc_soma_dcv_density`), as a list with the same elements; its cuts are FAFB 0.006716 and BANC 0.009476. |
| `all_dcv_threshold_fafb, all_dcv_threshold_banc` | Those two all-DCV cuts. |
| `call_changes_fafb, call_changes_banc` | Per cell type, the call and median under both densities (`med_np`, `rich_np`, `med_all`, `rich_all`) and how the call differs (`change`). |
| `all_dcv_comparison_fafb, all_dcv_comparison_banc` | Counts of DCV-rich types under both densities (`stay`, `leave`, `join`, `n_rich_np`, `n_rich_all`), their Jaccard index, and the percent of changed types near the cut. |
| `soma_md5, soma_file` | The soma score files fitted on, as md5 and path. The md5 identifies the deposited files. |
| `np_share_md5` | md5 of the per-neuron NP-share tables used to build the NP-DCV density. |
| `np_carveout` | FALSE: no detections are removed before the fit; the NP weighting is in the density itself. |

## Usage

```r
x <- readRDS("peptidergic_threshold.rds"); c(fafb = x$threshold, banc = x$banc_threshold)
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `peptidergic_threshold.json`: the same cuts, readable without R.
- `table_s3_cell_type_census.csv`: the calls per cell type.
- `cell_dcv_threshold.rds`, `cell_dcv_threshold_banc.rds`: the axonal cuts for sensory types.
- `drosophila_neuropeptides` (github.com/flyconnectome/drosophila_neuropeptides, v1.2.0, Zenodo doi:10.5281/zenodo.24693672): the literature annotation behind the positive set. Not deposited here.

## Notes

- The call is per cell type: the median soma NP-DCV density over a type's neurons, not a per-neuron cut.
- `threshold` is the FAFB cut. The element name does not say so.
- Each connectome has its own cut. The two detectors do not share a scale.
- `soma_file` holds a path on our cluster. Use `soma_md5`.
