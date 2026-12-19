---
filename: table_s3_cell_type_census.csv
size_bytes: 471141
size_human: 471.1 KB
md5: dac3a1a1361cb6e9bb7ba78453c79cda
nrows: 2600
ncols: 18
content_type: text/csv
id_columns: cell_type
description: 'Table S3. Census of cell types, matched across connectomes on FAFB cell type names: neuron
  count, median cell body DCV density, percentile and DCV-rich call in FAFB and BANC, with known neuropeptides
  and citations. Related to Figure 2. Methods, "The DCV-rich threshold". Producer: R/process/discovery_table.R,
  copied by R/process/build_supplemental_data.R.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# table_s3_cell_type_census.csv

## Purpose

This table says which cell types are DCV-rich in each connectome, and which have a reported neuropeptide. A cell type is DCV-rich if the median soma NP-DCV density of its neurons (soma DCV density times the share of its soma DCVs the triage network calls neuropeptidergic) exceeds its connectome's cut. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/discovery_table.R` (`data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv`); `R/process/build_supplemental_data.R` copies it, leaving out 44 BANC groups named only by BANC's provisional `auto:` FAFB guesses. Input: `table_s1_banc_888_neuron_dcv.csv` and `_2.csv` soma scores, `peptidergic_threshold.rds`, and `drosophila_neuropeptides`. BANC joins on `fafb_cell_type`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `cell_type` | text | Cell type, by FAFB name where one exists, otherwise by BANC name. |  |
| `tier` | text | `known`: has a literature neuropeptide. `high`: no literature neuropeptide, DCV-rich in both connectomes. `banc_vnc`: no literature neuropeptide, DCV-rich in BANC, nerve-cord type. `single`: no literature neuropeptide, DCV-rich in one connectome where both apply. |  |
| `super_class` | text | Super class. |  |
| `banc_region` | text | Most common BANC region of the type. |  |
| `known_peptides` | text | Neuropeptides reported for the type. |  |
| `peptide_citation` | text | Sources for those neuropeptides. |  |
| `peptide_evidence` | text | Evidence for those neuropeptides, as written in the annotation. |  |
| `peptide_confidence` | double | Confidence in the annotation (`neuropeptide_verified_confidence`). Higher is more confident. | 1 to 4 (scale 0 to 5) |
| `fafb_n` | double | FAFB neurons with a soma score. | count |
| `fafb_med` | double | Median soma NP-DCV density in FAFB. | fraction |
| `fafb_med_all_dcv` | double | Median soma DCV density in FAFB, counting all soma DCVs, over the same neurons. Descriptive; the DCV-rich call uses `fafb_med`. | fraction |
| `fafb_pct` | double | Percentile of `fafb_med` among FAFB cell-type medians. | percent |
| `fafb_rich` | boolean | TRUE if `fafb_med` exceeds the FAFB cut on soma NP-DCV density (0.006439). | logical |
| `banc_n` | double | BANC neurons with a soma score. | count |
| `banc_med` | double | Median soma NP-DCV density in BANC. | fraction |
| `banc_med_all_dcv` | double | Median soma DCV density in BANC, counting all soma DCVs, over the same neurons. Descriptive; the DCV-rich call uses `banc_med`. | fraction |
| `banc_pct` | double | Percentile of `banc_med` among BANC cell-type medians. | percent |
| `banc_rich` | boolean | TRUE if `banc_med` exceeds the BANC cut on soma NP-DCV density (0.007137). | logical |

## Usage

```r
x <- readr::read_csv("table_s3_cell_type_census.csv")
```

```python
import pandas as pd
x = pd.read_csv("table_s3_cell_type_census.csv")
```

## Related files

- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.1, Zenodo doi:10.5281/zenodo.25422080): the literature annotation of neuropeptide expression. Not deposited here. It is the more authoritative resource for the neuropeptide columns.
- `peptidergic_threshold.json`: the two cuts.
- `banc_888_peptide_map.csv`, `fafb_783_peptide_map.csv`: the annotation as applied to each connectome.
- `table_s1_banc_888_neuron_dcv.csv`, `table_s2_fafb_783_neuron_dcv.csv`: per-neuron values.

## Notes

- 2,600 rows: types that are DCV-rich in either connectome or have a known neuropeptide. It is not every cell type.
- `tier` counts: 151 `known`, 949 `high`, 456 `banc_vnc`, 1,044 `single`. `fafb_rich` is TRUE on 1,748 rows and `banc_rich` on 1,814.
- A `known` type can fall below the cut. Check `fafb_rich` and `banc_rich`.
- `fafb_rich` and `banc_rich` are soma calls. A type with no soma score reads FALSE, so sensory types are FALSE here. Their axonal calls are in `sensory_types` of `cell_dcv_threshold.rds` (FAFB) and `cell_dcv_threshold_banc.rds` (BANC).
- Types absent from a connectome have empty columns for it, and `_rich` FALSE. FAFB has no nerve cord.
- Connectivity types are not pooled here. A name ending in `_` plus one lower-case letter is a within-type split by wiring.
