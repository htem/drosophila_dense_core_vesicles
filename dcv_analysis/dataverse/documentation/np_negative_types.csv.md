---
filename: np_negative_types.csv
size_bytes: 162
size_human: 162 B
md5: 2f9f13e63e5240de776c9974e646c04e
nrows: 2
ncols: 4
content_type: text/csv
id_columns: cell_type
description: 'Cell types with no expressed neuropeptide in type-level scRNA-seq (C3, Dm2), from the literature
  annotation drosophila_neuropeptides (github.com/flyconnectome/drosophila_neuropeptides; v1.2.1, Zenodo
  doi:10.5281/zenodo.25422080). The negative control on the known-neuropeptide plots of Figure 2. Producer:
  R/process/build_np_labels.R.'
categories:
- Data
directoryLabel: dcv_data/derived/neuropeptide_ground_truth
restrict: false
tabIngest: false
---

# np_negative_types.csv

## Purpose

This table names the cell types drawn as negatives beside the known neuropeptidergic types. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/build_np_labels.R`: types with `neuropeptides == -1` in `gt_np_data.csv` of `drosophila_neuropeptides`, type-level scRNA-seq only.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `cell_type` | text | Cell type. |  |
| `region` | text | Region. |  |
| `evidence` | text | `scRNA-seq`. |  |
| `sources` | text | Citations. |  |

## Usage

```r
x <- readr::read_csv("np_negative_types.csv")
```

```python
import pandas as pd
x = pd.read_csv("np_negative_types.csv")
```

## Related files

- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.1, Zenodo doi:10.5281/zenodo.25422080): the literature annotation of neuropeptide expression. Not deposited here.
- `banc_888_peptide_map.csv`, `fafb_783_peptide_map.csv`: the positives.

## Notes

- 2 rows: C3 and Dm2.
- They did not set the DCV-rich cut.
