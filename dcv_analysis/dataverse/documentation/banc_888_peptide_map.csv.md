---
filename: banc_888_peptide_map.csv
size_bytes: 16905
size_human: 16.9 KB
md5: bf2790862e5d277a6423fd38446799fa
nrows: 170
ncols: 10
content_type: text/csv
id_columns: cell_type
description: 'Neuropeptide ground truth as applied to BANC cell types, 169 types, from the literature
  annotation drosophila_neuropeptides (github.com/flyconnectome/drosophila_neuropeptides; v1.2.0, Zenodo
  doi:10.5281/zenodo.24693672). Serves Figure 2 and Methods, "Neuropeptide ground truth". Byte-identical
  to fafb_783_peptide_map.csv by design: one map keyed on FAFB cell-type names, which the BANC loader
  joins on fafb_cell_type; it is written under both names so each loader reads its own dataset''s path.
  Producer: R/process/build_np_labels.R.'
categories:
- Data
directoryLabel: dcv_data/derived/neuropeptide_ground_truth
restrict: false
tabIngest: false
---

# banc_888_peptide_map.csv

## Purpose

This table says which neuropeptides the literature reports for each cell type, in the form the BANC analyses read it. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/build_np_labels.R`, from `gt_np_data.csv` in `drosophila_neuropeptides`, which that repository builds with `R/organise_np_data.R`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `cell_type` | text | Cell type, by FAFB name for brain types and MANC name for nerve-cord types. |  |
| `region` | text | `central_brain`, `optic_lobes` or `ventral_nerve_cord`, for example. |  |
| `known_peptides` | text | Neuropeptides reported for the type, lower case. |  |
| `known_peptides_evidence` | text | `protein_expression` or `gene_expression`. Empty if the evidence has no tier. |  |
| `neuropeptide_verified` | text | Same list as `known_peptides`. |  |
| `neuropeptide_verified_source` | text | Citations. |  |
| `neuropeptide_verified_evidence` | text | Evidence method for each source, for example `immuno`, `HCR-FISH`. |  |
| `neuropeptide_verified_confidence` | integer | Curator confidence that the study identified the neuropeptide and the cell type. Higher is more confident. | 1 to 4 (scale 0 to 5) |
| `neuropeptide_verified_evidence_type` | text | `protein` or `gene`. |  |
| `protein_peptides` | text | The neuropeptides with protein-level evidence. These set the DCV-rich cut. |  |

## Usage

```r
x <- readr::read_csv("banc_888_peptide_map.csv")
```

```python
import pandas as pd
x = pd.read_csv("banc_888_peptide_map.csv")
```

## Related files

- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.0, Zenodo doi:10.5281/zenodo.24693672): the literature annotation of neuropeptide expression. Not deposited here. Edit or cite that, not this copy.
- `banc_888_peptide_map.csv`, `fafb_783_peptide_map.csv`: identical files.
- `np_negative_types.csv`: cell types with no neuropeptide.
- `table_s3_cell_type_census.csv`: this annotation beside the DCV calls.

## Notes

- Join to BANC on `fafb_cell_type` for brain types, and BANC `cell_type` for nerve-cord types. BANC's own `cell_type` is not a safe key in the brain.
- The FAFB and BANC files are byte-identical. Only the join differs.
- Evidence: 96 types `protein_expression`, 69 `gene_expression`, 4 with no tier. Only protein-level evidence, Kenyon cells excluded, set the DCV-rich cut.
