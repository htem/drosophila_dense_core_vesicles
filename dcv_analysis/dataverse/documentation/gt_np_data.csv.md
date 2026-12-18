---
filename: gt_np_data.csv
size_bytes: 45787
size_human: 45.8 KB
md5: 634af9d8162fad8ab5a6d7858a5eb36b
nrows: null
ncols: null
content_type: text/csv
id_columns: null
description: Neuropeptide ground truth per cell type (the repository's main table), unzipped for direct
  use.
categories:
- Data
directoryLabel: drosophila_neuropeptides
restrict: false
tabIngest: false
---

# gt_np_data.csv

## Purpose

This table lists, for each cell type and study, which neuropeptides the literature reports the cell type to express. It is the neuropeptide ground truth the paper validates DCV density against. Terms are defined in the glossary in `README.md`.

## Provenance

- Producer: `R/organise_np_data.R` in github.com/flyconnectome/drosophila_neuropeptides, at commit `52dae5dc5f9e58e748d4ef59edf3e04ecad92443` (11 November 2026). The script pools curated calls from the studies under `gt_sources/` and removes withdrawn calls listed in `gt_sources/exclusions.csv`. The same commit is archived whole in `drosophila_neuropeptides.zip`.
- This table is the same in release v1.2.0 of that repository (Zenodo, doi:10.5281/zenodo.24693672; all versions doi:10.5281/zenodo.20818143), which adds four commits that do not touch it.
- Ids and vintage: no neuron ids. Cell types are named as in FAFB (brain) or MANC (nerve cord); `inst/extdata/cell_type_cross_matching.csv` in the archive links names across connectomes.
- The paper's analyses read it through `fafb_783_peptide_map.csv` and `banc_888_peptide_map.csv` (`dcv_data/derived/neuropeptide_ground_truth/`), made by `R/process/build_np_labels.R`.

## Schema

266 rows (205 cell types), 45 columns. One row per cell type and study.

| column | type | meaning | units |
|---|---|---|---|
| `species` | text | `adult_drosophila_melanogaster` on every row. |  |
| `region` | text | `central_brain`, `midbrain`, `optic_lobes` or `ventral_nerve_cord`. |  |
| `hemilineage` | text | Hemilineage of the cell type (Ito et al. 2013 names in the brain), or `putative_primary`. `0` when the row gives none. |  |
| `cell_type` | text | Cell type name. |  |
| `neuropeptide_verified_source` | text | The study that reported the expression. |  |
| `neuropeptide_verified_evidence` | text | Method of that study, for example `immuno`, `EASI-FISH`, `scRNA-seq`, `transgenics`. |  |
| `neuropeptide_verified_confidence` | integer | Curator's confidence, 0 to 5. 5: protein expression with cell-type-specific labeling; 4: protein expression with coarser anatomy, or in situ hybridization; 3: transcripts; 2: unreliable match to the EM, bulk RNA sequencing or gross anatomy; 1: knockdown, or a speculative match; 0: an educated guess. | score |
| `neuropeptide` | logical | FALSE for a call whose product is not a neuropeptide (Arc1, 3 rows). Filter on it to keep neuropeptides only. |  |
| `amn`, `arc1`, `asta`, `astc`, `burs`, `capa`, `ccap`, `ccha1`, `ccha2`, `cnma`, `crz`, `dh31`, `dh44`, `dsk`, `eh`, `fmrfa`, `gpb5`, `hug`, `ilp2`, `ilp3`, `ilp5`, `itp`, `lk`, `mip`, `ms`, `natalisin`, `npf`, `nplp1`, `orcokinin`, `pdf`, `proc`, `sifa`, `snpf`, `spab`, `tk`, `trissin` | integer | One column per peptide, named by the lower-case gene symbol of Zandawala et al. 2024: 1 if the study reports it, 0 otherwise. |  |
| `neuropeptides` | integer | -1 for a cell type reported to express no neuropeptide (a negative control, 10 rows); 0 otherwise. |  |

## Usage

```r
x <- readr::read_csv("gt_np_data.csv", col_types = readr::cols(.default = "c"))
dplyr::filter(x, neuropeptide == "TRUE", dh44 == "1")$cell_type
```

```python
import pandas as pd
x = pd.read_csv("gt_np_data.csv", dtype=str)
x.loc[(x.neuropeptide == "TRUE") & (x.dh44 == "1"), "cell_type"]
```

## Notes

- A cell type can have several rows, one per study.
- The table holds literature annotation, not expression measured for this paper.
- The archive's `README.md` and `CITATIONS.md` describe the curation and give the full references.
- License: CC BY 4.0, as in the archive's `LICENSE`.
