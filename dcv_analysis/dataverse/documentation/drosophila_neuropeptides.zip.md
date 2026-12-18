---
filename: drosophila_neuropeptides.zip
size_bytes: 8196009
size_human: 8.2 MB
md5: 9742568f586af74562970df9595f05d9
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'The flyconnectome/drosophila_neuropeptides repository at the commit this paper used: neuropeptide
  ground truth per cell type with sources and citations.'
categories:
- Data
- ' Code'
directoryLabel: drosophila_neuropeptides
restrict: false
tabIngest: false
---

# drosophila_neuropeptides.zip

## Purpose

This archive holds the neuropeptide ground-truth repository at the commit the paper read, so its table can be rebuilt and its sources checked without GitHub. Terms are defined in the glossary in `README.md`.

## Provenance

- Producer: `git archive` of github.com/flyconnectome/drosophila_neuropeptides at commit `52dae5dc5f9e58e748d4ef59edf3e04ecad92443` (11 November 2026), made by the deposit's staging script (`dataverse/stage.py`). The repository is curated by the authors and collaborators.
- Its `gt_np_data.csv` is the same as in release v1.2.0 of the repository (Zenodo, doi:10.5281/zenodo.24693672; all versions doi:10.5281/zenodo.20818143).
- Ids and vintage: no neuron ids.

## Schema

55 entries under `drosophila_neuropeptides/`, 11.7 MB unpacked.

| path | what it is |
|---|---|
| `gt_np_data.csv` | The ground truth per cell type and study. Also deposited unzipped; see `documentation/gt_np_data.csv.md`. |
| `R/organise_np_data.R` | The script that builds `gt_np_data.csv` from `gt_sources/`. |
| `gt_sources/` | Curated inputs by study (`bates_2024/`, `mckim_et_al_2024/`, `reinhard_et_al_2024/`, `wolff_et_al_2024/`, `zandawala_2024/`, `virtual_fly_brain/`), added calls (`extra.csv`), withdrawn calls (`exclusions.csv`) and citations (`citations.csv`, `citations.bib`). |
| `inst/extdata/cell_type_cross_matching.csv` | Cell type names matched across connectomes. |
| `inst/images/` | Two overview figures. |
| `README.md`, `CITATIONS.md` | Curation rules, column definitions, confidence scale and references. |
| `LICENSE` | CC BY 4.0. |
| `.zenodo.json`, `drosophila_neuropeptides.Rproj`, `.gitignore` | Repository files. |

## Usage

```r
unzip("drosophila_neuropeptides.zip")
x <- readr::read_csv("drosophila_neuropeptides/gt_np_data.csv", col_types = readr::cols(.default = "c"))
```

```python
import zipfile, pandas as pd
with zipfile.ZipFile("drosophila_neuropeptides.zip") as z:
    x = pd.read_csv(z.open("drosophila_neuropeptides/gt_np_data.csv"), dtype=str)
```

## Notes

- To rebuild the table: unzip, then run `Rscript R/organise_np_data.R` from `drosophila_neuropeptides/`. The script also reads live cell type annotation (`bancr::franken_meta()`, which needs SeaTable access), so a rebuild today can differ from the archived table.
- Cite the repository by its Zenodo DOI (above) as well as this deposit.
