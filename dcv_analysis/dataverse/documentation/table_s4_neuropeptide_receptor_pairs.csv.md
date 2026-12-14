---
filename: table_s4_neuropeptide_receptor_pairs.csv
size_bytes: 37309
size_human: 37.3 KB
md5: 3cfe1c4c19702dc2c2750e5302647d9b
nrows: 64
ncols: 25
content_type: text/csv
id_columns: null
description: 'Table S4. Neuropeptide genes, mature peptides and receptors, one row per neuropeptide to
  receptor pair across 52 genes, with PMIDs and DOIs. Related to Figure S7. Methods, "Expression by cell
  type and co-expression". Producer: R/process/build_supplemental_data.R.'
categories:
- Data
directoryLabel: dcv_data/derived/supplemental_data
restrict: false
tabIngest: false
---

# table_s4_neuropeptide_receptor_pairs.csv

## Purpose

This table lists the neuropeptide genes we studied, their mature peptides and their receptors. It is a reference for reading any neuropeptide result. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/build_supplemental_data.R`. Input: `data/external/Neuropeptide_meta.xlsx` (gene and peptide columns, curated from FlyBase, CC BY 4.0), `data/reference/np_gene_panel.csv`, and `data/derived/supplemental_data/supplemental_data_3_peptide_receptor_pairs.csv` (curated pairs).

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `gene` | text | Neuropeptide gene symbol. |  |
| `name` | text | Gene name. |  |
| `other_names` | text | Other names. |  |
| `annotation_id` | text | FlyBase annotation id (CG number). |  |
| `cytology` | text | Cytological location. |  |
| `scaffold` | text | Chromosome arm. |  |
| `mature_peptide_sequence` | text | Mature peptide sequence. |  |
| `molecular_mass_da` | double | Molecular mass. | Da |
| `receptor_annotation_ids` | text | Annotation ids of receptors. |  |
| `vertebrate_ortholog` | text | Vertebrate ortholog. |  |
| `ortholog_abbreviation` | text | Its abbreviation. |  |
| `family` | text | Peptide family. |  |
| `is_neuropeptide` | text | `yes` if the gene encodes a neuropeptide, `no` otherwise (amn, spab); from Meet Zandawala's table. |  |
| `expressed_in_brain` | text | Whether expressed in the brain, as written in the source table (for example `yes`, `unclear`, `no (VNC)`). |  |
| `coexpressed_with_other_peptide` | text | Whether coexpressed with another neuropeptide. |  |
| `in_transcriptomic_panel` | boolean | TRUE if the gene is in our transcriptomic gene panel. | logical |
| `receptor` | text | Receptor gene of this pair. Empty if none is known. |  |
| `receptor_status` | text | `established`, `contested` or `no known receptor`. |  |
| `receptor_confidence` | text | `high`, `medium` or `low`. |  |
| `receptor_evidence` | text | Type of evidence for the pair. |  |
| `receptor_citation` | text | Short citation. |  |
| `receptor_pmid` | text | PubMed ids. |  |
| `receptor_doi` | text | DOIs. |  |
| `receptor_reference` | text | Full references. |  |
| `receptor_comment` | text | Curator comment. |  |

## Usage

```r
x <- readr::read_csv("table_s4_neuropeptide_receptor_pairs.csv")
```

```python
import pandas as pd
x = pd.read_csv("table_s4_neuropeptide_receptor_pairs.csv")
```

## Related files

- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.0, Zenodo doi:10.5281/zenodo.24693672): the literature annotation of neuropeptide expression. Not deposited here. It records which cell types express each neuropeptide. This table describes the genes.
- `table_s3_cell_type_census.csv`: neuropeptides per cell type.

## Notes

- 64 rows, 52 genes. A gene with several receptors has several rows; its gene columns repeat.
- A gene with no known receptor has one row with `receptor` empty.
- `receptor_status`: 51 established, 6 contested, 7 no known receptor.
- `receptor_pmid` and `receptor_doi` are semicolon-separated.
