---
filename: fafb_783_verified_annotations.csv
size_bytes: 7102850
size_human: 7.1 MB
md5: 2fb272cc48747f0d36c0de5d40bc0a52
nrows: 88496
ncols: 4
content_type: text/csv
id_columns: fafb_783_id
description: 'FAFB literature annotations of transmitters and neuropeptides with citations: 88,496 neurons
  carry a transmitter, 7,849 a neuropeptide. Read by the FAFB loader for every panel that shows a known
  transmitter or neuropeptide. Extracted by R/startup/fafb_load_meta.R; no script re-creates it.'
categories:
- Data
directoryLabel: dcv_data/derived/annotations
restrict: false
tabIngest: false
---

# fafb_783_verified_annotations.csv

## Purpose

This table holds transmitter and neuropeptide calls from the literature, per FAFB neuron, with citations. Terms are defined in the glossary in `README.md`.

## Provenance

Extracted once from the FAFB neuron metadata and kept as a file. `R/startup/fafb_load_meta.R` and `python/vignettes/vignette_circuit_tables.py` read it. No script re-creates it, and no other copy holds these columns.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `fafb_783_id` | text (id) | FAFB v783 neuron id. | id |
| `neuropeptide_verified` | text | Neuropeptides reported for the neuron, from the literature. Empty for most. |  |
| `neurotransmitter_verified` | text | Transmitters reported, from the literature. |  |
| `neurotransmitter_verified_source` | text | Citations with evidence in parentheses. |  |

## Usage

```r
x <- readr::read_csv("fafb_783_verified_annotations.csv", col_types = readr::cols(fafb_783_id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("fafb_783_verified_annotations.csv", dtype={"fafb_783_id": str})
```

## Related files

- `fafb_783_peptide_map.csv`: neuropeptides per cell type, the form the paper uses for ground truth.
- `drosophila_neuropeptides` (https://github.com/flyconnectome/drosophila_neuropeptides, v1.2.1, Zenodo doi:10.5281/zenodo.25422080): the literature annotation. Not deposited here.

## Notes

- 88,496 rows.
- Per neuron, propagated from cell types.
- Read ids as text (README, "Identifiers").
