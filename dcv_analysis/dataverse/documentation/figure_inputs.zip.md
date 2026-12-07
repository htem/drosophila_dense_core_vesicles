---
filename: figure_inputs.zip
size_bytes: 649612577
size_human: 649.6 MB
md5: bb2d980d3caf9a5a714db988ddd91b96
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Tables behind the figures: the derived tables and small inputs the figure code and R/text/numbers.R
  read, about 920 files and 0.65 GB. Unzip at the root of the code repository, dcv_analysis/; every path
  starts data/.'
categories:
- Data
directoryLabel: dcv_data/derived/figure_inputs
restrict: false
tabIngest: false
---

# figure_inputs.zip

## Purpose

This archive lets a reader redraw the figures with the code repository, without rerunning the slow analyses. Terms are defined in the glossary in `README.md`.

## Provenance

Written by the scripts of the code repository. A table's readers and writers can be found by searching the code for its file name.

## Schema

A zip, about 0.85 GB, of many CSV, parquet, JSON and NPZ files, with every path starting `data/`. File names keep their code prefixes: `data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv`, `supplemental_data_2_cluster_membership.csv` and `supplemental_data_3_peptide_receptor_pairs.csv` hold or feed Table S3, 4 and 5.

## Usage

```r
# from the root of the code repository, dcv_analysis/
unzip("figure_inputs.zip", exdir = ".")
```

```python
# from the root of the code repository, dcv_analysis/
import zipfile
zipfile.ZipFile("figure_inputs.zip").extractall(".")
```

## Related files

- The code repository: `build_paper.sh` runs the figure code.
- `reproducibility/`: inputs too large for this zip.
- `supplemental_data/`: not repeated in this zip.

## Notes

- No single-cell tables: fetch the atlases with `python/fetch/fetch_single_cell_atlases.py`.
- No third-party tables. One figure input must be fetched: the FlyWire Codex visual-column assignment (codex.flywire.ai, Downloads), saved as `data/fafb/column_assignment.csv.gz`.
- Full mitochondrion tables are not deposited. Per-neuron summaries used in figures are in this zip.
- Read ids as text in every table.
