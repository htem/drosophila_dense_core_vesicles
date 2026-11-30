---
filename: figure_inputs.zip
size_bytes: 85017091986
size_human: 85.0 GB
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Tables behind the figures: the derived tables and small inputs the figure code and R/text/numbers.R
  read, 925 files, about 0.73 GB. Unzip at the root of the code repository, dcv_analysis/; every path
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

A zip, about 0.73 GB, of many CSV, parquet, JSON and NPZ files, with every path starting `data/`. File names keep their code prefixes: `data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv`, `supplemental_data_2_cluster_membership.csv` and `supplemental_data_3_peptide_receptor_pairs.csv` hold or feed Supplemental Data 3, 4 and 5.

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
- No third-party tables. Two figure inputs must be fetched or re-made: the FlyWire Codex visual-column assignment (codex.flywire.ai, Downloads), saved as `data/fafb/column_assignment.csv.gz`, and Table 1 of Marin et al. 2026, transcribed into `data/reference/literature/marin2026_table1_serial_homology.csv` with the columns `python/connectivity/serial_homology_dcv.py` reads.
- Full mitochondrion tables are not deposited. Per-neuron summaries used in figures are in this zip.
- Read ids as text in every table.
