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

Neuropeptide ground truth per cell type (the repository's main table), unzipped for direct use.

## Provenance

- Producer: UNKNOWN
- Ids and vintage: n/a

## Schema

TODO

## Usage

```r
x <- readr::read_csv("gt_np_data.csv", col_types = readr::cols(.default = "c"))  # ids as text
```

```python
import pandas as pd
x = pd.read_csv("gt_np_data.csv", dtype=str)  # ids as text
```

## Notes / gotchas

- Ids are 64-bit integers. Read them as text before joining (see the dataset README).
