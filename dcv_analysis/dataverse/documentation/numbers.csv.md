---
filename: numbers.csv
size_bytes: 668642
size_human: 668.6 KB
md5: 1dcefa69e2f47aaefea1f026cc83e49f
nrows: null
ncols: null
content_type: text/csv
id_columns: variable_name
description: 'Every statistic the manuscript quotes, with a description of each, in all sections and figures.
  Producer: R/text/numbers.R.'
categories:
- Data
- Documentation
directoryLabel: dcv_data/derived/manuscript
restrict: false
tabIngest: false
---

# numbers.csv

## Purpose

This table lets a reader find where a number in the paper comes from. Each row is one number, by name. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/text/numbers.R`, which reads the deposited tables and figure sidecars.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `variable_name` | text | Name of the statistic. The manuscript links it as `var/<variable_name>`. |  |
| `value` | text | The value as quoted, formatted text. |  |
| `type` | text | `auto`: computed by the script. `hardcoded`: fixed from a slow analysis. `manual`: entered by hand. |  |
| `description` | text | What the number is, and the figure or section it serves. |  |

## Usage

```r
x <- readr::read_csv("numbers.csv")
```

```python
import pandas as pd
x = pd.read_csv("numbers.csv")
```

## Related files

- `figure_inputs.zip`: the tables this script reads.
- The code repository: `R/text/numbers.R` shows how each value is computed.

## Notes

- `value` is text: it may carry commas or a percent sign. Parse before computing.
- A `manual` row can be empty.
- The row count can move between deposit versions.
