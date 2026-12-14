---
filename: efferent_subclass_backward_influence_silenced.parquet
size_bytes: 201806343
size_human: 201.8 MB
md5: 3a12f25206f7a47bcb589bcec4082f4e
nrows: 6641140
ncols: 7
content_type: application/vnd.apache.parquet
id_columns: null
description: 'Backward influence of every BANC neuron onto each efferent subclass, under the efferent-silencing
  rule. Serves Figure 4 and Figure S16. Producer: R/process/efferent_class_backward_influence.R.'
categories:
- Data
directoryLabel: dcv_data/derived/influence
restrict: false
tabIngest: false
---

# efferent_subclass_backward_influence_silenced.parquet

## Purpose

This table says which BANC neurons drive each motor or neurosecretory output. We compute influence as in the BANC connectome paper: the steady state of a linear model on the synaptic graph, with connections of at least 5 synapses weighted by their share of the target's input (Methods, "Influence"). Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/efferent_class_backward_influence.R`. Input: `banc_influence_calculator.rds` (built on `banc_888_edgelist_simple_v3_dcv_paper.feather`), `banc_888_annotations_cache.feather`. Solver: `R/process/influence_multi_rhs.R`, a Neumann series. When a sensory or efferent group is seeded, every other sensory or efferent neuron has its outgoing connections set to zero for that run.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | string | Source neuron, BANC v888. | id |
| `efferent_class` | string | Efferent `cell_sub_class`, or `cell_class` where that is missing. |  |
| `family` | string | Group of the class, for example `skeletal motor`. |  |
| `n_seed` | int32 | Seed neurons in the channel. | count |
| `influence_raw` | double | Summed steady-state influence. | unitless |
| `influence_per_seed` | double | `influence_raw` / `n_seed`. | unitless |
| `adjusted_influence` | double | log(`influence_per_seed`) + 24; 0 where raw is 0. | unitless |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("efferent_subclass_backward_influence_silenced.parquet") |>
  select(root_id, efferent_class, adjusted_influence) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("efferent_subclass_backward_influence_silenced.parquet", columns=['root_id', 'efferent_class', 'adjusted_influence'])
x = t.to_pandas()
```

## Related files

- `banc_influence_calculator.rds`: the operator.
- `table_s1_banc_888_neuron_dcv.csv`: DCV values per neuron.

## Notes

- Silenced numbers are comparable only with other silenced numbers.
- `root_id` is text.
- 6,641,140 rows.
- Solved on the transposed operator, so a value is the influence of `root_id` onto the class.
- Read by `R/figures/panels_efferent_rank_dcv.R`.
