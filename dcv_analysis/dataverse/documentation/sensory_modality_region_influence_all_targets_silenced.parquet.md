---
filename: sensory_modality_region_influence_all_targets_silenced.parquet
size_bytes: 145521432
size_human: 145.5 MB
md5: 430c965f851e31063658a77ebb6e53d6
nrows: 4784885
ncols: 6
content_type: application/vnd.apache.parquet
id_columns: null
description: 'Influence from each BANC sensory modality and body region onto every neuron, under the sensory-silencing
  rule. Serves Figure 4 and Figure S16. Producer: R/process/sensory_modality_rank_influence.R with DCV_MODALITY_GROUPING=function_region.'
categories:
- Data
directoryLabel: dcv_data/derived/influence
restrict: false
tabIngest: false
---

# sensory_modality_region_influence_all_targets_silenced.parquet

## Purpose

This table separates sensory channels by body region, including internal sensors. We compute influence as in the BANC connectome paper: the steady state of a linear model on the synaptic graph, with connections of at least 5 synapses weighted by their share of the target's input (Methods, "Influence"). Terms are defined in the glossary in `README.md`.

## Provenance

Producer `R/process/sensory_modality_rank_influence.R`. Input: `banc_influence_calculator.rds` (built on `banc_888_edgelist_simple_v3_dcv_paper.feather`), `banc_888_annotations_cache.feather`. Solver: `R/process/influence_multi_rhs.R`, a Neumann series. When a sensory or efferent group is seeded, every other sensory or efferent neuron has its outgoing connections set to zero for that run.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | string | Target neuron, BANC v888. | id |
| `modality` | string | Sensory channel: `<cell_function> | <body region> | <external or internal>`. |  |
| `n_seed` | int32 | Seed neurons in the channel. | count |
| `influence_raw` | double | Summed steady-state influence. | unitless |
| `influence_per_seed` | double | `influence_raw` / `n_seed`. | unitless |
| `adjusted_influence` | double | log(`influence_per_seed`) + 24; 0 where raw is 0. | unitless |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("sensory_modality_region_influence_all_targets_silenced.parquet") |>
  select(root_id, modality, adjusted_influence) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("sensory_modality_region_influence_all_targets_silenced.parquet", columns=['root_id', 'modality', 'adjusted_influence'])
x = t.to_pandas()
```

## Related files

- `banc_influence_calculator.rds`: the operator.
- `table_s1_banc_888_neuron_dcv.csv`: DCV values per neuron.

## Notes

- Silenced numbers are comparable only with other silenced numbers.
- `root_id` is text.
- 4,784,885 rows.
- Read by `R/figures/panels_sensory_rank_dcv.R`.
