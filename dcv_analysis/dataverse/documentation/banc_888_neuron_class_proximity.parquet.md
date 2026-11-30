---
filename: banc_888_neuron_class_proximity.parquet
size_bytes: null
size_human: 38.5 MB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;cls
description: 'BANC per-neuron and placement-class DCV counts, and counts near own presynaptic sites and mitochondria.
  Serves Figure 2b and Methods, "Per-DCV measurements and metric classes". Producer: O2 cluster script fig2_step1/proximity.py.'
categories:
- Data
directoryLabel: dcv_data/derived/dcv_appearance
restrict: false
tabIngest: false
---

# banc_888_neuron_class_proximity.parquet

## Purpose

This table says how each placement class sits near synapses and mitochondria, per BANC neuron. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script fig2_step1/proximity.py`, stage `agg`. Distances are Euclidean from the detection centroid: to the nearest presynaptic site of the same neuron, and the edge distance to the nearest mitochondrion of the same neuron. BANC mitochondria were assigned to host neurons by N. Pettit.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | int64 | Neuron. | id |
| `cls` | int16 | Placement class id (README, glossary). | integer |
| `n` | int64 | Detections of this neuron and class. | count |
| `n_cr_def` | int64 | Those with a defined core/ring ratio. | count |
| `n_dense` | int64 | Those with core/ring below 1. | count |
| `n_pre_elig` | int64 | Detections in neurons with at least 20 own presynaptic sites. | count |
| `n_pre1` | int64 | Those within 1 um of an own presynaptic site. | count |
| `n_mito_elig` | int64 | Detections in neurons with at least 10 own mitochondria. | count |
| `n_mito1` | int64 | Those within 1 um of an own mitochondrion. | count |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_neuron_class_proximity.parquet") |>
  mutate(root_id = cast(root_id, string())) |>
  select(root_id, cls, n, n_pre_elig, n_pre1) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_neuron_class_proximity.parquet", columns=['root_id', 'cls', 'n', 'n_pre_elig', 'n_pre1'])
for c in ['root_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `banc_888_cell_dcv_np_class.parquet`: class per detection.
- Mitochondrion tables are not deposited here.

## Notes

- 3,083,469 rows, one per neuron and placement class.
- Compare classes within a connectome. Magnitudes are not compared between connectomes.
- Every comparison of DCVs and mitochondria should control for neuron size.
- Stored as int64. Read ids as text.
