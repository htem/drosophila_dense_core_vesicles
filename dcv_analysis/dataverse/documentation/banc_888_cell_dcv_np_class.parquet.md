---
filename: banc_888_cell_dcv_np_class.parquet
size_bytes: null
size_human: 930 MB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'BANC whole-cell DCV detections with their metric class and final neuropeptidergic call (is_np),
  one row per detection. Serves Figure 2a and Methods, "Per-DCV measurements and metric classes". Producer:
  O2 cluster script fig3_write_flags.py. Ids are uint64: read them as text.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_cell_dcv_np_class.parquet

## Purpose

This table says whether each BANC detection is an NP-DCV. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script fig3_write_flags.py`, from the metric classes of the O2 cluster `fig2_step1` run. Each detection took the class of its nearest sampled detection in a six-component space. A class is non-NP if it is enriched in DCV-poor neurons (log2 above 0.33, 95% interval above 0, and enriched in each hemisphere). BANC has 20 classes: 16 NP and 4 non-NP. Input: `banc_888_cell_dcv_v2.parquet`, `is_rep` rows.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | uint64 | Neuron id, as in the detection table. | id |
| `group_id` | uint64 | Detection id, as in the detection table. | id |
| `cls` | int16 | Metric class id (README, glossary). | integer |
| `display_id` | int16 | Metric class number as printed in Figure 2a. | integer |
| `call_final` | string | Final call on the class: `non-NP` if the class is enriched in DCV-poor neurons, otherwise `NP`. |  |
| `is_np` | bool | TRUE when `call_final` is `NP`. The detection is an NP-DCV. | logical |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_cell_dcv_np_class.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(is_np) |>
  select(root_id, group_id, display_id, call_final) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_cell_dcv_np_class.parquet", columns=['root_id', 'group_id', 'display_id', 'call_final'], filters=[('is_np', '=', True)])
for c in ['root_id', 'group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `banc_888_cell_dcv_v2.parquet`: the detections. Join on `root_id` and `group_id`, on its `is_rep` rows.
- `supplemental_data_file_1.csv`: NP-DCV counts per neuron from this file.

## Notes

- 225,159,566 rows against 225,168,143 `is_rep` detections. A detection with no row here has no class and counts as not NP.
- The call is on the class, so every detection of a class has the same `is_np`.
- To give a soma detection its call, join on its neuron id and `group_id`.
- `group_id` is unique only within a neuron. Always join on the neuron id and `group_id`.
- Read ids as text (README, "Identifiers").
