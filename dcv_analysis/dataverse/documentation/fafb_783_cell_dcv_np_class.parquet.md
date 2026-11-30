---
filename: fafb_783_cell_dcv_np_class.parquet
size_bytes: null
size_human: 887 MB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'FAFB whole-cell DCV detections with their placement class and the call used for the per-vesicle
  panels in this version (call_final, is_np: TRUE outside the placement classes enriched in DCV-poor neurons),
  one row per detection. This is not the triage network''s NP-DCV call (README, glossary). Serves Figure
  S8a and Methods, "Per-DCV measurements". Producer: O2 cluster script fig3_write_flags.py. Ids are uint64:
  read them as text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_np_class.parquet

## Purpose

This table says whether each FAFB detection is in a placement class enriched in DCV-poor neurons. It is not the NP-DCV call, which is the triage network's (README, glossary). Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script fig3_write_flags.py`, from the placement classes in `O2 cluster script fig2_step1/`. Each detection took the class of its nearest sampled detection in a six-component space. A class is called enriched in DCV-poor neurons if its detections are (log2 above 0.33, 95% interval above 0, and enriched in each hemisphere). FAFB has 14 classes: 3 enriched in DCV-poor neurons and 11 other classes. Input: `fafb_783_cell_dcv_reannot_v2.parquet`, `is_rep` rows.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | uint64 | Neuron id, as in the detection table. | id |
| `group_id` | uint64 | Detection id, as in the detection table. | id |
| `cls` | int16 | Placement class id (README, glossary). | integer |
| `display_id` | int16 | Placement class number as printed in Figure S8a. | integer |
| `call_final` | string | Call on the class: `non-NP` if the class is enriched in DCV-poor neurons, `NP` for the other classes. The labels predate the paper's terms: `NP` here does not mean the detection is an NP-DCV. |  |
| `is_np` | bool | TRUE when `call_final` is `NP`: the detection is in one of the other classes, the set the whole-cell analyses of Figure 3 use. | logical |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_cell_dcv_np_class.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  filter(is_np) |>
  select(root_id, group_id, display_id, call_final) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_cell_dcv_np_class.parquet", columns=['root_id', 'group_id', 'display_id', 'call_final'], filters=[('is_np', '=', True)])
for c in ['root_id', 'group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_reannot_v2.parquet`: the detections. Join on `root_id` and `group_id`, on its `is_rep` rows.
- `supplemental_data_file_2.csv`: the per-neuron table; its `soma_np_share` is the triage NP-DCV share, not from this file.

## Notes

- 211,389,021 rows against 211,439,033 `is_rep` detections. A detection with no row here has no class and is left out of the other-class set.
- 76.3% of rows are in the other classes (`is_np` TRUE; 161,219,790).
- The call is on the class, so every detection of a class has the same `is_np`.
- To give a soma detection its call, join on its neuron id and `group_id`.
- `group_id` is unique only within a neuron. Always join on the neuron id and `group_id`.
- Read ids as text (README, "Identifiers").
