---
filename: fafb_783_cell_dcv_compartments.parquet
size_bytes: null
size_human: 2.00 GB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartment (axon, dendrite, linker, primary neurite, soma) of each FAFB whole-cell DCV
  detection, from the v783 compartment-split skeletons. Serves Figures 2 and 3 and Methods, "Compartments,
  DCV placement and the extrasynaptic pool". Producer: O2 cluster script banc_cell_compartments.py. Ids are uint64:
  read them as text.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_compartments.parquet

## Purpose

This table says where in the neuron each FAFB DCV lies. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script banc_cell_compartments.py` --dataset fafb. Each detection takes the label of its nearest node on the neuron's compartment-split skeleton. Input: `fafb_783_cell_dcv_reannot_v2.parquet` and the v783 split skeletons (labeled by flow centrality).

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | uint64 | Neuron id. | id |
| `group_id` | uint64 | Detection id. | id |
| `label` | int8 | Label of the nearest skeleton node: 2 axon, 3 dendrite, 4 linker, 7 primary neurite, 0 no label, -1 no skeleton. | code |
| `compartment` | dictionary (string) | Compartment: `axon`, `dendrite`, `linker`, `primary_neurite`, `soma`, `other` or `no_skeleton`. `soma` is any node within 5 um geodesic distance of the skeleton root, whatever its `label`. |  |
| `node_dist_nm` | float | Distance from the detection to its nearest skeleton node. | nm |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_cell_dcv_compartments.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  select(root_id, group_id, compartment, node_dist_nm) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_cell_dcv_compartments.parquet", columns=['root_id', 'group_id', 'compartment', 'node_dist_nm'])
for c in ['root_id', 'group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_reannot_v2.parquet`: the detections.
- `fafb_783_cell_dcv_efferent_compartments.parquet`, `fafb_783_cell_dcv_primary_neurite.parquet`: overlays on this table.
- `banc_888_axonal_dcv_density.csv`, `fafb_783_axonal_dcv_density.csv`: per-neuron axonal counts.

## Notes

- 211,439,033 rows, the `is_rep` detections: `axon` 104,932,596, `dendrite` 54,193,214, `soma` 29,778,965, `linker` 10,285,895, `primary_neurite` 8,153,302, `no_skeleton` 3,867,156, `other` 227,905.
- Join on both ids.
- FAFB efferent neurons and some DCV-rich neurons have extra tables, read on top of this one: see `fafb_783_cell_dcv_efferent_compartments.parquet` and `fafb_783_cell_dcv_primary_neurite.parquet`.
- A read of `compartment` returns a dictionary (factor) column.
- Over 2 GB.
- Read ids as text (README, "Identifiers").
