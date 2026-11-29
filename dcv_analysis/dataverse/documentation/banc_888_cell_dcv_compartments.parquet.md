---
filename: banc_888_cell_dcv_compartments.parquet
size_bytes: null
size_human: 2.13 GB
md5: null
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartment (axon, dendrite, linker, primary neurite, soma) of each BANC whole-cell DCV
  detection, from the v888 compartment-split skeletons. Serves Figures 2b and 5a and Methods, "Compartments,
  DCV placement and the extrasynaptic pool". Producer: O2 cluster script banc_cell_compartments.py. Ids are uint64:
  read them as text.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_cell_dcv_compartments.parquet

## Purpose

This table says where in the neuron each BANC DCV lies. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script banc_cell_compartments.py`. Each detection takes the label of its nearest node on the neuron's compartment-split skeleton. Input: `banc_888_cell_dcv_v2.parquet` and the v888 split skeletons (labeled by flow centrality). Efferent neurons in BANC are re-rooted at their nerve exit.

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
x <- open_dataset("banc_888_cell_dcv_compartments.parquet") |>
  mutate(root_id = cast(root_id, string()), group_id = cast(group_id, string())) |>
  select(root_id, group_id, compartment, node_dist_nm) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_cell_dcv_compartments.parquet", columns=['root_id', 'group_id', 'compartment', 'node_dist_nm'])
for c in ['root_id', 'group_id']:
    t = t.set_column(t.schema.get_field_index(c), c, t[c].cast(pa.string()))
x = t.to_pandas()
```

## Related files

- `banc_888_cell_dcv_v2.parquet`: the detections.
- `banc_888_axonal_dcv_density.csv`, `fafb_783_axonal_dcv_density.csv`: per-neuron axonal counts.

## Notes

- 225,168,143 rows, the `is_rep` detections: `axon` 101,545,833, `dendrite` 72,702,018, `soma` 33,289,987, `linker` 7,827,698, `no_skeleton` 5,233,328, `primary_neurite` 4,157,881, `other` 411,398.
- Join on both ids.
- Efferent neurons and neurons in `primary_neurite_skeletons.zip` are labeled inside this table, so BANC has no overlay files.
- A read of `compartment` returns a dictionary (factor) column.
- Over 2 GB.
- Read ids as text (README, "Identifiers").
