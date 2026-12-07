---
filename: banc_888_cell_dcv_compartments.parquet
size_bytes: 2126047329
size_human: 2.1 GB
md5: c559d0b62bd6ec2dc2055b88a761b1b2
nrows: 225168143
ncols: 5
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartment (axon, dendrite, linker, primary neurite, cell body) of each BANC whole-cell
  DCV detection (225,168,143 rows), from the split skeletons the paper''s placement analyses use (banc_888_skeleton_source.csv.gz).
  Source of the cell body counts in banc_888_np_dcv_per_neuron.csv.gz. Methods, "Compartments and DCV
  placement". Producer: O2 cluster script banc_cell_compartments.py. Ids are uint64: read them as text.'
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

Producer `O2 cluster script banc_cell_compartments.py`. Each detection takes the label of its nearest node on the neuron's compartment-split skeleton. Input: the BANC whole-cell detections and the split skeletons the paper's placement analyses use (skeletor skeletons of each neuron's mesh, split by flow centrality; `banc_888_skeleton_source.csv.gz` lists them). Efferent neurons whose skeleton is not split are labeled from the nucleus to their nerve exit.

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

- 225,168,143 rows, one per detection. Neurons by skeleton: 152,688 with a split skeleton, 36,028 with none (`no_skeleton`), 891 efferents split at the nerve exit, 92 efferents split by a fallback rule, 24 unsplit, and 17 from `primary_neurite_skeletons.zip`.
- `banc_888_np_dcv_per_neuron.csv.gz` counts cell body DCVs as the rows with `compartment` = `soma`.
- Join on both ids.
- Efferent neurons and neurons in `primary_neurite_skeletons.zip` are labeled inside this table, so BANC has no overlay files.
- A read of `compartment` returns a dictionary (factor) column.
- Over 2 GB.
- Read ids as text (README, "Identifiers").
- `soma` here is a label on the skeleton (nodes within 5 um of the root, along the skeleton). The paper's cell body counts for Figure 3 also take DCVs within 10 um of the root in a straight line; they are per neuron in `banc_888_compartment_measures.csv.gz`. Cell body DCV counts and densities of Tables S1 and S2 come from the cell body mask.
