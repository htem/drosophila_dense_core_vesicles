---
filename: fafb_783_cell_dcv_compartments.parquet
size_bytes: 2003135188
size_human: 2.0 GB
md5: 99314e385be4c30d11e86cd97674e7b0
nrows: 211439033
ncols: 5
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartment (axon, dendrite, linker, primary neurite, cell body) of each FAFB whole-cell
  DCV detection (211,439,033 rows), from the split skeletons the paper''s placement analyses use. Source
  of the cell body counts in fafb_783_np_dcv_per_neuron.csv.gz. Methods, "Compartments and DCV placement".
  Producer: O2 cluster script banc_cell_compartments.py. Ids are uint64: read them as text.'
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

Producer `O2 cluster script banc_cell_compartments.py` --dataset fafb. Each detection takes the label of its nearest node on the neuron's compartment-split skeleton. Input: the FAFB whole-cell detections and the split skeletons the paper's placement analyses use (FlyWire v783 skeletons labeled by flow centrality, re-rooted at the cell body where the root lay more than 5 um from it).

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

- 211,439,033 rows, one per detection: `axon` 104,931,357, `dendrite` 54,195,193, `soma` 29,780,163, `linker` 10,284,106, `primary_neurite` 8,153,153, `no_skeleton` 3,867,156, `other` 227,905.
- `fafb_783_np_dcv_per_neuron.csv.gz` counts cell body DCVs as the rows with `compartment` = `soma`.
- Join on both ids.
- FAFB efferent neurons and some DCV-rich neurons have extra tables, read on top of this one: see `fafb_783_cell_dcv_efferent_compartments.parquet` and `fafb_783_cell_dcv_primary_neurite.parquet`.
- A read of `compartment` returns a dictionary (factor) column.
- Over 2 GB.
- Read ids as text (README, "Identifiers").
- `soma` here is a label on the skeleton (nodes within 5 um of the root, along the skeleton). The paper's cell body counts for Figure 3 also take DCVs within 10 um of the root in a straight line; they are per neuron in `fafb_783_compartment_measures.csv.gz`. Cell body DCV counts and densities of Tables S1 and S2 come from the cell body mask.
