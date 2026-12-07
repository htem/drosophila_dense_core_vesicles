---
filename: fafb_783_cell_dcv_efferent_compartments.parquet
size_bytes: 26334225
size_human: 26.3 MB
md5: d9a13c8e27143bfced46c284d62e4cda
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartments of the whole-cell DCV detections of 190 FAFB efferent neurons, whose split
  skeletons have no primary neurite or linker; read on top of the main compartment table. Used to select
  the DCVs of fafb_783_population_rows.parquet (Figure 7; Methods, "Contrastive network of NP-DCVs").
  Producer: O2 cluster script fig2_step2p/fafb_efferent_compartments.py.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_efferent_compartments.parquet

## Purpose

FAFB's published skeletons label most efferent neurons as dendrite throughout. This table labels their primary neurite and linker by the rule used for BANC efferents. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script fig2_step2p/fafb_efferent_compartments.py`. Each neuron is rooted at its nucleus. Its exit point is the annotated nerve's point nearest the skeleton, from BANC's nerve table moved into FAFB's frame. Primary neurite and linker are the path from root to exit point and beyond; other cable is dendrite. Each detection takes its nearest node's label.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | int64 | Neuron. | id |
| `group_id` | int64 | Detection. | id |
| `label` | int8 | Label of the nearest node: 2 axon, 3 dendrite, 4 linker, 7 primary neurite. | code |
| `compartment` | string | Compartment. `soma` is any node within 5 um geodesic distance of the root, whatever its `label`. |  |
| `node_dist_nm` | float | Distance to the nearest node. | nm |

## Usage

The population selection (`O2 cluster script fig2_step2p/select_2p.py`) reads the three tables in this order. Rows of `fafb_783_cell_dcv_efferent_compartments.parquet` replace the same detections of `fafb_783_cell_dcv_compartments.parquet`. Then rows of `fafb_783_cell_dcv_primary_neurite.parquet` replace all rows of their neurons. Other analyses read the main table alone.

```python
import pandas as pd
cols = ["root_id", "group_id", "compartment"]
main = pd.read_parquet("fafb_783_cell_dcv_compartments.parquet", columns=cols)
main[["root_id", "group_id"]] = main[["root_id", "group_id"]].astype("int64")
for f in ["fafb_783_cell_dcv_efferent_compartments.parquet", "fafb_783_cell_dcv_primary_neurite.parquet"]:
    over = pd.read_parquet(f, columns=cols)
    main = pd.concat([main[~main.root_id.isin(over.root_id)], over], ignore_index=True)
```

## Related files

- `fafb_783_cell_dcv_compartments.parquet`: the main table.
- `fafb_783_cell_dcv_primary_neurite.parquet`: read after this table.

## Notes

- 2,865,203 rows, 190 neurons: `dendrite` 2,121,344, `soma` 478,594, `primary_neurite` 166,854, `linker` 98,072, `axon` 339.
- Join on `root_id` and `group_id`.
- `root_id` and `group_id` are int64 here. Read them as text.
