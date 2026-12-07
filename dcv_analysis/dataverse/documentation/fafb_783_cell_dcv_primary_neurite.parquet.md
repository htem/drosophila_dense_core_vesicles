---
filename: fafb_783_cell_dcv_primary_neurite.parquet
size_bytes: 72859185
size_human: 72.9 MB
md5: f3d78d62a648339e2a8b65a11694f798
nrows: null
ncols: null
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'Compartments of the whole-cell DCV detections of 131 FAFB neurons on skeletons with a primary-neurite
  path added; read on top of the main compartment table and the efferent table. Used to select the DCVs
  of fafb_783_population_rows.parquet (Figure 7; Methods, "Contrastive network of NP-DCVs"). Producer:
  O2 cluster script fig2_final/fafb_trunk_overlay.py.'
categories:
- Data
directoryLabel: dcv_detections/fafb
restrict: false
tabIngest: false
---

# fafb_783_cell_dcv_primary_neurite.parquet

## Purpose

Some DCV-rich FAFB neurons have no primary neurite label in their split skeleton. This table relabels their detections on skeletons that carry one. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script fig2_final/fafb_trunk_overlay.py`, from the FAFB skeletons in `primary_neurite_skeletons.zip`. Each detection takes its nearest node's label, with a 5 um soma zone from the root, the rule of `O2 cluster script banc_cell_compartments.py`.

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
- `fafb_783_cell_dcv_efferent_compartments.parquet`: read before this table.
- `primary_neurite_skeletons.zip`: the skeletons.

## Notes

- 8,045,053 rows, 131 neurons: `dendrite` 7,350,528, `soma` 422,743, `primary_neurite` 271,782.
- The path covers about half of the primary neurite, so compare these neurons path against path.
- `root_id` and `group_id` are int64 here. Read them as text.
