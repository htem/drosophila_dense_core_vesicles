---
filename: banc_888_skeleton_source.csv.gz
size_bytes: 12304725
size_human: 12.3 MB
md5: 1803d6e441ff315e35ec53116188155a
nrows: 160281
ncols: 27
content_type: application/gzip
id_columns: id
description: 'Per BANC v888 neuron (160,281): whether a skeletor split skeleton exists, the pass that
  made it or why there is none, its cable and radius scale, re-rooting at the nucleus, and the skeleton-use
  flags. Serves Figure 3 and Methods, "Compartments and DCV placement". Producer: O2 cluster script skeletor_only/final_tree.py.
  id is the v888 root id, as text.'
categories:
- Data
directoryLabel: dcv_data/derived/skeletons
restrict: false
tabIngest: false
---

# banc_888_skeleton_source.csv.gz

## Purpose

For each BANC v888 neuron, whether the paper has a split skeleton for it, where that skeleton came from, and whether its measures were used. The whole-cell placement analyses of Figure 3 and its supplements use only neurons with `source` = `skeletor`.

## Provenance

Producer `O2 cluster script skeletor_only/final_tree.py` (`build`, then `release`, run by `O2 cluster script npdcv/collect.sh`). Each neuron's mesh was skeletonized with skeletor (wavefront method, one wave) and split into axon, dendrite, linker and primary neurite by flow centrality. 153,712 neurons have a skeletor split and 6,569 have none (`reason` says why). Skeletor radii were written at half their value, so every radius is doubled before use (`radius_scale`). Skeletons whose root lay more than 5 um from the nucleus were re-rooted at the node nearest to it (`rerooted`). The skeletons were made in several passes, and `reason` names the pass.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `id` | text | id | Neuron id (BANC v888 root). |
| `source` | text |  | `skeletor` when the neuron has a split skeleton, `none` when it has not. |
| `reason` | text |  | For `skeletor`: the pass that made the split. `skeletor_main_pass` (70,466), `skeletor_split_pass` (67,421), `skeletor_in_banc_release` (14,851: the skeletor split already in the BANC v888 split-skeleton set), `skeletor_repeat_pass` (965: run again after a flag) and `skeletor_rescue_pass` (9). The passes used the same method; the label records the processing batch only. For `none`: why there is no split (`no_synapses`, `glia_or_not_neuron`, `unannotated_fragment`, `no_split_produced`, `mesh_or_skeleton_not_run`, `never_finished`, `no_mesh_no_skeleton`, and `flagged_...` for skeletons that failed a check, with or without a repeat). |
| `radius_scale` | number | factor | Factor to apply to the radii in the skeleton file (2). Empty without a split. |
| `n` | integer | nodes | Nodes in the split skeleton. |
| `cable` | number | um | Cable length of the split skeleton. |
| `src_cable` | number | um | Cable length of the skeleton before the split. |
| `exact` | number | share, 0 to 1 | 1 for nearly every skeleton. NOT DOCUMENTED by the producer; do not use. |
| `root_nuc_um` | number | um | Distance from the skeleton root to the nucleus, after re-rooting. |
| `node_nuc_um` | number | um | Distance from the nucleus to the nearest skeleton node. |
| `old_within2` | number | share, 0 to 1 | Share of the cable of the published BANC split skeleton that lies within 2 um of this skeleton. |
| `dup_xyz` | integer | nodes | Nodes that share their coordinates with another node. |
| `n_root` | integer |  | Number of root nodes. |
| `r_med` | number | nm | Median node radius as written in the file, before `radius_scale`. |
| `bad_flag` | text |  | A check flag: `root_over_10um_from_nucleus` (729 neurons). Empty otherwise. |
| `n_nodes_pub`, `cable_um_pub` | number | nodes, um | Size of the published BANC skeleton of the same neuron. |
| `l2_cable_um` | number | um | Cable length of the neuron from the BANC metrics table (`l2_cable_length_um`). |
| `ratio` | number |  | `cable` divided by `l2_cable_um`. |
| `in_placement_cohort` | logical |  | TRUE for the 6,942 neurons of the Figure 3 placement cohort. |
| `use` | text |  | Empty when every measure is used. `whole-cell and cell-body measures only` for 2 neurons whose skeleton fills the cell body: they are left out of per-cable measures. |
| `cable_gt5x_l2` | logical |  | TRUE when `cable` is more than 5 times `l2_cable_um`: the neuron is left out of whole-cable measures. |
| `no_nucleus`, `multi_nucleus` | logical |  | The neuron has no nucleus in the BANC nucleus table; it has more than one. |
| `root_nuc_um_before` | number | um | Root to nucleus distance before re-rooting. |
| `rerooted` | logical |  | TRUE when the skeleton was re-rooted at the node nearest the nucleus. |
| `node_nuc_gt5` | logical |  | TRUE when no node lies within 5 um of the nucleus. |

## Usage


```r
library(readr)
x <- read_csv("banc_888_skeleton_source.csv.gz", col_types = cols(id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_skeleton_source.csv.gz", dtype={"id": str})
```

## Notes and limits

- Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id.
- The skeletons themselves are BANC data and are not in this deposit (README, "Skeletons").
- The `_pub` columns are empty where the neuron had no published skeleton.
- The whole-cell placement analyses of Figure 3 and its supplements use only neurons with `source` = `skeletor`.
