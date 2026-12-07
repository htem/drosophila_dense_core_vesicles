---
filename: banc_888_compartment_measures.csv.gz
size_bytes: 14388219
size_human: 14.4 MB
md5: fc3b46be98fbd952b99493429df92cc2
nrows: 188997
ncols: 30
content_type: application/gzip
id_columns: id
description: 'Per BANC v888 neuron: NP-DCVs and cable (um) in the cell body, primary neurite, linker,
  axon and dendrite of its split skeleton. Serves Figure 3 and Methods, "Compartments and DCV placement".
  Producer: R/process/compartment_shares_measure.R. id is the v888 root id, as text.'
categories:
- Data
directoryLabel: dcv_data/derived/compartments
restrict: false
tabIngest: false
---

# banc_888_compartment_measures.csv.gz

## Purpose

Where each BANC v888 neuron's NP-DCVs sit: counts in the cell body, primary neurite, linker, axon and dendrite, with the cable length of each compartment. One row per neuron with at least one NP-DCV. Serves the compartment shares of Figure 3.

## Provenance

Producer `R/process/compartment_shares_measure.R` (stage `comp_banc` of `O2 cluster script npdcv/run_all.sh`), final run of 2026-12-04. NP-DCVs are `is_np` of the triage call table. Skeletons: skeletor skeletons of the neuron meshes, split into compartments by flow centrality, radii doubled, re-rooted at the nucleus where the root was more than 5 um away (`banc_888_skeleton_source.csv.gz`). Terminal twigs under 0.5 um are removed. A DCV is in the cell body if its nearest skeleton node is within 5 um along the skeleton of the root, or the DCV is within 10 um of the root, or its nearest node or piece carries the cell body label. Every other DCV takes the label of the nearest kept 0.5 um piece of skeleton.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `id` | text | id | Neuron id (BANC v888 root). |
| `n_np` | integer | DCVs | NP-DCVs of the neuron. |
| `status` | text |  | `ok`, or `no swc` when the neuron has NP-DCVs and no skeleton (all other columns empty). |
| `split` | logical |  | TRUE when the skeleton has axon or dendrite labels. |
| `n_soma_rule` | integer | DCVs | NP-DCVs in the cell body by the distance rule. |
| `n_soma_lab` | integer | DCVs | NP-DCVs in the cell body by label only. |
| `n_soma` | integer | DCVs | NP-DCVs in the cell body (sum of the two). |
| `n_primary_neurite` | integer | DCVs | NP-DCVs on the primary neurite. |
| `n_linker` | integer | DCVs | NP-DCVs on the linker. |
| `n_axon` | integer | DCVs | NP-DCVs on the axon. |
| `n_dendrite` | integer | DCVs | NP-DCVs on the dendrite. |
| `n_unsplit` | integer | DCVs | NP-DCVs outside the cell body of a neuron whose skeleton has no axon or dendrite label. |
| `n_unsplit_node` | integer | DCVs | In a split neuron, NP-DCVs whose piece has no compartment label. |
| `lab_nonsoma_unsplit` | text | label:count | Skeleton labels behind the two unsplit counts. |
| `lab_soma_rule` | text | label:count | Skeleton labels of the DCVs taken as cell body by the distance rule. |
| `pools_axon` | integer | DCVs | NP-DCVs outside the distance rule whose nearest piece is axon. |
| `pools_dendrite` | integer | DCVs | The same, dendrite. |
| `pools_pnl` | integer | DCVs | The same, primary neurite or linker. |
| `n_kept_pieces` | integer | pieces | 0.5 um skeleton pieces outside the cell body rule. |
| `cable_axon_um` | number | um | Axon cable. |
| `cable_dendrite_um` | number | um | Dendrite cable. |
| `cable_linker_um` | number | um | Linker cable. |
| `cable_pn_um` | number | um | Primary neurite cable. |
| `cable_other_um` | number | um | Cable with any other label. |
| `swc_nodes` | integer | nodes | Nodes in the skeleton. |
| `swc_root_lab` | integer | label | Label of the skeleton root. |
| `swc_labels` | text | label:count | Node count per label. Labels: 1 cell body, 2 axon, 3 dendrite, 4 linker, 7 primary neurite. |
| `dcv_node_med_nm` | number | nm | Median distance from an NP-DCV to its nearest skeleton node. |
| `dcv_node_p95_nm` | number | nm | 95th percentile of that distance. |
| `dataset` | text |  | `banc`. |

## Usage

```r
library(readr)
x <- read_csv("banc_888_compartment_measures.csv.gz", col_types = cols(id = col_character(), .default = col_guess()))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_compartment_measures.csv.gz", dtype={"id": str})
```

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. BANC skeletons trace finer branches than FAFB skeletons, so cable lengths are not comparable between the two connectomes. Efferent neurons have axons that leave the volume: leave them out of analyses of their own presynapses. 188,997 rows.
