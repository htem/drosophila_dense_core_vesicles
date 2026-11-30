---
filename: banc_888_axonal_dcv_density.csv
size_bytes: 46219448
size_human: 46.2 MB
md5: 952da6012ac87e70153799094725bb52
nrows: null
ncols: null
content_type: text/csv
id_columns: id
description: 'BANC whole-cell DCV counts and densities by compartment, per neuron, all DCV classes. Input
  to the BANC axonal cut for sensory cell types. Serves Figure 5a and Methods, "The DCV-rich threshold".
  Producer: O2 cluster script banc_cell_compartments.py.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_axonal_dcv_density.csv

## Purpose

This table gives each BANC neuron's DCV count and density in its axon and other compartments. Sensory neurons have no soma in the volume, so their DCV-rich call uses axonal density. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script banc_cell_compartments.py --merge`. Each `is_rep` detection of `banc_888_cell_dcv_v2.parquet` takes the label of its nearest node on the v888 compartment-split skeleton.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `id` | text (id) | Neuron root id. | id |
| `cell_type` | text | Cell type. |  |
| `grp` | double | Empty in this file. |  |
| `n_dcv_total` | integer | Whole-cell DCV detections of the neuron (`is_rep`), all classes. | count |
| `n_dcv_axon` | double | Detections whose nearest skeleton node is axon. Detections in the soma zone are not counted as axon. | count |
| `axon_um` | double | Axonal cable length: summed edge length over axon nodes. | um |
| `cable_um` | double | Total cable length of the skeleton. | um |
| `axon_vol_frac` | double | Axonal share of the skeleton volume, from frusta over its edges. | fraction |
| `dcv_per_um_axon` | double | `n_dcv_axon` / `axon_um`. | per um |
| `dcv_per_um_cable` | double | `n_dcv_total` / `cable_um`. | per um |
| `volume_nm3` | double | Neuron volume. | nm3 |
| `axon_um3` | double | `volume_nm3` x `axon_vol_frac` / 1e9. | um3 |
| `dcv_per_um3_axon` | double | `n_dcv_axon` / `axon_um3`. The metric the sensory cut uses. | per um3 |
| `has_swc` | boolean | TRUE if the neuron has a split skeleton. | logical |
| `n_swc_roots` | double | Roots found in the skeleton. | count |
| `split_source` | text | How the axon was defined: `banc_split_swc`, `no_skeleton`, or for efferent neurons `o2_nerve_exit`, `o2_nerve_bundle_fallback`, `o2_exit_far_fallback`, `unsplit_no_exit`. |  |
| `n_dcv_dendrite` | double | Detections on dendrite nodes. | count |
| `n_dcv_linker` | double | Detections on linker nodes. | count |
| `n_dcv_primary_neurite` | double | Detections on primary-neurite nodes. | count |
| `n_dcv_soma` | double | Detections within 5 um geodesic distance of the skeleton root. | count |
| `n_dcv_other` | double | Detections on nodes with no compartment label. | count |
| `dendrite_um` | double | Dendritic cable length. | um |
| `median_node_dist_nm` | double | Median distance from a detection to its nearest node. | nm |
| `super_class` | text | Super class. |  |

## Usage

```r
x <- readr::read_csv("banc_888_axonal_dcv_density.csv", col_types = readr::cols(id = "c"))
```

```python
import pandas as pd
x = pd.read_csv("banc_888_axonal_dcv_density.csv", dtype={"id": str})
```

## Related files

- `cell_dcv_threshold_banc.rds`: the cut fitted on `dcv_per_um3_axon`.
- `banc_888_cell_dcv_compartments.parquet`: compartment per detection.
- `fafb_783_axonal_dcv_density.csv`: the FAFB table, with fewer columns.

## Notes

- 189,740 neurons. `n_dcv_total` equals `dcv_count` in `data/derived/supplemental_data/supplemental_data_np_banc.csv.gz` for every neuron, so this counts all placement classes, with no class filter.
- `volume_nm3` matches `banc_888_metrics.feather`, not the annotation meta.
- Rows with `has_swc` FALSE have no compartments or densities.
- Read ids as text (README, "Identifiers").
