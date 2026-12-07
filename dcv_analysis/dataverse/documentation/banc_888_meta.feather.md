---
filename: banc_888_meta.feather
size_bytes: 57550730
size_human: 57.6 MB
md5: 623cab0026fcbfcaf627fdaaf9e9fb1d
nrows: 188508
ncols: 81
content_type: application/vnd.apache.arrow.file
id_columns: banc_888_id
description: 'BANC v888 neuron metadata as this paper read it: the BANC connectome deposit''s copy plus
  18 spiracle motor neuron labels from the bucket copy. Source of neuron identity for BANC figures. Producer:
  python/process/merge_banc_meta.py.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/banc
restrict: false
tabIngest: false
---

# banc_888_meta.feather

## Purpose

This table gives identity and annotation for each BANC neuron. It is the join table for every BANC result here. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `python/process/merge_banc_meta.py`. Base: `banc_888_meta.feather` in the BANC deposit, doi:10.7910/DVN/7WTH1N. It takes `cell_class`, `body_part_effector`, `peripheral_target_type` and `cell_function` from the bucket copy for 18 ENXXX226 motor neurons, and stops if the copies differ in any other way.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `banc_888_id` | string | Neuron id at v888. The key. | id |
| `root_id` | string | Root id in the live segmentation at snapshot time. Do not join on it. | id |
| `supervoxel_id` | string | A supervoxel of the neuron. | id |
| `position` | string | Soma anchor, as text. | voxels (4 x 4 x 45 nm) |
| `root_626` | string | Root id at v626. | id |
| `root_850` | string | Root id at v850. | id |
| `root_888` | string | Root id at v888. | id |
| `root_890` | string | Root id at v890. | id |
| `nucleus_id` | string | Nucleus id. | id |
| `proofread` | string | `TRUE` if fully proofread (text). |  |
| `roughly_proofread` | string | `TRUE` if backbone proofread (text). |  |
| `status` | string | Curation flags. |  |
| `side` | string | Side. |  |
| `root_position` | string | Position in the root. | voxels |
| `root_position_nm` | string | Position in the root. | nm |
| `root_region` | string | Neuropil of the root. |  |
| `region` | string | CNS region. |  |
| `hemilineage` | string | Hemilineage. |  |
| `nerve` | string | Entry or exit nerve. |  |
| `tract` | string | Fiber tract. |  |
| `neuromere` | string | Nerve-cord neuromere. |  |
| `flow` | string | `intrinsic`, `afferent` or `efferent`. |  |
| `super_class` | string | Super class. |  |
| `cell_class` | string | Cell class. |  |
| `cell_sub_class` | string | Cell subclass. |  |
| `cell_type` | string | Cell type. |  |
| `fafb_cell_type` | string | FAFB name of the type. Join key across connectomes. |  |
| `fafb_alignment_cell_type` | string | Type proposed by connectivity alignment to FAFB. |  |
| `manc_cell_type` | string | Type name in manc. |  |
| `malecns_cell_type` | string | Type name in malecns. |  |
| `hemibrain_cell_type` | string | Type name in hemibrain. |  |
| `fanc_cell_type` | string | Type name in fanc. |  |
| `fafb_match` | string | Matched neuron in FAFB. | id |
| `manc_match` | string | Matched neuron in manc. | id |
| `malecns_match` | string | Matched neuron in malecns. | id |
| `hemibrain_match` | string | Matched neuron in hemibrain. | id |
| `fanc_match` | string | Matched neuron in fanc. | id |
| `fafb_nblast_match` | string | Top NBLAST match in FAFB. | id |
| `manc_nblast_match` | string | Top NBLAST match in manc. | id |
| `hemibrain_nblast_match` | string | Top NBLAST match in hemibrain. | id |
| `fanc_nblast_match` | string | Top NBLAST match in fanc. | id |
| `malecns_nblast_match` | string | Top NBLAST match in malecns. | id |
| `sexually_dimorphic` | string | Dimorphism call. |  |
| `cluster` | string | AN or DN cluster. |  |
| `manual_cluster` | string | Curated AN or DN cluster. |  |
| `super_cluster` | string | Behavior-centric super cluster. |  |
| `cns_network` | string | CNS network. |  |
| `body_part_sensory` | string | Body part innervated, for afferents. |  |
| `body_part_effector` | string | Body part targeted, for efferents. |  |
| `peripheral_target_type` | string | Sensor or effector structure. |  |
| `cell_function` | string | Functional label. |  |
| `cell_function_detailed` | string | Finer functional label. |  |
| `neurotransmitter_predicted` | string | Predicted transmitter. |  |
| `neurotransmitter_score` | double | Confidence. | 0-1 |
| `neurotransmitter_verified` | string | Transmitters from the literature. |  |
| `neuropeptide_verified` | string | Neuropeptides from the literature. |  |
| `l2_nodes` | double | L2 nodes. | count |
| `l2_cable_length_um` | double | Cable length. | um |
| `volume_nm3` | double | Volume. Do not use: take `volume_nm3` from `banc_888_metrics.feather`. | nm3 |
| `input_connections` | double | Incoming synapses. | count |
| `output_connections` | double | Outgoing synapses. | count |
| `input_side_index` | double | Laterality of inputs. | -1 to 1 |
| `output_side_index` | double | Laterality of outputs. | -1 to 1 |
| `mitochondria` | double | Mitochondrion count. | count |
| `mitochondria_volume` | double | Mitochondrial volume. | nm3 |
| `pd_width` | double | Primary-dendrite width. |  |
| `segregation_index` | double | Axon and dendrite segregation index. | 0-1 |
| `seed_01` | string | Seed-pool label from an annotation campaign. |  |
| `seed_02` | string | Seed-pool label from an annotation campaign. |  |
| `seed_03` | string | Seed-pool label from an annotation campaign. |  |
| `seed_04` | string | Seed-pool label from an annotation campaign. |  |
| `seed_05` | string | Seed-pool label from an annotation campaign. |  |
| `seed_06` | string | Seed-pool label from an annotation campaign. |  |
| `seed_07` | string | Seed-pool label from an annotation campaign. |  |
| `seed_08` | string | Seed-pool label from an annotation campaign. |  |
| `seed_09` | string | Seed-pool label from an annotation campaign. |  |
| `seed_10` | string | Seed-pool label from an annotation campaign. |  |
| `seed_11` | string | Seed-pool label from an annotation campaign. |  |
| `seed_12` | string | Seed-pool label from an annotation campaign. |  |
| `seed_13` | string | Seed-pool label from an annotation campaign. |  |
| `seed_14` | string | Seed-pool label from an annotation campaign. |  |

## Usage

```r
x <- arrow::read_feather("banc_888_meta.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("banc_888_meta.feather")   # id columns are strings
```

## Related files

- BANC connectome deposit: doi:10.7910/DVN/7WTH1N, whose documentation describes each column in full.
- `banc_888_metrics.feather`: corrected volumes.
- `table_s1_banc_888_neuron_dcv.csv`: these neurons with DCV values.

## Notes

- 188,508 rows.
- Join on `banc_888_id`. `root_id` is the live root, which changes.
- `volume_nm3` here is not corrected (9,815 negative values). Use `banc_888_metrics.feather`.
- Join across connectomes on `fafb_cell_type`.
- Proofreading flags are text, not logicals.
