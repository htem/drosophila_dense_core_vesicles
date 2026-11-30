---
filename: banc_888_annotations_cache.feather
size_bytes: 30556882
size_human: 30.6 MB
md5: a24eb2f7a02a1ac1d9d20fa06f7df81d
nrows: 188508
ncols: 40
content_type: application/vnd.apache.arrow.file
id_columns: root_id;root_id_live
description: 'Snapshot of the BANC annotation table as this paper read it, including nerve-cord typing
  and fafb_cell_type. Read by the influence producers and by many analyses. Producer: R/startup/banc_load_meta.R,
  from SeaTable through bancr.'
categories:
- Data
directoryLabel: dcv_data/derived/annotations
restrict: false
tabIngest: false
---

# banc_888_annotations_cache.feather

## Purpose

This table freezes the BANC annotations the analyses used, because the live table is credentialed and changes. Terms are defined in the glossary in `README.md`.

## Provenance

Written by `R/startup/banc_load_meta.R`, from the BANC SeaTable through `bancr`. It joins to the v888 meta on `root_id`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `root_id` | string | BANC v888 neuron id. | id |
| `root_id_live` | string | Root id of the neuron in the live segmentation at snapshot time. | id |
| `cell_type` | string | Cell type. |  |
| `super_class` | string | Super class. |  |
| `cell_class` | string | Cell class. |  |
| `cell_sub_class` | string | Cell subclass. |  |
| `flow` | string | `intrinsic`, `afferent` or `efferent`. |  |
| `side` | string | Side. |  |
| `hemilineage` | string | Hemilineage. |  |
| `region` | string | CNS region. |  |
| `nerve` | string | Entry or exit nerve. |  |
| `nucleus_id` | string | Nucleus id of the soma. | id |
| `root_position_nm` | string | Position in the root, as text. | nm |
| `position` | string | Soma anchor, as text. | voxels (4 x 4 x 45 nm) |
| `neuropeptide_verified` | string | Neuropeptides from the literature. |  |
| `neurotransmitter_predicted` | string | Predicted transmitter. |  |
| `fafb_cell_type` | string | FAFB name of the type. Join key across connectomes. |  |
| `manc_cell_type` | string | MANC name of the type. |  |
| `volume_nm3` | double | Neuron volume in the annotation meta. Do not use: take `volume_nm3` from `banc_888_metrics.feather`. | nm3 |
| `fafb_match` | string | Matched FAFB neuron. | id |
| `fafb_nblast_match` | string | Top NBLAST match in FAFB. | id |
| `manc_match` | string | Matched MANC neuron. | id |
| `hemibrain_match` | string | Matched hemibrain neuron. | id |
| `neuromere` | string | Nerve-cord neuromere. |  |
| `body_part_sensory` | string | Body part innervated, for afferents. |  |
| `body_part_effector` | string | Body part targeted, for efferents. |  |
| `peripheral_target_type` | string | Sensor or effector structure. |  |
| `cell_function` | string | Functional label. |  |
| `cell_function_detailed` | string | Finer functional label. |  |
| `super_cluster` | string | Behavior-centric super cluster. |  |
| `l2_cable_length_um` | double | Cable length. | um |
| `segregation_index` | double | Axon and dendrite segregation index. | 0-1 |
| `input_connections` | double | Incoming synapses. | count |
| `output_connections` | double | Outgoing synapses. | count |
| `mitochondria` | double | Mitochondrion count. | count |
| `mitochondria_volume` | double | Total mitochondrial volume. | nm3 |
| `proofread` | string | `TRUE` if fully proofread (text). |  |
| `status` | string | Curation flags. |  |
| `neurotransmitter_verified` | string | Transmitters from the literature. |  |
| `neurotransmitter_score` | double | Confidence of the prediction. | 0-1 |

## Usage

```r
x <- arrow::read_feather("banc_888_annotations_cache.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("banc_888_annotations_cache.feather")   # id columns are strings
```

## Related files

- `banc_888_meta.feather`: the fuller neuron metadata.
- `banc_888_metrics.feather`: corrected volumes.
- BANC connectome: doi:10.7910/DVN/7WTH1N.

## Notes

- 188,508 rows.
- `root_id` is the v888 id. `root_id_live` matches it for 91% of neurons. Join on `root_id`.
- `volume_nm3` here is not corrected. Use `banc_888_metrics.feather`.
- Join across connectomes on `fafb_cell_type`. BANC's own `cell_type` agrees with `fafb_match` less often.
