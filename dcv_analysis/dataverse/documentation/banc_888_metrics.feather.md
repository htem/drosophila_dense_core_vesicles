---
filename: banc_888_metrics.feather
size_bytes: 12285378
size_human: 12.3 MB
md5: 347833e54aaaf5cde88f0e25fdbb4002
nrows: 188508
ncols: 19
content_type: application/vnd.apache.arrow.file
id_columns: banc_888_id
description: 'BANC v888 per-neuron metrics as this paper read them, including the corrected volume_nm3
  behind cell_volume in Supplemental Data 1. Producer: bancpipeline, banc/metrics/.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/banc
restrict: false
tabIngest: false
---

# banc_888_metrics.feather

## Purpose

This table gives each BANC neuron's size and synapse counts. It is the source of neuron volume for BANC DCV densities. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `bancpipeline` (`banc/metrics/`). Differs from the copy in the BANC deposit (doi:10.7910/DVN/7WTH1N): this copy has corrected volumes and more columns.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `banc_888_id` | string | Neuron id at v888. | id |
| `side` | string | Side. |  |
| `region` | string | CNS region. |  |
| `l2_nodes` | double | L2 nodes. | count |
| `l2_cable_length_um` | double | Cable length. | um |
| `input_connections` | double | Incoming synapses. | count |
| `output_connections` | double | Outgoing synapses. | count |
| `input_side_index` | double | Laterality of inputs. | -1 to 1 |
| `output_side_index` | double | Laterality of outputs. | -1 to 1 |
| `mitochondria` | double | Mitochondrion count. | count |
| `mitochondria_volume` | double | Mitochondrial volume. | nm3 |
| `pd_width` | double | Primary-dendrite width. |  |
| `segregation_index` | double | Axon and dendrite segregation index. | 0-1 |
| `volume_nm3` | double | Neuron volume. Source of `cell_volume` in Supplemental Data 1. | nm3 |
| `branchpoints` | int32 | Skeleton branch points. | count |
| `endpoints` | int32 | Skeleton end points. | count |
| `axon_length` | double | Axon cable length. |  |
| `dend_length` | double | Dendrite cable length. |  |
| `projection_score` | double | Projection score, from `hemibrainr:::projection_score.neuronlist`. |  |

## Usage

```r
x <- arrow::read_feather("banc_888_metrics.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("banc_888_metrics.feather")   # id columns are strings
```

## Related files

- `banc_888_meta.feather`: join on `banc_888_id`.
- `supplemental_data_file_1.csv`: `cell_volume` = `volume_nm3` / 1e9.
- BANC connectome deposit: doi:10.7910/DVN/7WTH1N.

## Notes

- 188,508 rows.
- Use this `volume_nm3`. The annotation meta's is not corrected.
- Volumes run in nm3, and DCV densities are unitless.
