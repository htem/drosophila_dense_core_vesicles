---
filename: banc_888_edgelist_split_v3.feather
size_bytes: 940605786
size_human: 940.6 MB
md5: 1e177918f090aaf895d59faf0a4534a5
nrows: null
ncols: null
content_type: application/vnd.apache.arrow.file
id_columns: null
description: 'BANC v888 compartment-split edgelist as this paper read it, from synapse set v3. Connections
  per pair of neurons and compartments. Producer: bancpipeline.'
categories:
- Data
directoryLabel: reproducibility/connectome/banc
restrict: false
tabIngest: false
---

# banc_888_edgelist_split_v3.feather

## Purpose

This table gives BANC connectivity split by compartment, for example axon to dendrite. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `bancpipeline`. Differs from the copy in the BANC deposit (doi:10.7910/DVN/7WTH1N), by a small difference in size.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `pre` | string | Presynaptic neuron, v888 id. | id |
| `post` | string | Postsynaptic neuron, v888 id. | id |
| `pre_label` | string | Presynaptic compartment: `axon`, `dendrite`, `primary.dendrite`, `primary.neurite` or `unknown`. |  |
| `post_label` | string | Postsynaptic compartment, same values. |  |
| `count` | int32 | Synapses on this compartment-to-compartment edge. | count |
| `post_count` | int32 | Total inputs to `post`. | count |
| `norm` | double | `count` / `post_count`. | fraction |
| `pre_count` | int32 | Total outputs of `pre`. | count |
| `connection` | string | `pre_label`-`post_label`. |  |
| `post_conf_nt` | string | Predicted transmitter of `post`. |  |
| `post_conf_nt_p` | double | Its confidence. | 0-1 |
| `pre_conf_nt` | string | Predicted transmitter of `pre`. |  |
| `pre_conf_nt_p` | double | Its confidence. | 0-1 |

## Usage

```r
x <- arrow::read_feather("banc_888_edgelist_split_v3.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("banc_888_edgelist_split_v3.feather")   # id columns are strings
```

## Related files

- BANC connectome deposit: doi:10.7910/DVN/7WTH1N.
- `banc_888_meta.feather`: neuron identity.

## Notes

- 15,716,248 rows.
- The synapse threshold for an edge is set upstream. Filter `count` for your analysis. Influence here uses edges of at least 5.
- Ids are strings.
