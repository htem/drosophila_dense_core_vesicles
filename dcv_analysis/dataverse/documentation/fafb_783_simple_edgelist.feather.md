---
filename: fafb_783_simple_edgelist.feather
size_bytes: 302625658
size_human: 302.6 MB
md5: 60f1b7ee30a7d6c428122aa58a9ba6e0
nrows: null
ncols: null
content_type: application/vnd.apache.arrow.file
id_columns: null
description: 'FAFB v783 neuron-to-neuron edgelist as this paper read it, with input-normalized weights.
  Producer: fafbpipeline, flywire/flywire-sjcabs.R.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/fafb
restrict: false
tabIngest: false
---

# fafb_783_simple_edgelist.feather

## Purpose

This table gives FAFB connectivity for connection and influence analyses. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `fafbpipeline`, `flywire/flywire-sjcabs.R`, from FlyWire v783 synapses.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `pre` | string | Presynaptic neuron, v783 id. | id |
| `post` | string | Postsynaptic neuron, v783 id. | id |
| `count` | int32 | Synapses. | count |
| `norm` | double | `count` / `total_input`. | fraction |
| `total_input` | int32 | Total inputs to `post`. | count |

## Usage

```r
x <- arrow::read_feather("fafb_783_simple_edgelist.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("fafb_783_simple_edgelist.feather")   # id columns are strings
```

## Related files

- `fafb_783_meta.feather`: neuron identity.
- `fafb_783_synapses.parquet`: the synapses.

## Notes

- 15,023,799 rows.
- Filter `count` for your analysis. Influence here uses edges of at least 5.
- Ids are strings.
