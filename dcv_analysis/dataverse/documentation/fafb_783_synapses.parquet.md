---
filename: fafb_783_synapses.parquet
size_bytes: 2043922885
size_human: 2.0 GB
md5: a895309280f24192ada6ccaced0eff23
nrows: 55595125
ncols: 23
content_type: application/vnd.apache.parquet
id_columns: null
description: 'FAFB v783 synapses as this paper read them, with neuropil, compartment and transmitter probabilities.
  Serves figure 3, S11, S12 and Methods, "DCV position, function and synaptic loading". Producer: fafbpipeline,
  flywire/flywire-sjcabs.R.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/fafb
restrict: false
tabIngest: false
---

# fafb_783_synapses.parquet

## Purpose

This table lists individual FAFB synapses, so a reader can measure distances from DCVs to presynaptic sites. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `fafbpipeline`, `flywire/flywire-sjcabs.R`, from the FlyWire v783 synapse table.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `id` | string | Synapse row id. | id |
| `connector_id` | string | Presynaptic site id. | id |
| `x` | int32 | Position x. | nm |
| `y` | int32 | Position y. | nm |
| `z` | int32 | Position z. | nm |
| `confidence` | int32 | Cleft score. |  |
| `syn_top_nt` | string | Top transmitter. |  |
| `syn_top_p` | double | Its probability. | 0-1 |
| `gaba` | double | Probability of GABA. | 0-1 |
| `acetylcholine` | double | Probability of acetylcholine. | 0-1 |
| `glutamate` | double | Probability of glutamate. | 0-1 |
| `octopamine` | double | Probability of octopamine. | 0-1 |
| `serotonin` | double | Probability of serotonin. | 0-1 |
| `dopamine` | double | Probability of dopamine. | 0-1 |
| `prepost` | int32 | 0: row comes from the presynaptic table. | code |
| `pre` | string | Presynaptic neuron, v783. | id |
| `post` | string | Postsynaptic neuron, v783. | id |
| `neuropil` | string | Neuropil. |  |
| `pre_label` | string | Presynaptic compartment. |  |
| `post_label` | string | Postsynaptic compartment. |  |
| `side` | string | Side. |  |
| `optic_columnid` | string | Optic-lobe column. |  |
| `optic_column_mean_dist_nm` | double | Distance to that column. | nm |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("fafb_783_synapses.parquet") |>
  select(pre, post, x, y, z, neuropil, pre_label) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("fafb_783_synapses.parquet", columns=['pre', 'post', 'x', 'y', 'z', 'neuropil', 'pre_label'])
x = t.to_pandas()
```

## Related files

- `fafb_783_cell_dcv_reannot_v2.parquet`: DCV detections in the same frame.
- `fafb_783_simple_edgelist.feather`: connections.

## Notes

- About 2 GB.
- Coordinates are FlyWire (FAFB14.1) nm, the same frame as the DCV detections.
- Ids are strings.
- Autapses are excluded.
