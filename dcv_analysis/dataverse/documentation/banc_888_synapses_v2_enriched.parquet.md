---
filename: banc_888_synapses_v2_enriched.parquet
size_bytes: 10324724529
size_human: 10.3 GB
md5: c25d7b561be7c15b81a25580c7c953db
nrows: 168930931
ncols: 21
content_type: application/vnd.apache.parquet
id_columns: null
description: 'BANC v888 enriched synapses (168,930,931 rows), the set the DCV-percentile wiring analysis
  read. Serves Figure 6a and Methods, "DCV-percentile wiring and shared connectivity groups". Producer:
  bancpipeline; read by python/connectivity/dcv_percentile_connectivity.py.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/banc
restrict: false
tabIngest: false
---

# banc_888_synapses_v2_enriched.parquet

## Purpose

This table lists individual BANC synapses with position, neuropil and transmitter scores, so a reader can repeat the wiring analysis. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `bancpipeline`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `id` | string | Synapse id. | id |
| `size` | double | Footprint. | voxels |
| `pre_root_id` | string | Presynaptic neuron, v888. | id |
| `post_root_id` | string | Postsynaptic neuron, v888. | id |
| `X` | double | Centroid x. | nm |
| `Y` | double | Centroid y. | nm |
| `Z` | double | Centroid z. | nm |
| `neuropil` | string | Neuropil. |  |
| `region` | string | CNS region. |  |
| `side` | string | Side. |  |
| `acetylcholine` | double | Transmitter score. |  |
| `dopamine` | double | Transmitter score. |  |
| `gaba` | double | Transmitter score. |  |
| `glutamate` | double | Transmitter score. |  |
| `histamine` | double | Transmitter score. |  |
| `octopamine` | double | Transmitter score. |  |
| `serotonin` | double | Transmitter score. |  |
| `tyramine` | double | Transmitter score. |  |
| `syn_top_nt` | string | Top transmitter. |  |
| `syn_top_p` | double | Its score. |  |
| `label` | int32 | Compartment code: 0 unknown, 1 soma, 2 axon, 3 dendrite, 4 primary dendrite, 7 primary neurite. | code |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_synapses_v2_enriched.parquet") |>
  select(pre_root_id, post_root_id, X, Y, Z, neuropil) |>
  head(1000) |> collect()
```

```python
import pyarrow as pa, pyarrow.parquet as pq
t = pq.read_table("banc_888_synapses_v2_enriched.parquet", columns=['pre_root_id', 'post_root_id', 'X', 'Y', 'Z', 'neuropil'])
x = t.to_pandas()
```

## Related files

- BANC connectome deposit: doi:10.7910/DVN/7WTH1N, which documents the synapse tables.
- `banc_888_edgelist_split_v3.feather`: connections.

## Notes

- 168,930,931 rows, 10.32 GB.
- Coordinates are BANC nm.
- Ids are strings.
