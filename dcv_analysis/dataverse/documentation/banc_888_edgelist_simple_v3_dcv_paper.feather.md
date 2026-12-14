---
filename: banc_888_edgelist_simple_v3_dcv_paper.feather
size_bytes: 352129906
size_human: 352.1 MB
md5: d7c04a2e22ce5b28e46a4966c1c66255
nrows: 13507098
ncols: 6
content_type: application/vnd.apache.arrow.file
id_columns: null
description: BANC v888 simple edgelist (presynaptic neuron, postsynaptic neuron, synapse count, input-normalized
  weight) as this paper read it. The BANC connection and influence analyses and banc_influence_calculator.rds
  rest on this file. It is not the file named banc_888_edgelist_simple_v3.feather in the BANC deposit
  (doi:10.7910/DVN/7WTH1N), which has 114,197 further connections (0.85%) on 6,884 further nodes, most
  of them glia. Serves Methods, "Influence".
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/banc
restrict: false
tabIngest: false
---

# banc_888_edgelist_simple_v3_dcv_paper.feather

## Purpose

This table gives the connections between BANC v888 neurons that the paper's BANC connection and influence analyses read. Use it to rerun those analyses. Terms are defined in the glossary in `README.md`.

## Provenance

The analysis code reads this file under the name `banc_888_edgelist_simple_v3.feather` and checks its size and md5 (`data/sources/data_sources.csv`). The run that produced this build is not recorded. `banc_influence_calculator.rds` was built on its connections of at least 5 synapses, and the influence tables in `dcv_data/derived/influence/` were computed with that calculator.

**This is not the file of the BANC deposit.** The BANC deposit (doi:10.7910/DVN/7WTH1N) has a different file under the name `banc_888_edgelist_simple_v3.feather`:

| | this file | BANC deposit, `banc_888_edgelist_simple_v3.feather` |
|---|---|---|
| bytes | 352,129,906 | 359,161,658 |
| md5 | `d7c04a2e22ce5b28e46a4966c1c66255` | `08542b0771db7418ed474be60dc9886c` |
| connections | 13,507,098 | 13,620,865 |
| connections absent from the other file | 430 (754 synapses) | 114,197 (225,002 synapses) |

Connections present in both files have the same `count`. The 114,197 further connections of the BANC deposit's file (0.85% of connections, 0.53% of synapses) all touch 6,884 nodes that are absent here, 6,072 of them glia. `norm`, `post_count` and `pre_count` differ for neurons whose totals include those connections.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `pre` | string | Presynaptic neuron, v888 id. | id |
| `post` | string | Postsynaptic neuron, v888 id. | id |
| `count` | int32 | Synapses. | count |
| `norm` | double | `count` / `post_count`, rounded to 6 decimals. | fraction |
| `post_count` | int32 | Total inputs to `post` in this table. | count |
| `pre_count` | int32 | Total outputs of `pre` in this table. | count |

## Usage

```r
x <- arrow::read_feather("banc_888_edgelist_simple_v3_dcv_paper.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("banc_888_edgelist_simple_v3_dcv_paper.feather")   # id columns are strings
```

To run the analysis code, put the file at `data/banc/banc_888_edgelist_simple_v3.feather`, or let `python3 python/fetch/fetch_data.py banc_888_edgelist_simple_v3.feather` fetch it there.

## Related files

- `banc_888_meta.feather`: neuron identity.
- `banc_influence_calculator.rds`: the influence operator built on this table.
- BANC connectome deposit: doi:10.7910/DVN/7WTH1N.

## Notes

- 13,507,098 rows; 162,227 distinct neurons and other segments. No self-connections.
- Connections of 1 synapse and more are listed. Filter `count` for your analysis. Influence here uses connections of at least 5.
- Ids are strings. Read them as text.
