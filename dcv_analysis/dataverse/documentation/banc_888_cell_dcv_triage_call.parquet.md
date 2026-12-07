---
filename: banc_888_cell_dcv_triage_call.parquet
size_bytes: 2810703158
size_human: 2.8 GB
md5: 8f0c729864721e69e9626b40d481e592
nrows: 225168143
ncols: 7
content_type: application/vnd.apache.parquet
id_columns: root_id;group_id
description: 'The NP-DCV call for every BANC whole-cell DCV (225,168,143 rows): triage network class (np,
  nonnp, ser, oa), p_np and is_np. Join to the detections on root_id (v888) and group_id. Serves Figures
  1 to 4 and Methods, "Triage network". Producer: O2 cluster script fig2_final/triage/np_triage_full.py.
  Ids are uint64: read them as text.'
categories:
- Data
directoryLabel: dcv_detections/banc
restrict: false
tabIngest: false
---

# banc_888_cell_dcv_triage_call.parquet

## Purpose

The NP-DCV call for every BANC v888 whole-cell DCV. An NP-DCV is a DCV that the triage network calls neuropeptidergic (README, glossary). Every NP-DCV count, density and position in Figure 3 and its supplements comes from `is_np` in this table.

## Provenance

Producer `O2 cluster script fig2_final/triage/np_triage_full.py` (scoring by `score_triage.py`), written 2026-12-01. One row per DCV of the sub-pixel whole-cell export (`is_rep_subpixel` rows of `banc_888_cell_dcv_v2_subpixel_partNN.parquet`), 225,168,143 rows over 186,954 neurons. Three networks trained on all labeled cell types (seeds 42, 1, 2) score each DCV. `call` is `np` when `p_np` is at or above the network's NP cut, and otherwise the most probable of `nonnp`, `ser` and `oa`. Calls: np 125,190,751; nonnp 70,307,701; ser 19,146,022; oa 10,514,018. 9,651 DCVs have an empty mask or blank EM, an empty `call` and `is_np` FALSE.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `root_id` | uint64 | id | Neuron id (BANC v888 root), as in the detection table. |
| `group_id` | uint64 | id | DCV id, as in the detection table. With `root_id` it names one DCV. |
| `call` | string |  | Triage class: `np` (neuropeptidergic), `nonnp`, `ser` (serotonin-type), `oa` (octopamine-type), or empty when the DCV could not be scored. |
| `p_np` | float32 | probability | The network's probability that the DCV is neuropeptidergic, the mean over the three networks (seeds 42, 1 and 2). |
| `is_np` | bool | logical | TRUE when `call` is `np`. This is the NP-DCV call. |
| `scored_in` | string |  | `capped` if the DCV was scored in the first pass (at most 256 sampled DCVs per neuron), `full` if in the pass that scored every remaining DCV. The rule is the same in both. |
| `mask_ok` | bool | logical | FALSE when the DCV's own mask was empty or its EM blank, so it could not be scored. |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_888_cell_dcv_triage_call.parquet") |>
  mutate(root_id = cast(root_id, string())) |>
  filter(root_id == "720575941472733451") |> collect()
```

```python
import pyarrow as pa, pyarrow.dataset as ds
t = ds.dataset("banc_888_cell_dcv_triage_call.parquet").to_table(filter=ds.field("root_id") == 720575941472733451)
x = t.set_column(t.schema.get_field_index("root_id"), "root_id", t["root_id"].cast(pa.string())).to_pandas()
```

Join to the detection table on `root_id` and `group_id`, after keeping its `is_rep_subpixel` rows.

## Notes and limits

Ids are 18-digit integers. Read them as text: a join through a floating-point column drops or duplicates rows without an error. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. The file has more than 1,000 row groups, so a filter on `root_id` reads little of it.

- The networks that wrote these calls were trained on DCVs of some of the cell types they score here. For those neurons, the per-neuron NP share in `banc_888_np_dcv_soma_density.csv.gz` uses networks that held the cell type out (`np_share_scorer` = `oof`); this table does not.
- Neurons with known neuropeptides hold mostly, but not only, NP-DCVs. A call is a property of one DCV, with error; use shares over many DCVs.
- A detection on a segment that is not part of a proofread neuron is absent from the whole-cell table, and so from this one.
