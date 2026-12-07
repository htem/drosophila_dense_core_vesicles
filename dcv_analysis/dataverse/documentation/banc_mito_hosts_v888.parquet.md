---
filename: banc_mito_hosts_v888.parquet
size_bytes: 2048205961
size_human: 2.0 GB
md5: 04900763d689aad8b1f30270293b0259
nrows: 39388244
ncols: 35
content_type: application/vnd.apache.parquet
id_columns: mito_id;host_root_id
description: 'BANC v888 mitochondrion to host neuron, created by Noah Pettit: 39,388,244 mitochondria
  with host_root_id (v888), host_share and confidence (high is 0.6 or more), centroid and bounding box.
  Use host_root_id, not the CAVE mitochondria_v1 root. Methods, "Mitochondria detection and to-neuron
  mapping".'
categories:
- Data
directoryLabel: dcv_data/derived/mitochondria
restrict: false
tabIngest: false
---

# banc_mito_hosts_v888.parquet

## Purpose

The neuron that holds each BANC mitochondrion. Created by Noah Pettit (Harvard Medical School). BANC's neuron segmentation leaves each mitochondrion, with a rim of about 50 nm, as a small segment of its own, so the root under a mitochondrion's centroid (the CAVE `mitochondria_v1` table) names the right neuron for only about 6% of mitochondria. This table gives the host neuron instead. The paper uses it for mitochondria per cable and for DCV placement relative to mitochondria (Methods, "Mitochondria detection and to-neuron mapping").

## Provenance

Built 2026-10-05 by Noah Pettit (`scripts/banc_mito/build_mito_hosts.py`, mito_demix at 26881ce6), from the Zetta v1 mitochondrion segmentation of 2025-04-23 (`gs://zetta_lee_fly_cns_001_mito/250423_mito/seg`), the BANC watershed at 32 x 32 x 45 nm and the chunkedgraph at materialization 888 (timestamp 2026-04-16). The host is the most common other segment in a 0 to 96 nm band around the mitochondrion. A mitochondrion's own segment is its host only if that segment surrounds at least 2 other mitochondria. Agreement with a 16 nm root-level reference is 95.7%. Counts: 39,388,244 mitochondria; confidence high 32,629,266, medium 2,861,659, low 3,542,598, none 354,721; 7,117,237 hosts; 24,821,922 mitochondria in annotated neurons. The build record is `banc_mito_hosts_v888_provenance.json`.

## Schema

| column | type | unit | meaning |
|---|---|---|---|
| `mito_id` | int64 | id | CAVE `mitochondria_v1` id, the label in the mitochondrion segmentation. |
| `size_vox16` | int64 | voxels | Size in 16 x 16 x 45 nm voxels. |
| `volume_um3` | float32 | um^3 | Volume. |
| `centroid_x_vox16, centroid_y_vox16, centroid_z_vox16` | float32 | voxels | Centroid in 16 x 16 x 45 nm voxels, BANC space. |
| `centroid_x_um, centroid_y_um, centroid_z_um` | float32 | um | Centroid in um, BANC space (the frame of the BANC DCV detections). |
| `bbox_bx_vox16 ... bbox_ez_vox16` | int32 | voxels | Bounding box begin (`b`) and end (`e`, exclusive) on x, y, z. |
| `host_root_id` | int64 | id | Host neuron, BANC v888 root. 0 when none was found. USE THIS COLUMN to join to neurons. |
| `host_share` | float32 | share, 0 to 1 | Share of the band held by the host, excluding the mitochondrion's own segment. A calibrated confidence: agreement 99.4% at 0.8 or more, 98.6% at 0.6 to 0.8, 93.9% at 0.4 to 0.6, 75% below 0.4. |
| `confidence` | category |  | `high` (host_share 0.6 or more), `medium` (0.4 to 0.6), `low` (below 0.4), `none`. |
| `runner_up_root_id, runner_up_share` | int64, float32 | id, share | The second-best neighbour. |
| `own_root_id` | int64 | id | The segment under the mitochondrion itself, usually its own small segment. Not the host. |
| `merged` | bool |  | TRUE when the own segment is the host. |
| `escalated` | bool |  | TRUE when the vote used every band supervoxel. |
| `n_band_svs` | int32 | supervoxels | Supervoxels in the band. |
| `path` | category |  | `32`; `big32` for long mitochondria; `16up` for specks voted at 16 nm. |
| `status` | category |  | `ok`, or `truncated` (768, at the edge of the volume). |
| `cell_type, cell_sub_class, cell_class, super_class, region, side, hemibrain_cell_type, proofread` | string |  | BANC v888 metadata of the host. |
| `in_banc_meta` | bool |  | TRUE when the host is an annotated neuron. |

## Usage

```r
library(arrow); library(dplyr)
x <- open_dataset("banc_mito_hosts_v888.parquet") |>
  mutate(host_root_id = cast(host_root_id, string())) |>
  filter(host_root_id == "720575941472733451") |> collect()
```

```python
import pyarrow as pa, pyarrow.dataset as ds
t = ds.dataset("banc_mito_hosts_v888.parquet").to_table(filter=ds.field("host_root_id") == 720575941472733451)
x = t.set_column(t.schema.get_field_index("host_root_id"), "host_root_id", t["host_root_id"].cast(pa.string())).to_pandas()
```

## Notes and limits

`host_root_id` is int64 and BANC ids fit; cast to text before a join with tables that hold ids as text. BANC ids are v888 root ids (`banc_888_id` in `banc_888_meta.feather`). The column `root_id` of that metadata table is the live root, which is not the v888 id. 

- Never join on `own_root_id` or on the CAVE `mitochondria_v1` root.
- Filter `confidence == "high"` and `status == "ok"` for analyses sensitive to misassignment; the paper does.
- Hosts are as good as the v888 proofreading: a mitochondrion inside an unproofread fragment is assigned to that fragment (`in_banc_meta` FALSE).
- 354,721 mitochondria (0.9%) have no host.
- BANC mitochondria are smaller and more numerous than in other volumes, so compare volume fractions, not counts, across datasets.
- Credit: Noah Pettit created this table. He is listed as a contributor to this deposit; cite the deposit and name him when you use it.
