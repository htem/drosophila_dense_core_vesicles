---
filename: primary_neurite_skeletons.zip
size_bytes: 130037032
size_human: 130.0 MB
md5: 933e5c40532c1e3d3c0e951393537f89
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: '148 re-rooted skeletons as SWC, 17 BANC and 131 FAFB, with a primary neurite path labeled
  7, for DCV-rich neurons whose split skeleton had no primary neurite label. Read by the per-detection
  compartment tables. Members are trunks/banc/<root id>.swc and trunks/fafb/<root id>.swc. Producers:
  O2 cluster script skeletor_only/rebuild_trunks.py, O2 cluster script fig2_final/write_trunks.py.'
categories:
- Data
directoryLabel: dcv_data/derived/compartments
restrict: false
tabIngest: false
---

# primary_neurite_skeletons.zip

## Purpose

These skeletons show the path used as a primary neurite for neurons whose split skeleton has none. Terms are defined in the glossary in `README.md`.

## Provenance

Producers `O2 cluster script skeletor_only/rebuild_trunks.py` (BANC) and `O2 cluster script fig2_final/write_trunks.py` (FAFB). Skeletons are re-rooted at the nucleus by `O2 cluster script fig2_final/pn_prepare.py`. The path comes from `pn_path.R` after pruning twigs under 5 um, with `hemibrainr::primary_neurite`. Neurons not rooted on a soma are left out.

## Schema

A zip with `trunks/banc/<root_id>.swc` and `trunks/fafb/<root_id>.swc`: 17 and 131 files. The other BANC neurons carry a primary neurite label in their own split skeleton.

Each file is a space-separated SWC with no header. Columns: node id, label (7 on the path, otherwise the skeleton's own label), x, y, z (nm), radius (nm), parent id (-1 at the root).

## Usage

```r
x <- read.table("trunks/fafb/720575940620823828.swc", col.names = c("n", "label", "x", "y", "z", "radius", "parent"))
```

```python
import pandas as pd
x = pd.read_csv("fafb/720575940620823828.swc", sep=" ", header=None, names=["n", "label", "x", "y", "z", "radius", "parent"])
```

## Related files

- `fafb_783_cell_dcv_primary_neurite.parquet`: FAFB detections labeled on these skeletons.
- `banc_888_cell_dcv_compartments.parquet`: BANC labels already use them.

## Notes

- BANC coordinates are BANC nm; FAFB coordinates are FlyWire (FAFB14.1) nm.
- The file name is the neuron's root id.
- The path covers about half of the primary neurite.
