---
filename: dcv_ground_truth_banc_cell.zip
size_bytes: 57694700
size_human: 57.7 MB
md5: 113d8840102513eca7ea66b9d41fcf32
nrows: null
ncols: null
content_type: application/zip
id_columns: Zarr name
description: '4 hand-annotated BANC whole-cell EM cutouts as Zarr, zipped: EM at volumes/em and annotation
  at volumes/dcv_annot, indexed (z, y, x). With the 46 BANC soma cutouts, trains and tests the BANC detector
  (Methods: 46 + 4). Serves Figures 1 and S1 and Methods, "DCV ground truth and detection". Annotated
  in webKnossos by the authors.'
categories:
- Data
directoryLabel: dcv_data/ground_truth
restrict: false
tabIngest: false
---

# dcv_ground_truth_banc_cell.zip

## Purpose

These cutouts are the hand annotations behind the detector, so a reader can retrain it or score another. Terms are defined in the glossary in `README.md`.

## Provenance

The authors labeled every DCV pixel in webKnossos and wrote the Zarr volumes. Annotation guidelines are in Methods S1 (dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf). With the 46 BANC soma cutouts, trains and tests the BANC detector (Methods: 46 + 4). Tracking tables are in the dcv_gt/ folder of github.com/htem/drosophila_dense_core_vesicles.

## Schema

One Zarr per cutout, 30 x 600 x 600 (`000`, `001`), 10 x 600 x 600 (`002`, `003`), voxel size 8 x 8 x 45 nm. All arrays are indexed (z, y, x).

| array | meaning | dtype |
|---|---|---|
| `volumes/em` | Grayscale EM. | uint8 |
| `volumes/dcv_annot` | DCV annotation, size-filtered at 6.25 px (50 nm) or more. | uint8 |
| `volumes/em_zctx` | The same block with 1 section of context either side. | uint8 |

## Usage

```r
library(reticulate)
zarr <- import("zarr")
v <- zarr$open("bancdcvsyn000.zarr", mode = "r")
em <- v[["volumes"]][["em"]][["get_basic_selection"]]()
```

```python
import zarr, numpy as np
v = zarr.open("bancdcvsyn000.zarr", mode="r")["volumes"]
em = v["em"][:]            # (z, y, x) uint8
annot = np.asarray(v["dcv_annot"][:]) > 0
```

## Related files

- github.com/htem/drosophila_dense_core_vesicles, dcv_gt/: per-cutout tables (`banc/`).
- github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/): training code.
- `dcv_unet_checkpoints.zip`: the trained detector weights.
- Methods S1 (annotation guidelines): dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf.

## Notes

- Position of a cutout in its source volume: see README, "From ground truth to the EM".
- The whole field of view is annotated, so every voxel is scored. There is no `cell_seg`.
- Per-volume details are in `banc/banc_whole_cell_dcv_ground_truth.csv` in dcv-gt.
