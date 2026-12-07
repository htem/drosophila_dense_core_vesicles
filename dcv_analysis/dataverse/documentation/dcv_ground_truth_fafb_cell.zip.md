---
filename: dcv_ground_truth_fafb_cell.zip
size_bytes: 76286621
size_human: 76.3 MB
md5: d42b9d254ab9f21f36757985174c7cd3
nrows: null
ncols: null
content_type: application/zip
id_columns: Zarr name
description: '8 hand-annotated FAFB whole-cell EM cutouts as Zarr, zipped: EM at volumes/em and annotation
  at volumes/dcv_annot, indexed (z, y, x). With the 46 FAFB soma cutouts, trains and tests the FAFB detector
  (Methods: 46 + 8). Serves Figures 1 and S1 and Methods, "DCV ground truth and detection". Annotated
  in webKnossos by the authors.'
categories:
- Data
directoryLabel: dcv_data/ground_truth
restrict: false
tabIngest: false
---

# dcv_ground_truth_fafb_cell.zip

## Purpose

These cutouts are the hand annotations behind the detector, so a reader can retrain it or score another. Terms are defined in the glossary in `README.md`.

## Provenance

The authors labeled every DCV pixel in webKnossos and wrote the Zarr volumes. Annotation guidelines are in Methods S1 (dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf). With the 46 FAFB soma cutouts, trains and tests the FAFB detector (Methods: 46 + 8). Tracking tables are in the dcv_gt/ folder of github.com/htem/drosophila_dense_core_vesicles.

## Schema

One Zarr per cutout, 100 x 325 x 325 (`001` to `005`), 100 x 500 x 500 (`008`), 12 x 500 x 500 (`006`, `007`), voxel size 8 x 8 x 40 nm. All arrays are indexed (z, y, x).

| array | meaning | dtype |
|---|---|---|
| `volumes/em` | Grayscale EM. | uint8 |
| `volumes/dcv_annot` | DCV annotation, size-filtered at 6.25 px (50 nm) or more. | uint8 |

## Usage

```r
library(reticulate)
zarr <- import("zarr")
v <- zarr$open("fafbdcvsyn001.zarr", mode = "r")
em <- v[["volumes"]][["em"]][["get_basic_selection"]]()
```

```python
import zarr, numpy as np
v = zarr.open("fafbdcvsyn001.zarr", mode="r")["volumes"]
em = v["em"][:]            # (z, y, x) uint8
annot = np.asarray(v["dcv_annot"][:]) > 0
```

## Related files

- github.com/htem/drosophila_dense_core_vesicles, dcv_gt/: per-cutout tables (`fafb/`).
- github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/): training code.
- `dcv_unet_checkpoints.zip`: the trained detector weights.
- Methods S1 (annotation guidelines): dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf.

## Notes

- Position of a cutout in its source volume: see README, "From ground truth to the EM".
- The whole field of view is annotated, so every voxel is scored. There is no `cell_seg`.
- Per-volume status is in `fafb/fafb_whole_cell_dcv_ground_truth.csv` in dcv-gt.
- These cutouts contain FAFB EM, released under CC BY-NC 4.0. Those images keep that license. Our annotations are under the deposit's CC BY 4.0.
