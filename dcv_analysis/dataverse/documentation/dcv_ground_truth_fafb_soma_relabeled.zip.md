---
filename: dcv_ground_truth_fafb_soma_relabeled.zip
size_bytes: 383009783
size_human: 383.0 MB
md5: cf870660e6633bd740e89578731d60a0
nrows: null
ncols: null
content_type: application/zip
id_columns: Zarr name
description: '46 hand-annotated FAFB soma EM cutouts as Zarr, zipped: EM at volumes/em and annotation
  at volumes/dcv_annot, indexed (z, y, x). With the 8 FAFB whole-cell cutouts, trains and tests the FAFB
  detector (Methods: 46 + 8). Serves Figures 1 and S1 and Methods, "DCV ground truth and detection". Annotated
  in webKnossos by the authors.'
categories:
- Data
directoryLabel: dcv_data/ground_truth
restrict: false
tabIngest: false
---

# dcv_ground_truth_fafb_soma_relabeled.zip

## Purpose

These cutouts are the hand annotations behind the detector, so a reader can retrain it or score another. Terms are defined in the glossary in `README.md`.

## Provenance

The authors labeled every DCV pixel in webKnossos and wrote the Zarr volumes. Annotation guidelines are in Methods S1 (dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf). With the 8 FAFB whole-cell cutouts, trains and tests the FAFB detector (Methods: 46 + 8). Tracking tables are in the dcv_gt/ folder of github.com/htem/drosophila_dense_core_vesicles.

## Schema

One Zarr per cutout, 6 sections (`em_zctx` 8), in-plane 456 to 1254 px, voxel size 8 x 8 x 40 nm. All arrays are indexed (z, y, x).

| array | meaning | dtype |
|---|---|---|
| `volumes/em` | Grayscale EM, the 6 annotated sections. | uint8 |
| `volumes/em_zctx` | The same block with 1 section of context either side (8 sections). | uint8 |
| `volumes/dcv_annot` | DCV annotation. | uint8 |
| `volumes/cell_seg` | Soma mask. Labels are valid only inside it. | bool or uint8 |

## Usage

```r
library(reticulate)
zarr <- import("zarr")
v <- zarr$open("dcvsoma115.zarr", mode = "r")
em <- v[["volumes"]][["em"]][["get_basic_selection"]]()
```

```python
import zarr, numpy as np
v = zarr.open("dcvsoma115.zarr", mode="r")["volumes"]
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
- Threshold `dcv_annot` and `cell_seg` with `> 0`. The two connectomes encode them differently.
- Only voxels inside `cell_seg` are annotated. Vesicles in neighboring cells are unlabeled, so scoring outside the mask invents false positives.
- Annotations are binary masks with no per-vesicle ids. We split touching vesicles by watershed at 16 nm.
- The Zarr name (`dcvsomaN`) is the key to `wk_id` in `fafb/fafb_soma_dcv_ground_truth_reannotated.csv` in dcv-gt. All 46 volumes have annotated pixels.
- Soma scores were cross-validated over five folds.
- These cutouts contain FAFB EM, released under CC BY-NC 4.0. Those images keep that license. Our annotations are under the deposit's CC BY 4.0.
