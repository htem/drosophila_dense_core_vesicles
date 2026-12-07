---
filename: dcv_ground_truth_fafb_soma.zip
size_bytes: null
size_human: 2.21 GB
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: Zarr name
description: '419 hand-annotated FAFB soma EM cutouts as Zarr, zipped: EM at volumes/em and annotation
  at volumes/dcv_annot, indexed (z, y, x). A wider set of annotated FAFB somata, 415 holding data. The
  detector behind these detections trained on the 46 cutouts in dcv_ground_truth_fafb_soma_relabeled.zip
  and the 8 in dcv_ground_truth_fafb_cell.zip, not on this set. Serves Figure S1 and Methods, "DCV ground
  truth and detection". Annotated in webKnossos by the authors.'
categories:
- Data
directoryLabel: dcv_ground_truth
restrict: false
tabIngest: false
---

# dcv_ground_truth_fafb_soma.zip

## Purpose

These cutouts are the hand annotations behind the detector, so a reader can retrain it or score another. Terms are defined in the glossary in `README.md`.

## Provenance

The authors labeled every DCV pixel in webKnossos and wrote the Zarr volumes. Annotation guidelines are in Methods S1 (dcv_data/derived/supplemental_information/methods_s1_dcv_annotation_guide.pdf). A wider set of annotated FAFB somata, 415 holding data. The detector behind these detections trained on the 46 cutouts in dcv_ground_truth_fafb_soma_relabeled.zip and the 8 in dcv_ground_truth_fafb_cell.zip, not on this set. Tracking tables are in the dcv_gt/ folder of github.com/htem/drosophila_dense_core_vesicles.

## Schema

One Zarr per cutout, 6 sections (`em_zctx` 8) of variable in-plane size. 415 hold data; `dcvsoma0021`, `015`, `034` and `093` are empty directories, voxel size 8 x 8 x 40 nm. All arrays are indexed (z, y, x).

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
- Tracking table: `fafb/fafb_soma_dcv_original_full_set.csv` in dcv-gt.
- For training or scoring against the paper's detector, use `dcv_ground_truth_fafb_soma_relabeled.zip`.
- These cutouts contain FAFB EM, released under CC BY-NC 4.0. Those images keep that license. Our annotations are under the deposit's CC BY 4.0.
