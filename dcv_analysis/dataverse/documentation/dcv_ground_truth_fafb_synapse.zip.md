---
filename: dcv_ground_truth_fafb_synapse.zip
size_bytes: null
size_human: UNKNOWN
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: Zarr name
description: 'All 29 FAFB whole-cell annotation volumes as Zarr, zipped: the 8 cutouts in dcv_ground_truth_fafb_cell.zip
  with their 4 nm and full-depth forms, 3 cutouts in progress, and a sparser annotation of the same EM.
  EM at volumes/em and annotation at volumes/dcv_annot, indexed (z, y, x). Methods, "DCV ground truth
  and detection". Annotated by the authors.'
categories:
- Data
directoryLabel: dcv_ground_truth
restrict: false
tabIngest: false
---

# dcv_ground_truth_fafb_synapse.zip

## Purpose

These volumes are the full working set of FAFB annotation outside the cell body, for a reader who wants to compare annotation versions or resolutions. To retrain the detector, use `dcv_ground_truth_fafb_cell.zip`. Terms are defined in the glossary in `README.md`.

## Provenance

Annotated in webKnossos and written to Zarr by the authors. Per-volume status is in `fafb/fafb_whole_cell_dcv_ground_truth.csv` at github.com/htem/drosophila_dense_core_vesicles (dcv_gt/).

## Schema

29 Zarr directories, indexed (z, y, x).

| Zarr names | arrays (uint8 unless noted) | shape (z, y, x) | voxel (nm) | what it is |
|---|---|---|---|---|
| `fafbdcvsyn001`-`005` | `volumes/em`, `volumes/dcv_annot`, `volumes/dcv_annot_original` | 100 x 325 x 325 | 8 x 8 x 40 | Denser annotation, size-filtered. The first 5 of the cutouts in `dcv_ground_truth_fafb_cell.zip`. |
| `fafbdcvsyn001_4nm`-`005_4nm` | `volumes/em`, `volumes/dcv_annot` | 100 x 650 x 650 | 4 x 4 x 40 | The same cutouts at 4 nm. |
| `fafbdcvsyn006`, `007` | `volumes/em`, `volumes/dcv_annot`, `volumes/dcv_annot_original`, `volumes/dcv_pred` (uint32) | 12 x 500 x 500 | 8 x 8 x 40 | Sections 0-11, revised. `dcv_pred` holds model output. |
| `fafbdcvsyn006_full100`, `007_full100` | As above | 100 x 500 x 500 | 8 x 8 x 40 | The full 100 sections of those cutouts. Only sections 0-11 were revised. |
| `fafbdcvsyn008` | `volumes/em`, `volumes/dcv_annot`, `volumes/dcv_annot_original` | 100 x 500 x 500 | 8 x 8 x 40 | The expert reference. |
| `fafbdcvsyn009`-`011` | `volumes/em`, `volumes/dcv_annot` | 100 x 500 x 500 | 8 x 8 x 40 | Annotation in progress. Not used by the paper. |
| `fafbsyn001_sg_h5`-`005_sg_h5` | `volumes/em`, `volumes/dcv_annot` | 100 x 325 x 325 | 8 x 8 x 40 | A sparser annotation of the same EM, resampled from 4 nm. |
| `fafbsyn001_sg_h5_4nm`-`005_sg_h5_4nm`, `fafbsyn005_sg` | `volumes/em`, `volumes/dcv_annot` | 100 x 650 x 650 | 4 x 4 x 40 | The sparser annotation at 4 nm. |

## Usage

```r
# Python is simplest for Zarr
zarr <- reticulate::import("zarr")
v <- zarr$open("fafbdcvsyn001.zarr", mode = "r")
```

```python
import zarr, numpy as np
v = zarr.open("fafbdcvsyn001.zarr", mode="r")["volumes"]
em = v["em"][:]
annot = np.asarray(v["dcv_annot"][:]) > 0
```

## Related files

- `dcv_ground_truth_fafb_cell.zip`: the 8 cutouts the paper counts.
- github.com/htem/drosophila_dense_core_vesicles (dcv_gt/): tracking tables.
- `dcv_unet_checkpoints.zip`: trained weights.

## Notes

- The 8 cutouts in Methods are `fafbdcvsyn001`-`008`, in `dcv_ground_truth_fafb_cell.zip`.
- The dense and sparse annotations are not interchangeable. A model trained against one scores poorly against the other, so state which you use.
- `volumes/dcv_annot_original` is the annotation before size filtering at 6.25 px (50 nm).
- Position of a cutout in its source volume: see README, "From ground truth to the EM".
- These cutouts contain FAFB EM, released under CC BY-NC 4.0. Those images keep that license. Our annotations are under the deposit's CC BY 4.0.
