---
filename: supplemental_information_2.pdf
size_bytes: null
size_human: about 126 MB
md5: null
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Supplemental Information 2: morphology and DCVs of each of the 1,985 DCV-rich cell types
  in BANC, one tile per type, on 34 pages. Producer: R/figures/si_dcv_rich_gallery.R, O2 cluster script si_gallery_run.sh,
  python/manuscript/si_gallery_pdf.py.'
categories:
- Documentation
directoryLabel: dcv_data/derived/supplemental_information
restrict: false
tabIngest: false
---

# supplemental_information_2.pdf

## Purpose

This PDF lets a reader look at any DCV-rich BANC cell type: its anatomy, where its DCVs lie, and what they look like in EM. Terms are defined in the glossary in `README.md`.

## Provenance

Tiles drawn by `R/figures/si_dcv_rich_gallery.R` and run by `O2 cluster script si_gallery_run.sh`; `python/manuscript/si_gallery_pdf.py` binds them. Input: `banc_888_cell_dcv_v2.parquet`, `banc_888_cell_dcv_np_class.parquet`, `banc_888_cell_dcv_compartments.parquet`, BANC meshes and BANC EM.

## Schema

A PDF of 1,985 tiles on 34 pages. Order: intrinsic (1,829), then efferent (119), then afferent (37) neurons, each by descending DCV density (soma median, or axonal median for types called on the axonal cut).

Each tile has a subtitle (super class, percentile of the type's DCV density, median DCV count, known neuropeptides); a main view of the member neuron with the most whole-cell detections (gray) and its DCVs outside the placement classes enriched in DCV-poor neurons (amber); an inset of all neurons of the type, colored by depth; and 9 of those DCVs at 4 nm in a 256 nm field, with a 100 nm bar.

## Usage

Not a table. Open it in a PDF viewer.

## Related files

- `supplemental_data_file_3.csv`: the list of DCV-rich types.
- `banc_888_cell_dcv_np_class.parquet`: the class call behind the amber dots.

## Notes

- Dot opacity is set per view by crowding, so it does not compare across tiles.
- The view is cropped to the neuron's cable inside the neuropil and its soma, so cable outside the neuropil may run off the view.
- In EM crops, pixels within the mask dilated by 24 nm are EM; the rest is blurred (Gaussian sigma 12 nm).
- 127 MB, 34 pages.
