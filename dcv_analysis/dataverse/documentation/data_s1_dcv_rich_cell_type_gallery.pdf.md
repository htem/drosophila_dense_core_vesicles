---
filename: data_s1_dcv_rich_cell_type_gallery.pdf
size_bytes: 116565214
size_human: 116.6 MB
md5: 51b9553837be1ef1252dc62ee0a0f204
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: 'Data S1. Morphology and DCVs of every DCV-rich cell type in BANC (1,834), one tile per cell
  type, on 32 pages, with the NP-DCVs of one neuron per type. Related to Figure 2. Producer: R/figures/si_dcv_rich_gallery.R,
  O2 cluster script si_gallery_run.sh, python/manuscript/si_gallery_pdf.py.'
categories:
- Documentation
directoryLabel: dcv_data/derived/supplemental_information
restrict: false
tabIngest: false
---

# data_s1_dcv_rich_cell_type_gallery.pdf

## Purpose

This PDF lets a reader look at any DCV-rich BANC cell type: its anatomy, where its NP-DCVs lie, and what they look like in EM. Terms are defined in the glossary in `README.md`.

## Provenance

Tiles drawn by `R/figures/si_dcv_rich_gallery.R` and run by `O2 cluster script si_gallery_run.sh`; `python/manuscript/si_gallery_pdf.py` binds them. Input: the BANC whole-cell detections, the NP-DCV call (`banc_888_cell_dcv_triage_call.parquet`), the per-detection compartments, BANC meshes and BANC EM.

## Schema

A PDF of 1,834 tiles on 32 pages. Order: intrinsic (1,686), then efferent (115), then afferent (33) neurons, each by descending DCV density (soma NP-DCV median, or axonal median for types called on the axonal cut).

Each tile has a subtitle (super class, percentile of the type's soma NP-DCV density among the type medians of every BANC cell type or, for afferents, axonal DCV density, median DCV count, known neuropeptides; all on the neurons of `table_s1_banc_888_neuron_dcv.csv`, whose `dcv_rich` call they restate); a main view of the member neuron with the most whole-cell detections (gray) and its NP-DCVs (amber; DCVs the triage network calls neuropeptidergic); an inset of all neurons of the type, colored by depth; and 9 NP-DCVs at 4 nm in a 256 nm field, with a 100 nm bar.

## Usage

Not a table. Open it in a PDF viewer.

## Related files

- `table_s1_banc_888_neuron_dcv.csv`: `dcv_rich`, the call that picks the tiles (cell types that read TRUE, connectivity subtypes pooled).
- `table_s3_cell_type_census.csv`: the census of cell types.

## Notes

- Dot opacity is set per view by crowding, so it does not compare across tiles.
- The view is cropped to the neuron's cable inside the neuropil and its soma, so cable outside the neuropil may run off the view.
- In EM crops, pixels within the mask dilated by 24 nm are EM; the rest is blurred (Gaussian sigma 12 nm).
- 117 MB, 32 pages.
