---
filename: figures.zip
size_bytes: 339623604
size_human: 339.6 MB
md5: 29ebffdfda7690915d700f0504d0c0ef
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Assembled figure pages, their panels and sidecars, and the light microscopy images under
  figures/figure_1/links/manual/ and figures/figure_2/links/manual/. Producer: build_paper.sh in the code
  repository.'
categories:
- Data
directoryLabel: dcv_data/derived/figures
restrict: false
tabIngest: false
---

# figures.zip

## Purpose

This archive holds the figures themselves and each panel on its own, so a reader can reuse a panel or check a legend against a drawn number. Terms are defined in the glossary in `README.md`.

## Provenance

Written by `build_paper.sh` and the panel scripts in the code repository.

## Schema

A zip, about 0.34 GB, laid out as `figures/figure_N/`. `figure_N.pdf` and `figure_SN.pdf` are the pages. `figure_N.txt` collects the panel text. `links/<name>.png/pdf` are draft panels; `links/<name>_main.png/pdf` are the versions on the page. `links/<name>.labs.tsv` holds a panel's title and subtitle. `links/<name>_stats.txt` holds its statistics where present.

## Usage

Not a table.

## Related files

- `figure_inputs.zip`: the tables behind the panels.
- `numbers.csv`: the quoted statistics.

## Notes

- Each panel's file name is its stable identifier.
- Panels with FAFB EM show images released under CC BY-NC 4.0. Those images keep that license.
