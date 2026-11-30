# `data/single_cell/` (gitignored)

This folder holds caches derived from published single-cell atlases: per-cell, pseudobulk and per-type expression
tables. They re-host other people's expression data, so they are not tracked. Only this README is.

To rebuild them, fetch the atlases (`python3 python/fetch/fetch_single_cell_atlases.py --execute`, accessions in
`data/sources/single_cell_sources.csv`) and run the producer that `data/PROVENANCE.tsv` names for each table (rows whose
note begins "UNTRACKED since 2026-11-30"). The Allen et al. (2026) processed objects are not public, so the tables
built from them can be rebuilt only with the authors' files.

Our own statistics computed from these tables (detection rates, correlations, gene scans, tests) are tracked in
`data/derived/single_cell/`.
