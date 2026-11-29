# `data/`

Cloning the repository gives the small derived tables the figures read. The large inputs (connectome exports, DCV
detections, single-cell atlases) are not tracked: `python/fetch_data.py` fetches each one when a script needs it.

## Getting the inputs

`settings/data_sources.csv` lists every connectome and DCV input with its size, md5 and where it can come from.
`python/fetch_data.py` resolves one file at a time and uses the first route that works, warning about each one it
skips:

1. a local copy (under `data_root`, then the row's `local_path`);
2. the exports bucket on GCS, if application-default credentials can read it;
3. this paper's Dataverse deposit, doi:10.7910/DVN/AJTJKJ;
4. the BANC Dataverse deposit, doi:10.7910/DVN/7WTH1N;
5. a public URL holding the same bytes.

```sh
python3 python/fetch_data.py --for R/analysis/cns_network_dcv_richness.R        # what one script reads
python3 python/fetch_data.py --for R/analysis/cns_network_dcv_richness.R --get  # and fetch it
python3 python/fetch_data.py --routes                                           # where each file would come from
```

Every download is checked against its md5. A table deposited in parts (`_partNN.parquet`) is downloaded into one
folder that arrow and pyarrow read as one table; a zarr store deposited as zips is unzipped into one store. In R,
`dcv_source_file("<file>")` returns the local path and `dcv_fetch_for("<script>", get = TRUE)` fetches a script's
inputs.

Single-cell atlases are not re-hosted. `settings/single_cell_sources.csv` lists them; `--for ... --get` fetches the
public ones from GEO or Zenodo, and stops on a file that is not public with a note saying whom to contact.

## Per-machine paths

Copy `private/paths.example.csv` to `private/paths.csv` (gitignored) and set each key to your own location:
`data_root` (the local cache of fetched files), the single-cell roots, sibling repositories and the full-start-up
resources. A `DCV_<KEY>` environment variable overrides a key. Scripts read keys with `dcv_path("key")` and
`dcv_ext("key", "file")` in R, and `dcv_path()` in python; no script holds an absolute path. API keys go in
`private/keys.csv` (template `private/keys.csv.example`).

## Provenance

[`PROVENANCE.tsv`](PROVENANCE.tsv) has one row for every tracked file a figure or `R/text/numbers.R` reads, naming the
script that produced it or, for an external file, where to fetch it again. Check it with:

```sh
python3 python/checks/check_provenance.py
```

## What is tracked

| Folder | Contents |
|---|---|
| top level | the thresholds every figure shares (`peptidergic_threshold.rds`/`.json`, `cell_dcv_threshold*.rds`, `dcv_vesicle_size.rds`, `afferent_wiring_soma_thresholds.csv`) |
| `ground_truth/` | DCV ground truth: `ground_truth.csv`, `ground_truth_fafb_v2.csv`, and `dcv_detection_manual_review/` (by-eye DCV assessments of somata) |
| `banc/`, `fafb/`, `manc/` | per-neuron and per-cell-type summaries by dataset |
| `derived/<analysis>/` | tables this repository's scripts compute, one folder per analysis, e.g. `dcv_appearance/` (per-type DCV summaries, DCV appearance classes and the figure 2 tables), `clusters/` (BANC neuron clusters and their names), `vignettes/` (circuit tables for the vignette panels), `al/`, `sifa/`, `optic_lobe/`, `peptide_receptor_reach/`, `dcv_split/` (cell types split by DCV density), `supplemental_data/` (the supplemental data tables), `lm_images/` (index of the light-microscopy crops) |
| `single_cell/` | tables derived from single-cell transcriptomes; `cachero_et_al_2026/` holds the tables `dcv_ext("cachero_et_al_2026", ...)` finds when no `cachero_root` is set |
| `external/` | other people's files kept as they are: `Neuropeptide_meta.xlsx` (FlyBase neuropeptide table), `literature/` (tables transcribed from papers), `meet_galleries/` (light-microscopy neuropeptide galleries), `go/` (GO annotation) |
| `private/` | templates for the gitignored per-machine files |

## Size

Never commit a file over 50 MB (GitHub rejects over 100 MB at push). Large regenerable data is gitignored with a
rebuild recipe; a small derived table a figure reads is tracked, with its `PROVENANCE.tsv` row in the same commit.
