# Analysis code for the DCV preprint

This folder holds the code that builds every figure panel, assembled page and quoted number in *Dense core vesicles
map neuropeptide signaling across the fly brain-and-cord* (Azatian, Delgado et al. 2026). The inputs are
dense core vesicles (DCVs) detected in two *Drosophila* electron microscopy connectomes, FAFB v783 (adult female brain)
and BANC v888 (brain and nerve cord).

## Setup

- **R 4.2.1** with the CRAN, Bioconductor and GitHub packages listed in `DEPENDENCIES.md`.
- **Python 3.12** in a virtual environment; the `pip install` line is in `DEPENDENCIES.md`. Set `DCV_PYTHON` if the
  environment's `python3` is not first on the PATH.
- **Google Cloud credentials** for the DCV and connectome exports: `gcloud auth application-default login`. Without
  them, `python/fetch/fetch_data.py` falls back to the Dataverse deposits.

## Settings you provide

Copy `settings/paths.example.csv` to `data/private/paths.csv` (gitignored) and set each key to a folder on your
machine. An environment variable `DCV_<KEY>` overrides a key.

| key | points to |
|---|---|
| `data_root` | local cache of the connectome and DCV exports (default `data/`) |
| `singlecell_root` | parent folder of the published single-cell atlases |
| `cachero_root`, `allen_root`, `aso_root` | the Cachero et al. 2026, Allen et al. 2026 and Aso et al. 2019 atlases |
| `fly_cell_atlas` | the Aging Fly Cell Atlas h5ad files (GSE218661) |
| `np_ground_truth` | the drosophila_neuropeptides repository (neuropeptide ground truth) |
| `nt_ground_truth` | the drosophila_neurotransmitters repository (neurotransmitter ground truth) |
| `cell_functions_root` | the drosophila_cell_functions vault (cell-type synonyms and light-microscopy evidence) |
| `connectome_agents`, `dcv_segmentation` | the connectome-agents and dcv-segmentation repositories |
| `hemibrainr_data`, `connectomes_dir` | hemibrainr's data and the SQLite skeleton databases, for mesh and anatomy panels only |
| `optic_dimm_genes_npz` | one per-cell optic-lobe table read by `python/single_cell/dimm_optic_test.py` (not public) |

`settings/keys.example.csv` becomes `data/private/keys.csv` only if you push numbers to a Google Sheet. `BANCTABLE_TOKEN`
gives `bancr` its SeaTable access, needed only when the versioned BANC annotations cannot be read.

Environment variables the build reads:

| variable | effect |
|---|---|
| `DCV_SERIAL=1` | run the stage-4 panel builders one after another |
| `DCV_S4_JOBS` | number of stage-4 builder groups run at once (default 3) |
| `DCV_ASSEMBLY_ONLY=1` | assemble pages from saved panels without loading the connectome tables |
| `DCV_NO_META_CACHE=1` | load the connectome tables from source, not from the local cache |
| `DCV_NUMBERS_NO_SHEET=1` | write `numbers.csv` and leave the Google Sheet untouched |
| `DCV_MESH_CACHE` | folder that keeps downloaded neuron meshes between builds |
| `DCV_SSL_DATA1` | folder holding the large per-detection inputs (detection tables, NP flag files) |

## Layout

```
R/startup/        package loading, data loaders, colors, theme and panel saving
R/process/        expensive computations cached to data/ (thresholds, influence, embeddings)
R/analysis/       tables the panels read
R/figures/        panels_<analysis>.R builders; assemble_manuscript.R lays out most pages
R/text/           numbers.R, every number quoted in the paper
python/<package>/ analyses by topic (presynapse, connectivity, influence, cytonemes, dcv_appearance,
                  single_cell, em_panels, vignettes); process/ builds committed tables, page_assembly/
                  draws Figure 2's pages, fetch/ gets inputs, common/ holds shared helpers
python/checks/    consistency checks run before the build
settings/         palette, display labels, analysis parameters and the *.example.csv templates
data/reference/   curated tables (gene panels, modulator classes, marker lists)
data/thresholds/  the fitted DCV-rich thresholds
data/ground_truth/ manual DCV assessments and review samples
data/derived/     everything this code computes, by topic
data/derived/codex/  per-neuron DCV scores in the format FlyWire Codex reads (also at gs://brain-and-nerve-cord_exports/dcv/)
data/banc, data/fafb  per-dataset tables built from the exports
data/sources/     every external input and where to get it
figures/          built pages, draft legends and panels (links/); panel_producers.tsv
manuscript/preprint/  numbers.csv, the Doc number-link script, the PDF builder and the PDF
dataverse/        manifest and documentation for the data deposit
tests/            unit tests
```

`data/PROVENANCE.tsv` names the producer of every tracked input, and `figures/panel_producers.tsv` names the script
behind every panel.

## Remote data

- **DCV predictions and connectome exports** on Google Cloud Storage (`gs://brain-and-nerve-cord_exports/dcv/`,
  `gs://brain-and-nerve-cord_exports/processed_data/`). `data/sources/data_sources.csv` gives each file's location,
  size and md5; `python3 python/fetch/fetch_data.py --for <script>` fetches what one script reads.
- **The data deposit** on Harvard Dataverse, doi:10.7910/DVN/AJTJKJ. Supplemental Information 2 at full resolution
  (127 MB, over GitHub's file limit) is there; a compressed copy (9 MB, images at 150 dpi) is in
  `manuscript/supplemental_information/supplemental_information_2_compressed.pdf`.
- **BANC DCV detections as a Neuroglancer layer** (whole volume, 8 × 8 × 45 nm):
  `precomputed://gs://fly_dense_core_vesicles/banc_dcv_detect_v1`.
- **Published single-cell atlases**, fetched by `python3 python/fetch/fetch_single_cell_atlases.py --execute`
  (accessions in `data/sources/single_cell_sources.csv`). The tables built from them are not tracked; `data/single_cell/README.md`
  says how to rebuild them.

The per-detection work ran on the HMS O2 cluster: the whole-cell DCV tables, the EM detection tables, the networks and
panels of Figure 2 and Supplementary Figures S8-S10, and the neuropeptide (NP) flag of each detection. Those scripts are
not in this release. Their outputs are committed here or deposited, and `PROVENANCE.tsv` marks them "O2 cluster script".
The per-vesicle panels (maps, morphology and compartment analyses) read detection tables filtered to NP-DCVs with the
NP flag files. These are deposited on Dataverse as `dcv_detections/<dataset>/<ds>_cell_dcv_np_class.parquet`, with each
detection's placement class and the NP call used for these panels. The loaders look for them under `$DCV_SSL_DATA1` as
`fig2_step1/flags/detection_np_flag_fig3final_<dataset>cellcore3.parquet`; a build without them draws all detection
classes in those panels.

## Running

```sh
./build_paper.sh            # every stage: checks, caches, python, EM panels, R panels, pages, numbers (hours)
./build_paper.sh 4 5 6      # R panels, pages and numbers only
```

One panel, in R from the repository root:

```r
source("R/startup/load_light.R")                     # connectome tables, colors and theme, no meshes
source("R/figures/panels_soma_dcv_validation.R"); build_figure_2_panels()
```

One page: `source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R"); figure_1()`.
The numbers: `Rscript R/text/numbers.R` writes `manuscript/preprint/numbers.csv`.
The checks: `python3 python/checks/check_provenance.py`, `check_panel_producers.py` and `check_page_manifests.py`.
The tests: `Rscript tests/run_tests.R`.
