# Dense core vesicles across the fly brain and nerve cord

Analysis code for *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*.

## What the code does

The code starts from dense core vesicles (DCVs) detected in electron microscopy of two *Drosophila* connectomes,
FAFB v783 (female adult brain) and BANC v888 (brain and nerve cord). It scores DCV density per neuron and per cell
type, identifies neuropeptidergic neurons, measures where DCVs sit within each neuron, and relates DCV-rich cell
types to the synaptic network and to single-cell transcriptomes. Every figure panel, assembled page and number
in the paper is built from this repository.

## Layout

| path | contents |
|---|---|
| `R/startup/` | package loading, data loaders, colour palette, theme and panel saving |
| `R/process/` | expensive computations cached to `data/` (thresholds, influence runs, embeddings) |
| `R/analysis/` | tables the panels read |
| `R/figures/` | one `panels_*.R` builder per analysis; `assemble_manuscript.R` draws most pages |
| `R/text/numbers.R` | every statistic quoted in the paper |
| `python/` | Python analyses. The top level holds the shared helpers other scripts import (`fetch_data.py`, the data fetcher; `dcv_paths.py`; `presyn_flow_rule.py` ...); the rest sit in topic folders: `process/` (builders of committed tables), `single_cell/` (atlas analyses), `presynapse/`, `connectivity/`, `influence/`, `cytonemes/`, `dcv_appearance/`, `em_panels/` (electron microscopy panels), `manuscript/` (legend and Doc tools) |
| `python/checks/` | consistency checks the build runs first |
| `settings/` | palette, gene panels, and `data_sources.csv`, the table of external inputs |
| `data/` | small derived tables; `data/PROVENANCE.tsv` names the producer of each |
| `figures/figure_N/` | built pages (`figure_N`, `figure_SN`), draft legends, and panels in `links/` |
| `manuscript/` | legends, supplementary material and `print/numbers.csv` |
| `dataverse/` | scripts and manifest for the data deposit |
| `tests/` | unit tests (`Rscript tests/run_tests.R`) |

`figures/panel_producers.tsv` lists every panel on every page and the script that makes it. Wet-lab
microscopy and hand-drawn diagrams are marked there. The heavy per-detection steps (figure 2 and its
supplements, the EM detection tables, the whole-cell DCV tables) ran on the HMS O2 cluster. Those
scripts are not distributed; their outputs are committed here or deposited, and `panel_producers.tsv`
and `data/PROVENANCE.tsv` name them as "O2 cluster script <name> (not distributed)".

## Getting the data

Cloning does not fetch the large inputs. `settings/data_sources.csv` gives the source, size and md5 of each,
and `python/fetch_data.py` finds or downloads them and checks each download against its md5. A copy already on
disk is used first. Otherwise the fetcher reads from Google Cloud Storage if your application-default
credentials have access, and from public sources if they do not: this paper's Harvard Dataverse deposit
([doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ)), the BANC deposit
([doi:10.7910/DVN/7WTH1N](https://doi.org/10.7910/DVN/7WTH1N)), or a public URL.

Files are fetched lazily: the R loaders call the fetcher the first time a file is needed. To fetch ahead:

```sh
python3 python/fetch_data.py --list                  # what is on disk, by dataset
python3 python/fetch_data.py --for <script>          # the inputs one script reads
python3 python/fetch_data.py --for <script> --get    # and download them
python3 python/fetch_data.py --dataset banc --max-gb 1
```

The largest tables are deposited in parts (`<name>_partNN.parquet`, or zipped parts of a zarr store); the
fetcher downloads every part, checks each against its md5, and returns one folder or one store.

Single-cell atlases come from GEO; `settings/single_cell_sources.csv` lists the accessions and files. A file
that is not public stops with a message asking you to contact the authors.

GCS access needs `gcloud auth application-default login`. Per-machine paths go in `data/private/paths.csv`,
copied from `data/private/paths.example.csv`. See `data/README.md`.

## Rebuilding

Everything:

```sh
./build_paper.sh          # all stages
./build_paper.sh 4 5 6    # panels, pages, numbers
```

The stages are: 1, checks and cached computations; 2, Python analyses; 3, electron microscopy panels; 4, R
panels; 5, page assembly; 6, supplementary legends and `numbers.csv`. A failed step is logged and the build
continues, so read the summary at the end. Heavy steps skip work whose cache exists; delete a cache to rebuild it.

One figure page, from R at the repository root:

```r
source("R/startup/load_light.R")
source("R/figures/assemble_manuscript.R")
figure_3()
```

A few pages are drawn by other scripts (for example `R/figures/build_figure7.R`); `build_paper.sh` names them.

One panel: source its `R/figures/panels_*.R` file and call its build function. `figures/panel_producers.tsv`
gives the producer of each panel.

The numbers:

```sh
Rscript R/text/numbers.R    # writes manuscript/print/numbers.csv
```

Without the private Sheet key it writes the CSV only.

## Requirements

R 4.2.1 and Python 3. `DEPENDENCIES.md` lists the R and Python packages, the pinned commits of the GitHub
packages, and the sibling repositories this code reads.

## Related resources

The paper's code, data and tools live in four places. This repository becomes the `dcv_analysis` folder of `drosophila_dense_core_vesicles` at release.

| Resource | What it holds | Where |
|---|---|---|
| `drosophila_dense_core_vesicles` (this one) | Code for the paper: the analysis (`dcv_analysis`), the ground-truth tooling (`dcv_gt`) and detector training (`dcv_segmentation`) | [GitHub](https://github.com/htem/drosophila_dense_core_vesicles); Zenodo DOI on release |
| `dcvdetect` | Python package that runs the trained DCV detectors on new EM and fine-tunes them on new annotations | [GitHub](https://github.com/htem/dcvdetect); Zenodo DOI on release |
| DCV data deposit | Every detection, per-neuron scores, ground truth, detector weights, volumes and the paper's tables | Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) |
| `drosophila_neuropeptides` | Neuropeptide expression per cell type from the literature, the paper's neuropeptide ground truth | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818144](https://doi.org/10.5281/zenodo.20818144) |

## Citation

Azatian, Delgado et al. (2026). Dense core vesicles map neuropeptide signaling across the fly brain-and-cord.
*bioRxiv* (DOI to come). Data: Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ).
