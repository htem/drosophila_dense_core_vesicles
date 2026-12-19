# Dependencies and setup

The packages every kept script in `R/`, `python/`, `tests/` and `build_paper.sh` loads, with the versions the figures
were built with. Versions are read from the author's installed environments (R 4.2.1; Python 3.12.2). There is no
`renv.lock` or Python lockfile: the tables below are the manifest.

## Authentication
```sh
gcloud auth application-default login   # read access to gs://brain-and-nerve-cord_exports/
```
Without GCS credentials, `python/fetch/fetch_data.py` falls back to the Dataverse deposits (see `data/README.md`).

## R (4.2.1)

Build the environment:
```r
install.packages(c("remotes", "BiocManager"))
install.packages(c("arrow", "bit64", ...))           # every package in the CRAN table
remotes::install_version("arrow", "16.1.0")          # to pin one to the version used
BiocManager::install("ComplexHeatmap")
remotes::install_github("natverse/nat@ccf69b1")      # and so on, one call per row of the GitHub table
```

**CRAN**

| Package | Version | Package | Version | Package | Version | Package | Version |
|---|---|---|---|---|---|---|---|
| arrow | 16.1.0 | foreach | 1.5.2 | Morpho | 2.12 | rgl | 1.2.8 |
| bit64 | 4.6.0-1 | ggdendro | 0.1.23 | nabor | 0.5.0 | rjson | 0.2.21 |
| cluster | 2.1.4 | ggrastr | 1.0.2 | NbClust | 3.0.1 | rlang | 1.3.0 |
| corrplot | 0.92 | ggrepel | 0.9.5 | patchwork | 1.3.2 | robustbase | 0.95-0 |
| cowplot | 1.1.3 | googlesheets4 | 1.1.1 | PCAmixdata | 3.1 | RSpectra | 0.16-1 |
| data.table | 1.16.2 | gplots | 3.1.3 | pdftools | 3.3.2 | Rvcg | 0.22.2 |
| dendextend | 1.17.1 | gridExtra | 2.3 | pheatmap | 1.0.12 | scales | 1.4.0 |
| dendroextras | 0.2.3 | Hmisc | 4.7-1 | plotly | 4.11.0 | Seurat | 4.4.0 |
| digest | 0.6.37 | igraph | 1.5.1 | plyr | 1.8.9 | SeuratObject | 5.0.0 |
| diptest | 0.77-1 | irlba | 2.3.5.1 | png | 0.1-9 | stringr | 1.6.0 |
| doMC | 1.3.8 | jsonlite | 2.0.0 | pROC | 1.18.0 | testthat | 3.2.1 |
| doParallel | 1.0.17 | knitr | 1.51 | purrr | 1.2.1 | tibble | 3.3.1 |
| dplyr | 1.2.1 | ks | 1.13.5 | pvclust | 2.2-0 | tidyr | 1.3.1 |
| dynamicTreeCut | 1.63-1 | lme4 | 1.1-35.5 | ragg | 1.2.4 | tidyverse | 1.3.2 |
| factoextra | 1.0.7 | magick | 2.7.3 | RANN | 2.6.1 | uwot | 0.1.14 |
| FactoMineR | 2.6 | MASS | 7.3-58.1 | readr | 2.1.5 | viridis | 0.6.5 |
| fastcluster | 1.2.3 | Matrix | 1.6-1.1 | readxl | 1.4.1 | viridisLite | 0.4.3 |
| FNN | 1.1.3.1 | mclust | 6.0.1 | reshape2 | 1.4.4 |  |  |
| forcats | 0.5.2 | minqa | 1.2.5 | reticulate | 1.34.0 |  |  |

**Bioconductor:** ComplexHeatmap 2.12.1.

**GitHub** (install with `remotes::install_github("<repo>@<commit>")`). natverse packages also install from
`natmanager::install("natverse")`; the commits below are the ones used. Dependencies such as nat.templatebrains and
nat.flybrains come in with them.

| Package | Version | Repo @ commit |
|---|---|---|
| bancr | 0.3.6 | natverse/bancr@3a0f83d |
| elmr | 0.6 | natverse/elmr@e5f4f58 |
| fafbseg | 0.15.18 | natverse/fafbseg@99cd6ab |
| flycircuit | 0.6.9 | natverse/flycircuit@ea03a88 |
| ggnewscale | 0.5.2.9000 | eliocamp/ggnewscale@33137bb |
| ggplot2 | 4.0.3.9000 | tidyverse/ggplot2@6870419 |
| ggpubr | 0.6.0.999 | kassambara/ggpubr@6aeb4f7 |
| hemibrainr | 0.5.0 | flyconnectome/hemibrainr@8fce48a |
| influencer | 0.1.0 | natverse/influencer@c7fbd3a2337 |
| malevnc | 0.3.3 | natverse/malevnc@2b87a29 |
| nat | 1.11.0 | natverse/nat@ccf69b1 |
| nat.ggplot | 1.1.6 | natverse/nat.ggplot@2257acc |
| nat.jrcbrains | 0.3.2 | natverse/nat.jrcbrains@572e2d7 |
| neuprintr | 1.3.4.9000 | natverse/neuprintr@892a69c |

Notes. ggplot2, ggnewscale and ggpubr are on CRAN, but the figures were built with the GitHub development versions
listed. bancr, fafbseg and influencer recorded no install commit; their commits are matched by build date and code.
Only the R backend of influencer (`influence_calculator_r()`) is called, with `count_thresh` passed explicitly.

## Python (3.12)

`build_paper.sh` and `python/fetch/fetch_data.py` call `python3` on the PATH (set `DCV_PYTHON` to use another
interpreter). There is no requirements file; build an environment with:
```sh
python3 -m venv .venv && . .venv/bin/activate
pip install caveclient==8.0.1 cloud-volume==12.9.2 dynamicTreeCut==0.1.1 gcsfs==2025.12.0 h5py==3.12.1 \
  matplotlib==3.11.1 numpy==2.5.2 openpyxl==3.1.5 pandas==3.0.5 Pillow==12.1.0 pyarrow==22.0.0 PyMuPDF==1.26.6 \
  pypdf==6.4.0 pypdfium2==5.15.2 requests==2.32.3 scikit-image==0.26.0 scikit-learn==1.8.0 scipy==1.18.0 \
  statsmodels==0.14.6 tensorstore trimesh==4.11.1 zarr==3.3.0 pyyaml
```

| PyPI package | Import name | Version | Used for |
|---|---|---|---|
| caveclient | caveclient | 8.0.1 | CAVE tables and meshes |
| cloud-volume | cloudvolume | 12.9.2 | EM cutouts and meshes |
| dynamicTreeCut | dynamicTreeCut | 0.1.1 | influence UMAP clustering |
| gcsfs | gcsfs | 2025.12.0 | GCS reads |
| h5py | h5py | 3.12.1 | single-cell atlases (h5ad) |
| matplotlib | matplotlib | 3.11.1 | plotting |
| numpy | numpy | 2.5.2 | |
| openpyxl | openpyxl | 3.1.5 | Excel inputs |
| pandas | pandas | 3.0.5 | |
| Pillow | PIL | 12.1.0 | image checks and panels |
| pyarrow | pyarrow | 22.0.0 | parquet and feather |
| PyMuPDF | fitz | 1.26.6 | PDF pages |
| pypdf | pypdf | 6.4.0 | PDF pages |
| pypdfium2 | pypdfium2 | 5.15.2 | light-microscopy image extraction |
| PyYAML | yaml | not pinned | Dataverse tooling (`dataverse/describe.py`, `validate.py`) |
| requests | requests | 2.32.3 | web APIs |
| scikit-image | skimage | 0.26.0 | DCV masks |
| scikit-learn | sklearn | 1.8.0 | |
| scipy | scipy | 1.18.0 | |
| statsmodels | statsmodels | 0.14.6 | |
| tensorstore | tensorstore | not pinned | EM reads in `python/em_panels/cytoneme_em_proof.py` |
| trimesh | trimesh | 4.11.1 | meshes |
| zarr | zarr | 3.3.0 | DCV masks |

tensorstore is imported only inside the EM-reading functions and was not in the author's laptop environment, so no
version is pinned. `python/presynapse/dcv_packets.py` also imports `call_varicosities`, an O2 helper module that is not in this release.

**R to Python (reticulate).** `fafbseg` mesh reads and the R GCS helpers call Python through reticulate, which needs
`cloud-volume`, `gcsfs` and `numpy` in its environment (the author's: `r-reticulate`, Python 3.10.12, cloud-volume
12.10.0, gcsfs 2025.10.0, numpy 1.26.4). Point reticulate at the venv above with `RETICULATE_PYTHON` to use one
environment for both.

## Connectome inputs
`data/sources/data_sources.csv` pins each connectome file by size and md5. The paper's BANC connection and influence
analyses read the simple edgelist with md5 `d7c04a2e22ce5b28e46a4966c1c66255`, deposited with this paper
(doi:10.7910/DVN/AJTJKJ) as `banc_888_edgelist_simple_v3_dcv_paper.feather`; the deposited influence calculator and influence tables
were computed on it. The BANC deposit (doi:10.7910/DVN/7WTH1N) has a different file under the name
`banc_888_edgelist_simple_v3.feather` (README, "Getting the data").

## Sibling repositories (data and producers this repo reads)
Each is pinned to the commit that produced, or was current for, the files used here. `data/PROVENANCE.tsv` rows carry
the same pins. The v2 DCV exports (`*_v2` / `*_reannot_v2` parquets) have no producer commit recorded in
`data/PROVENANCE.tsv` or `data/sources/data_sources.csv` (md5 only); 3c4fd0a is the dcv-segmentation commit current when
they were made. The code of dcv-segmentation and dcv-gt that this paper uses is also published in
htem/drosophila_dense_core_vesicles (`dcv_segmentation/`, `dcv_gt/`). Settings keys are those of `settings/paths.example.csv`.

| Repository | What this repo needs | Pin |
|---|---|---|
| internal detection repository (KMD; its code is published as `dcv_segmentation/`) | DCV detection pipeline; `eval/results/*` read by `R/text/numbers.R` (key `dcv_segmentation`) | per-soma metrics 8f740c6 (v4/06082026; the per-rootid aggregation is in no repo), v2 exports 3c4fd0a, eval 9ff747b, finders 52c3c68, MVB tab 79ce019 |
| internal ground-truth repository (published as `dcv_gt/`) | manual review tables in `data/ground_truth/dcv_detection_manual_review/` | 80f8fd2 (BANC review), 886a53a (BANC sample, shortfall), 0fbc20c (FAFB sample, FAFB review) |
| flyconnectome/fafbpipeline | FAFB volumes, visual columns, FAFB SWCs | 4a8d53b, 001fd72, a26226f |
| wilson-lab/bancpipeline (mirror htem/bancpipeline) | BANC compartment-split SWC export | a53552f |
| wilson-lab/connectome-agents | CX annotations (key `connectome_agents`), data skills | 9e1c3fa |
| wilson-lab/drosophila_cell_functions | cell-type vault (key `cell_functions_root`) for `python/influence/efferent_lm_evidence.py` | 2c12aadbe |
| flyconnectome/drosophila_neuropeptides | neuropeptide ground truth (`$DROSOPHILA_NEUROPEPTIDES` or key `np_ground_truth`) | 1a5515f (v1.2.1) |
| flyconnectome/drosophila_neurotransmitters | `gt_data.csv` for `panels_dcv_vs_neurotransmitter.R` (key `nt_ground_truth`) | a941741 |

## How to run
```r
source("R/startup/load_light.R")          # data only (no meshes): fafb.meta, banc.dcv, paper.cols, theme
source("R/figures/panels_soma_dcv_validation.R"); build_figure_2_panels()
```
Full rebuild of every asset: `./build_paper.sh`. Mesh and anatomy panels need the full start-up
(`source("R/startup/startup.R"); source("R/startup/load_meta.R")`) and the reticulate Python above.

## Machine-specific paths
Per-machine locations (single-cell atlases, sibling repositories, the hemibrainr data and the SQLite skeleton
databases) are keys in `data/private/paths.csv`, copied from `settings/paths.example.csv`; a `DCV_<KEY>`
environment variable overrides a key. `FAFB_SQLITE`, `FRANKEN_SQLITE` and `FRANKEN_INFLUENCE_SQLITE` override single
databases, and `BANCTABLE_TOKEN` gives `bancr` its SeaTable access. See `data/README.md`.
