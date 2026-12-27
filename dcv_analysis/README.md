# Dense core vesicles across the fly brain and nerve cord

Analysis code for *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord* (Azatian, Delgado
et al. 2026; bioRxiv [doi:10.64898/2026.11.30.770294](https://doi.org/10.64898/2026.11.30.770294)). The data are on
Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ). The DCV detector is the Python
package [`dcvdetect`](https://github.com/htem/dcvdetect).

## What the code does

The code starts from dense core vesicles (DCVs) detected in electron microscopy of two *Drosophila* connectomes,
FAFB v783 (female adult brain) and BANC v888 (brain and nerve cord). It scores DCV density per neuron and per cell
type, identifies neuropeptidergic neurons, measures where DCVs sit within each neuron, and relates DCV-rich cell
types to the synaptic network and to single-cell transcriptomes. Every figure panel, assembled page and number
in the paper is built from this repository.

## The manuscript and its supplemental items

| item | file |
|---|---|
| Manuscript (bioRxiv version 2), text, Figures 1-7 and S1-S20 with legends | `manuscript/preprint/dcv_preprint_compressed.pdf` |
| Table S1, BANC neurons and their DCV scores | `manuscript/supplemental_data/table_s1_banc_888_neuron_dcv.csv` |
| Table S2, FAFB neurons and their DCV scores | `manuscript/supplemental_data/table_s2_fafb_783_neuron_dcv.csv` |
| Table S3, census of DCV-rich cell types | `manuscript/supplemental_data/table_s3_cell_type_census.csv` |
| Table S4, neuropeptide and receptor pairs | `manuscript/supplemental_data/table_s4_neuropeptide_receptor_pairs.csv` |
| Table S5, shared connectivity groups | `manuscript/supplemental_data/table_s5_shared_connectivity_groups.csv` |
| Methods S1, guide to annotating DCVs | `manuscript/supplemental_information/methods_s1_dcv_annotation_guide.pdf` |
| Data S1, gallery of DCV-rich cell types (compressed copy) | `manuscript/supplemental_information/data_s1_dcv_rich_cell_type_gallery_compressed.pdf` |

The table files keep the names their producer writes (`R/process/build_supplemental_data.R`); the Dataverse deposit
holds them under the item names (`table_s1_banc_888_neuron_dcv.csv` and so on) with the full-resolution Data S1 (117 MB).

## Layout

| path | contents |
|---|---|
| `R/startup/` | package loading, data loaders, colour palette, theme and panel saving |
| `R/process/` | expensive computations cached to `data/` (thresholds, influence runs, embeddings) |
| `R/analysis/` | tables the panels read |
| `R/figures/` | one `panels_<analysis>.R` builder per analysis; `assemble_manuscript.R` draws most pages |
| `R/text/` | `numbers.R`, every statistic quoted in the paper, and the `numbers_<topic>.R` files it sources |
| `python/common/` | shared helpers other scripts import (`dcv_paths`, `dcv_units`, `presyn_flow_rule`, `page_tools`, `plot_style` ...) |
| `python/fetch/` | `fetch_data.py`, the data fetcher, and `fetch_single_cell_atlases.py` |
| `python/<topic>/` | Python analyses by topic: `process/` (builders of committed tables), `single_cell/` (atlas analyses), `presynapse/`, `connectivity/`, `influence/`, `cytonemes/`, `dcv_appearance/`, `em_panels/` (electron microscopy panels), `vignettes/`, `page_assembly/` (pages drawn in Python), `manuscript/` (legend and Doc tools) |
| `python/checks/` | consistency checks the build runs first |
| `python/matplotlibrc` | the house matplotlib style (`build_paper.sh` exports `MATPLOTLIBRC`) |
| `settings/` | configuration: palette, display labels, analysis parameters and the `*.example.csv` templates for the per-machine files |
| `data/` | small tables the figures read, by kind (`sources/` lists the external inputs; `derived/<topic>/` holds what this code computes); `data/PROVENANCE.tsv` names the producer of each (see `data/README.md`) |
| `figures/figure_N/` | built pages (`figure_N`, `figure_SN`), draft legends, and panels in `links/` |
| `manuscript/` | `preprint/` (the manuscript PDF `dcv_preprint_compressed.pdf`, `numbers.csv`, the number-link script and the PDF builder), `supplemental_data/` (Tables S1 to S5) and `supplemental_information/` (Methods S1 and a compressed Data S1) |
| `dataverse/` | scripts and manifest for the data deposit |
| `tests/` | unit tests (`Rscript tests/run_tests.R`) |

`figures/panel_producers.tsv` lists every panel on every page and the script that makes it. Wet-lab
microscopy and hand-drawn diagrams are marked there.

## Getting the data

Cloning does not fetch the large inputs. `data/sources/data_sources.csv` gives the source, size and md5 of each,
and `python/fetch/fetch_data.py` finds or downloads them and checks each download against its md5. A copy already on
disk is used first. Otherwise the fetcher reads from Google Cloud Storage if your application-default
credentials have access, and from public sources if they do not: this paper's Harvard Dataverse deposit
([doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ)), the BANC deposit
([doi:10.7910/DVN/7WTH1N](https://doi.org/10.7910/DVN/7WTH1N)), or a public URL.

**Which BANC edgelist.** The paper's BANC connection and influence analyses read one build of
`banc_888_edgelist_simple_v3.feather`: 352,129,906 bytes, md5 `d7c04a2e22ce5b28e46a4966c1c66255`, 13,507,098
connections. This paper's deposit holds it as `banc_888_edgelist_simple_v3_dcv_paper.feather`, and the deposited influence calculator
and influence tables were computed on it. The file of the same name in the BANC deposit and its public buckets is a
different file (359,161,658 bytes, md5 `08542b0771db7418ed474be60dc9886c`). It has 114,197 further connections (0.85%)
on 6,884 further nodes, 6,072 of them glia; connections present in both files have the same synapse counts. Scripts stop if
the file on disk is not the one the paper read; `DCV_PINNED_INPUTS=warn` lets them continue, and
`python3 python/checks/check_pinned_inputs.py` compares every large input on disk with its recorded size and md5.

Files are fetched lazily: the R loaders call the fetcher the first time a file is needed. To fetch ahead:

```sh
python3 python/fetch/fetch_data.py --list                  # what is on disk, by dataset
python3 python/fetch/fetch_data.py --for <script>          # the inputs one script reads
python3 python/fetch/fetch_data.py --for <script> --get    # and download them
python3 python/fetch/fetch_data.py --dataset banc --max-gb 1
```

The largest tables are deposited in parts (`<name>_partNN.parquet`, or zipped parts of a zarr store); the
fetcher downloads every part, checks each against its md5, and returns one folder or one store.

Single-cell atlases come from GEO; `data/sources/single_cell_sources.csv` lists the accessions and files. A file
that is not public stops with a message asking you to contact the authors.

### Data you need that the repository does not ship

Other people's data is not re-hosted, so a fresh clone cannot run every figure stage until these are in place. Each is
regenerated by the producer `data/PROVENANCE.tsv` names (after `fetch_data.py` has fetched the atlases it reads), or
fetched from its source:

| file | needed by | how to get it |
|---|---|---|
| `data/external/Neuropeptide_meta.xlsx` | every panel that writes peptide names (`np_symbol()`) | FlyBase neuropeptide table; `dcv_source_file("Neuropeptide_meta.xlsx")` fetches it (`np_symbol()` falls back to that, with a warning) |
| `data/external/meet_galleries/{banc,fafb}_np_gallery.{pdf,png}` | LM-EM gallery panels (`panels_lmem_galleries.R`) | collaborators' light-microscopy galleries: ask the authors; the PNGs come from the PDFs (`python/em_panels/extract_lm_images.py`) |
| `data/derived/optic_lobe/kurmangaliyev_type_{machinery,peptides}.csv` | `panels_np_machinery_landscape.R`, `numbers.R` | `python/single_cell/build_single_cell_np_tables.py` |
| `data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv` | `peptide_receptor_reach_connectome.R`, `sifa_dcv_distance_to_types.R` | `R/analysis/kurmangaliyev_sifar_by_type.R` |
| `data/single_cell/fca_muscle_npr_expression.csv` | `panels_fca_muscle_npr.R`, `numbers.R` | `python/single_cell/fca_muscle_npr_expression.py` |
| `data/single_cell/np_celltype_expr_fold.csv` | `panels_np_gene_dcv_correlation.R` | `python/single_cell/np_expression_vs_atlas.py` |
| `data/single_cell/cachero_et_al_2026/cachero_hemilineage_{np_expression,np_summary}.csv` | `panels_cachero_validation.R` | `python/single_cell/cachero_hemilineage_np.py` |
| `data/single_cell/cachero_et_al_2026/cachero_hemilineage_metrics{,_by_stage}.csv` | `panels_cachero_validation.R` | `python/single_cell/cachero_percell_scores.py` |
| `data/derived/single_cell/gse298900_hemilineage_machinery.csv` | `panels_cachero_validation.R` | `R/analysis/brain_hemilineage_machinery.R` |
| `data/derived/single_cell/fca_np_background.csv` | FCA enrichment panels (`fca_add_enrichment()`), `numbers.R` | `python/single_cell/fca_np_background.py` |
| `data/derived/single_cell/expression_normalization_inputs.csv` | `expression_normalization_check.R` | `python/dcv_appearance/expression_normalization_inputs.py` |

GCS access needs `gcloud auth application-default login`. Per-machine paths go in `data/private/paths.csv`,
copied from `settings/paths.example.csv`. See `data/README.md`.

## Settings you provide

Copy `settings/paths.example.csv` to `data/private/paths.csv` (not tracked) and set each key to a folder on your
machine. An environment variable `DCV_<KEY>` overrides a key. `settings/keys.example.csv` becomes
`data/private/keys.csv` only if you push numbers to a Google Sheet. `BANCTABLE_TOKEN` gives `bancr` its SeaTable
access, needed only when the versioned BANC annotations cannot be read.

| variable | effect |
|---|---|
| `DCV_SERIAL=1` | run the stage-4 panel builders one after another |
| `DCV_ASSEMBLY_ONLY=1` | assemble pages from saved panels without loading the connectome tables |
| `DCV_NO_META_CACHE=1` | load the connectome tables from source, not from the local cache |
| `DCV_NUMBERS_NO_SHEET=1` | write `numbers.csv` and leave the Google Sheet untouched |
| `DCV_MESH_CACHE` | folder that keeps downloaded neuron meshes between builds |
| `DCV_SSL_DATA1` | folder holding the large per-detection tables (whole-cell detections, the NP-DCV call tables) |
| `DCV_CONNECTOMES` | folder holding a mirror of the connectome exports (skeletons, synapse tables) |
| `DCV_MITO` | folder holding the mitochondrion tables (Dataverse, `dcv_data/derived/mitochondria/`) |
| `DCV_DETECTOR_ROOT`, `BANC_DATA_ROOT` | the detector's output folder and a local copy of the BANC EM and segmentation, read only by the steps that cut EM or read the probability volumes |

A path written as `/path/to/...` in the code is the default of one of these variables: set the variable.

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

A few pages are drawn by other scripts (for example `R/figures/build_neuromodulation_panels.R`); `build_paper.sh` names them.

One panel: source its `R/figures/panels_*.R` file and call its build function. `figures/panel_producers.tsv`
gives the producer of each panel.

The numbers:

```sh
Rscript R/text/numbers.R    # writes manuscript/preprint/numbers.csv
```

Without the private Sheet key it writes the CSV only.

## Cluster computations

The per-detection work ran on a computing cluster: the whole-cell DCV tables, the neuropeptide (NP-DCV) call of each
detection, the networks and panels of Figures 2 and 4 and of Figures S2 and S12, and the per-neuron measurements on
skeletons. **Those cluster scripts are not part of this release.** Their outputs are committed here or deposited on
Dataverse. `data/PROVENANCE.tsv`, `figures/panel_producers.tsv` and the Dataverse documentation name such a producer
as "O2 cluster script <path>"; the path identifies the script to the authors and is not a file in this repository.
The run tables of the final NP-DCV run are in `data/derived/npdcv_run/`. The NP-DCV call of every detection is
deposited as `dcv_detections/<dataset>/<dataset>_cell_dcv_triage_call.parquet`; `settings/np_dcv_source.csv` names
the table the loaders read below `$DCV_SSL_DATA1`.

## Requirements

R 4.2.1 and Python 3. `DEPENDENCIES.md` lists the R and Python packages, the pinned commits of the GitHub
packages, and the sibling repositories this code reads.

## Related resources

The paper's code, data and tools live in the four places below; the README at the top of `drosophila_dense_core_vesicles` also lists the BANC Neuroglancer layer and the scores in FlyWire Codex. This code is the `dcv_analysis` folder of `drosophila_dense_core_vesicles`.

| Resource | What it holds | Where |
|---|---|---|
| `drosophila_dense_core_vesicles` (this one) | Code for the paper: the analysis (`dcv_analysis`), the ground-truth tooling (`dcv_gt`) and detector training (`dcv_segmentation`) | [GitHub](https://github.com/htem/drosophila_dense_core_vesicles); Zenodo [doi:10.5281/zenodo.24696517](https://doi.org/10.5281/zenodo.24696517) (all versions) |
| `dcvdetect` | Python package that runs the trained DCV detectors on new EM and fine-tunes them on new annotations | [GitHub](https://github.com/htem/dcvdetect); Zenodo [doi:10.5281/zenodo.24693670](https://doi.org/10.5281/zenodo.24693670) (all versions) |
| DCV data deposit | Every detection, per-neuron scores, ground truth, detector weights, volumes and the paper's tables | Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) |
| `drosophila_neuropeptides` | Neuropeptide expression per cell type from the literature, the paper's neuropeptide ground truth | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818143](https://doi.org/10.5281/zenodo.20818143) (all versions) |

## Citation

Azatian, Delgado et al. (2026). Dense core vesicles map neuropeptide signaling across the fly brain-and-cord.
*bioRxiv*, [doi:10.64898/2026.11.30.770294](https://doi.org/10.64898/2026.11.30.770294). Data: Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ).
