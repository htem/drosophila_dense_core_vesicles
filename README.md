<p align="center"><img src="docs/images/logo.png" width="96" alt="A dense core vesicle in electron microscopy"></p>

<div align="center">

# drosophila_dense_core_vesicles

### *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*

**First authors:** Yervand Azatian, Kevin M. Delgado
**Corresponding authors:** Meet Zandawala, [Alexander Shakeel Bates](https://scholar.google.com/citations?user=BOVTiXIAAAAJ&hl=en), [Wei-Chung Allen Lee](https://scholar.google.com/citations?user=y2s07ssAAAAJ&hl=en)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.11.30.770294-b31b1b?style=flat)](https://doi.org/10.64898/2026.11.30.770294)
[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24696517.svg)](https://doi.org/10.5281/zenodo.24696517)
[![Harvard Dataverse](https://img.shields.io/badge/Dataverse-10.7910%2FDVN%2FAJTJKJ-orange?style=flat)](https://doi.org/10.7910/DVN/AJTJKJ)
[![dcvdetect](https://img.shields.io/badge/code-dcvdetect-1f6feb?style=flat)](https://github.com/htem/dcvdetect)
[![License: MIT](https://img.shields.io/badge/code-MIT-green?style=flat)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey?style=flat)](https://creativecommons.org/licenses/by/4.0/)

</div>

Neuropeptides are the largest class of neuromodulators, but which neurons use them has never been mapped across a whole nervous system. Neuropeptides are packaged into dense core vesicles (DCVs), which are visible in electron microscopy (EM). This paper detects DCVs automatically in two *Drosophila* connectomes: FAFB, a whole adult brain, and BANC, an adult brain and nerve cord. It uses DCV density to find the neurons that are likely to be neuropeptidergic, maps where DCVs lie within each neuron, and relates DCV-rich neurons to the synaptic wiring diagram. The analysis code in `dcv_analysis/` is the version behind the revised manuscript (bioRxiv version 2).

## What is new in version 2

Every detected DCV now carries the call of a triage network: neuropeptidergic (an NP-DCV) or not. The DCV-rich thresholds, the per-neuron scores and the analyses of where DCVs lie within neurons all use NP-DCVs. Cytonemes, cell body processes that carry NP-DCVs, are counted by one rule in both connectomes. The paper has seven main figures, and its supplemental items are Document S1 (Figures S1 to S20), Tables S1 to S5, Data S1 and Methods S1. Version 2.0 of the Dataverse deposit ([doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ)) adds the NP-DCV calls and the weights of the triage and appearance networks, and is pending publication. The triage step is available from [`dcvdetect`](https://github.com/htem/dcvdetect).

## What is in this repository

Every figure panel and every number quoted in the paper can be traced to the script that made it. The analysis reads its large inputs (detections, connectome tables) from the Harvard Dataverse deposit, one file at a time as a script needs it, or from the Google Cloud bucket for those with access.

```
drosophila_dense_core_vesicles/
├── dcv_analysis/            # Analysis and figure code for the paper
│   ├── R/
│   │   ├── startup/         # Paths, data loaders, colors, theme; sourced by every script
│   │   ├── process/         # Expensive steps whose outputs are cached to data/
│   │   ├── analysis/        # Analyses behind single panels or numbers
│   │   ├── figures/         # panels_*.R: one function per panel; assemble_manuscript.R builds the pages
│   │   └── text/            # numbers.R: every number quoted in the paper, written to numbers.csv
│   ├── python/              # Python analyses by topic (presynapse, connectivity, influence, cytonemes, dcv_appearance,
│   │                        #   single_cell, em_panels, vignettes), process/, fetch/, page_assembly/, manuscript/,
│   │                        #   common/ and checks/
│   ├── data/                # reference/, thresholds/, ground_truth/, derived/<topic>/, banc/, fafb/, and sources/ (where
│   │                        #   every external file lives); PROVENANCE.tsv names the producer of each file
│   ├── settings/            # Colors, display labels, analysis parameters and the *.example.csv templates
│   ├── figures/             # figure_N/: the assembled pages, and links/ with every panel and its legend text
│   ├── manuscript/          # preprint/ (the manuscript PDF, numbers.csv, the Doc number-link script, the PDF builder), Tables S1 to S5,
│   │                        #   Methods S1 and a compressed copy of Data S1
│   ├── README.md            # How to set up and run the analysis code
│   ├── DEPENDENCIES.md      # R and Python packages and their versions
│   ├── dataverse/           # Manifest, per-file documentation and upload scripts for the deposit
│   ├── tests/               # Unit tests: Rscript tests/run_tests.R
│   └── build_paper.sh       # Rebuilds the paper: caches, panels, pages, then numbers
├── dcv_gt/                  # Ground-truth annotation tools and review tables
├── dcv_segmentation/        # Training, inference and evaluation of the DCV detectors
├── docs/images/             # Images in this README
└── CITATION.cff, .zenodo.json  # Citation and archive metadata
```

## Related resources

This repository is one of six resources from the paper.

| Resource | What it holds | Where |
|---|---|---|
| `drosophila_dense_core_vesicles` (this one) | Code for the paper: the analysis (`dcv_analysis`), the ground-truth tooling (`dcv_gt`) and detector training (`dcv_segmentation`) | [GitHub](https://github.com/htem/drosophila_dense_core_vesicles); Zenodo [doi:10.5281/zenodo.24696517](https://doi.org/10.5281/zenodo.24696517) |
| `dcvdetect` | Python package that runs the trained DCV detectors on new EM and fine-tunes them on new annotations; it also runs the triage step that calls NP-DCVs. The paper's detections come from its `dcv-fafb-v2` and `dcv-banc-v2` models, not its default joint model | [GitHub](https://github.com/htem/dcvdetect); Zenodo [doi:10.5281/zenodo.24693670](https://doi.org/10.5281/zenodo.24693670) |
| DCV data deposit | Every detection and its neuropeptidergic call, per-neuron scores, ground truth, the weights of the detector, triage and appearance networks, volumes, Tables S1 to S5, Methods S1 and Data S1 | Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) |
| BANC DCV detections as a Neuroglancer layer | Whole volume, 8 × 8 × 45 nm | `precomputed://gs://fly_dense_core_vesicles/banc_dcv_detect_v1` |
| Per-neuron DCV scores in FlyWire Codex | Each FAFB and BANC neuron's DCV counts, density percentiles and whether its cell type is DCV-rich, on its Cell Info page | [Explainer](https://codex.flywire.ai/app/dense_core_vesicles) (summary by super class; sign-in required); [FAQ](https://codex.flywire.ai/faq); [data credits](https://codex.flywire.ai/about_flywire) |
| `drosophila_neuropeptides` | Neuropeptide expression per cell type from the literature, the paper's neuropeptide ground truth | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818143](https://doi.org/10.5281/zenodo.20818143) |

## Findings, figure by figure

Each figure below is the page as built in this repository. The values are BANC values from `dcv_analysis/manuscript/preprint/numbers.csv`, and FAFB agrees in direction unless stated. `dcv_analysis/figures/panel_producers.tsv` names the script behind every panel, and `dcv_analysis/data/PROVENANCE.tsv` names the producer of every input.

## Figure 1. DCVs across two connectomes

One detector per connectome finds DCVs in cell bodies and across whole neurons, and BANC holds 225 million whole-cell DCVs. A triage network, trained on cell types of known status, then calls each DCV neuropeptidergic (an NP-DCV), non-neuropeptidergic, serotonergic or octopaminergic. Among BANC DCVs called by a network that never saw their cell type, 64% are NP-DCVs, and the calls pass tests that the network was not trained on.

<p align="center">
<img src="dcv_analysis/figures/figure_1/figure_1.png" width="700" alt="Figure 1: where neuropeptides are packaged in a neuron, the detection pipeline, maps of DCV detections in BANC and FAFB, EM of cell bodies and presynaptic sites of three cell types, the map of triage calls on BANC DCVs, and the test of those calls">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_1/` (`figure_1.png`, `figure_1.txt`, `links/`). Code: `R/figures/panels_dcv_spatial_density.R`, `panels_soma_dcv_validation.R`, `panels_pipeline_schematic.R` and `python/em_panels/` (all paths below are inside `dcv_analysis/`). The triage panels were drawn on the computing cluster and are committed in `links/`.

## Figure 2. Cell body NP-DCV density identifies DCV-rich cell types

A cell type is DCV-rich when the median cell body NP-DCV density of its neurons lies above a threshold. The threshold is fitted on cell types with protein-level evidence of a neuropeptide. 17% of BANC cell types are DCV-rich, and 96% of the cell types that are DCV-rich in either connectome have no neuropeptide annotation in the literature. The lower panels show example cell types with their NP-DCVs: DCV-rich with a known neuropeptide, DCV-rich with none known, and DCV-poor.

<p align="center">
<img src="dcv_analysis/figures/figure_2/figure_2.png" width="700" alt="Figure 2: cell body NP-DCV density of BANC cell types with protein-level neuropeptide evidence against the DCV-rich threshold, density per cell type by region in FAFB and BANC, density by super class, and rendered example cell types with their NP-DCVs">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_2/` (`figure_2.png`, `figure_2.txt`, `links/`). Code: `R/figures/panels_soma_dcv_validation.R`, `R/figures/panels_chosen_cell_types.R`; the threshold is fitted in `R/process/compute_threshold.R`.

## Figure 3. Where DCV-rich neurons keep their DCVs: cell body, primary neurite, at synapses and away from synapses

Some neurons carry NP-DCVs out of the cell body in cytonemes, thin cell body processes other than the primary neurite. 16% of the BANC neurons in the highest tenth of cell body NP-DCV density have one. NP-DCVs also travel in packets along the primary neurite, and they concentrate at the neuron's own presynaptic sites: across BANC brain-intrinsic cell types, cable near a presynaptic site holds a median 7.7 times as many NP-DCVs per µm as the primary neurite. Clock neurons and SIFamide neurons are among the cell types that keep the most NP-DCVs away from synapses.

<p align="center">
<img src="dcv_analysis/figures/figure_3/figure_3.png" width="700" alt="Figure 3: one neuron with its compartments, synapses and local DCV density, the share of neurons with a cytoneme against cell body NP-DCV density, example cytonemes, NP-DCVs along the primary neurite, NP-DCVs and cell volume by compartment, NP-DCVs against distance from the nearest presynaptic site, and cell types compared by NP-DCVs near and away from presynaptic sites">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_3/` (`figure_3.png`, `figure_3.txt`, `links/`). Code: `R/figures/panels_cytoneme_survey.R`, `panels_primary_neurite.R`, `panels_primary_neurite_vs_presyn.R`, `panels_within_neuron_placement.R`, `panels_two_pools_by_type.R`, `compartment_panels.R`, `tbar_bands_panels.R`; analyses in `R/analysis/` and `python/presynapse/`, `python/cytonemes/`.

## Figure 4. DCV-rich afferent and efferent neurons, and the sensory drive that neuroendocrine cells share

A few sensory cell types, mostly internal-organ and nociceptive sensors, carry many DCVs in their axons. The DCV density of a sensory axon predicts the cell body DCV density of its targets (Spearman ρ 0.64 across BANC afferent cell types). Visceral/circulatory cells share their input from across the neck: a small set of ascending and descending cell types carries a median 90% of a visceral/circulatory cell type's ascending and descending input. Motor neurons are neuropeptidergic too. Proctolin is the neuropeptide most enriched in their transcriptomes, and a proctolin reporter and antibody label motor neurons in the brain and nerve cord.

<p align="center">
<img src="dcv_analysis/figures/figure_4/figure_4.png" width="700" alt="Figure 4: axonal DCV density of BANC sensory neurons, afferent DCV density against that of their targets, the matrix of ascending and descending input shared by visceral/circulatory cell types and those neurons rendered in BANC, proctolin enrichment in motor neuron transcriptomes, light microscopy of a proctolin reporter and antibody, and three circuits that cross the neck">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_4/` (`figure_4.png`, `figure_4.txt`, `links/`). Code: `R/figures/panels_afferent_wiring.R`, `panels_vc_andn_sharing.R`, `panels_vc_sensory_heatmap.R`, `panels_proc_motor_enrichment.R`, `panels_vignette_circuits.R`; transcriptome analyses in `python/single_cell/`. The light microscopy images are in `figures/figure_2/links/manual/`.

## Figure 5. Wiring of DCV-rich neurons

Neurons synapse onto neurons of similar DCV load. BANC neurons in the top 1% of cell body DCV density contact one another 2.2 times as often as the neuropils they occupy predict. Cell types that share a neuropeptide are more likely to have similar inputs and outputs than cell types that do not. Placed by their connectivity, the DCV-rich cell types of FAFB and BANC form 35 shared connectivity groups, and three example circuits run from sensor to effector through DCV-rich cell types.

<p align="center">
<img src="dcv_analysis/figures/figure_5/figure_5.png" width="700" alt="Figure 5: observed over expected synapses between BANC neurons binned by cell body DCV percentile, connectivity similarity of cell types that share a neuropeptide, the joint connectivity map of DCV-rich cell types in FAFB and BANC, a gallery of the shared connectivity groups with their neuropeptides and influence, and three circuits">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_5/` (`figure_5.png`, `figure_5.txt`, `links/`). Code: `R/figures/panels_dcv_percentile_connectivity.R`, `panels_same_peptide_connectivity.R`, `panels_dcv_connectivity_umap.R`, `panels_cluster_influence_gallery.R`, `panels_vignette_circuits.R`; `python/connectivity/`.

## Figure 6. DCV-rich neurons lie on internal-state pathways

In BANC, the neurons most influenced by internal-organ sensory channels tend to be DCV-rich, and so do the neurons upstream of neuroendocrine cells. The lower panels are a model: influence is the steady state of a linear model of the connectome, a DCV-rich cell type raises the gain of its postsynaptic partners, and the readout is the share of a neuron's sensory drive that changes channel. Single cell types move little drive. 78% of the screened DCV-rich cell types move less than 0.1% of central-brain sensory drive.

<p align="center">
<img src="dcv_analysis/figures/figure_6/figure_6.png" width="700" alt="Figure 6: correlation between influence and cell body DCV density for each sensory channel and each efferent class, a toy network with the modulator off and on, sensory drive reallocated by each DCV-rich cell type, by each group of DCV-rich cell types at each readout, and the senses that lose and gain the most share">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_6/` (`figure_6.png`, `figure_6.txt`, `links/`). Code: `R/figures/panels_sensory_rank_dcv.R`, `panels_efferent_rank_dcv.R`, `build_neuromodulation_panels.R`; `python/influence/`.

## Figure 7. DCV appearance follows cell type and identifies a subset of neuropeptides

A network trained without labels on EM crops of NP-DCVs recognizes cell type from a neuron's pooled DCVs: the nearest held-out neuron is of the same cell type for 38% of held-out BANC neurons. Placed by that network, BANC cell types fall into appearance clusters. A supervised network, tested on cell types it never saw, predicts 15 neuropeptides above chance.

<p align="center">
<img src="dcv_analysis/figures/figure_7/figure_7.png" width="700" alt="Figure 7: EM crops of NP-DCVs of labeled cell types, the map of BANC cell types placed by the label-free network and colored by appearance cluster, cell-type recognition against the number of NP-DCVs pooled, DCV measurements and embeddings of cell types with known neuropeptides, and the score of the supervised network for each neuropeptide">
</p>

Page, legend and panels: `dcv_analysis/figures/figure_7/` (`figure_7.png`, `figure_7.txt`, `links/`). Code: the networks were trained and the panels drawn on the computing cluster; the panels are committed in `links/`, their inputs are in `data/derived/dcv_appearance/` and `data/derived/supervised_classifier/`, and the network weights are in the Dataverse deposit (`dcv_detections/models/`).

## The Dataverse deposit

[doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) holds the data behind the paper, about 1.5 TB. Version 2.0 of the deposit, described here, is pending publication. Each file has its own description in `documentation/`: its purpose, how it was made, and every column.

```
AJTJKJ/
├── README.md                        # Where to start, glossary, identifiers, from a detection to the EM
├── documentation/                   # One page per file
├── dcv_detections/
│   ├── banc/, fafb/                 # Every detection: cell body scores, whole-cell detections (one row per
│   │                                #   2D section), the NP-DCV call on each, compartments, axonal density
│   ├── banc/volumes/, fafb/volumes/ # Detector probability and instance volumes (zarr, zipped in parts)
│   ├── thresholds/                  # DCV-rich cuts: cell body (both connectomes) and axonal (sensory)
│   └── models/                      # Weights of the detector, the triage network and the appearance networks
├── dcv_data/
│   ├── ground_truth/                # Hand-annotated cell body and whole-cell DCVs, both connectomes
│   ├── connectome_snapshots/        # The FAFB v783 and BANC v888 tables the analysis read
│   └── derived/                     # Tables S1 to S5, Methods S1, Data S1, annotations, neuropeptide ground truth,
│                                    #   clusters, influence, compartments, the cytoneme census, mitochondrion
│                                    #   tables, figure inputs, numbers.csv
├── drosophila_neuropeptides/        # Snapshot of the neuropeptide ground truth used
└── dcv_analysis/, dcv_gt/, dcv_segmentation/   # Snapshots of this repository's code
```

The EM itself is not re-hosted: BANC and FAFB images are on BossDB (links in the deposit README). Single-cell atlases from other groups are not deposited; the code fetches them from GEO.

## Citation

Please cite the paper and the Dataverse deposit:

> Azatian Y, Delgado KM, Gerhard S, McKim TH, Salman F, Chang Z, Anastassatos D, Chen S, Shin J, Gauthey W, Yacharn E, Joroff J, Xue E, Maggio R, Jefferis GSXE, Zandawala M, Bates AS, Lee W-CA (2026).
> *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord.* bioRxiv (2026). [doi:10.64898/2026.11.30.770294](https://doi.org/10.64898/2026.11.30.770294)

```bibtex
@article{azatian2026dcv,
  author  = {Azatian, Yervand and Delgado, Kevin M. and Gerhard, Stephan and McKim, Theresa H. and Salman, Farzaan and Chang, Zeyu and Anastassatos, Diego and Chen, Selina and Shin, Joel and Gauthey, Wayan and Yacharn, Erika and Joroff, Jenna and Xue, Enxi and Maggio, Rosalinda and Jefferis, Gregory S.X.E. and Zandawala, Meet and Bates, Alexander Shakeel and Lee, Wei-Chung Allen},
  title   = {Dense core vesicles map neuropeptide signaling across the fly brain-and-cord},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.30.770294},
  note    = {Preprint}
}

@misc{azatian2026dcvdata,
  author = {Azatian, Yervand and Delgado, Kevin M. and others},
  title  = {Dense core vesicles map neuropeptide signaling across the fly brain-and-cord: data},
  year   = {2026},
  doi    = {10.7910/DVN/AJTJKJ},
  url    = {https://doi.org/10.7910/DVN/AJTJKJ},
  note   = {Harvard Dataverse}
}
```

## Acknowledgements

This codebase was led by [Alexander Shakeel Bates](https://scholar.google.com/citations?user=BOVTiXIAAAAJ&hl=en) with Kevin M. Delgado, in the lab of [Wei-Chung Allen Lee](https://www.lee.hms.harvard.edu/) at Harvard Medical School, working with Meet Zandawala and with the support of [Rachel I. Wilson](https://neuro.hms.harvard.edu/faculty-staff/rachel-wilson). The detectors began with Yervand Azatian (cell bodies) and Stephan Gerhard (whole cells).

This work was inspired by the thesis work of Hannah Somhegyi. We thank Michael Pankratz, Dick Nässel, Isabel Beets and Anthony Crown for discussions and comments on the manuscript; Arie Matsliah for making the results available through FlyWire Codex; Eric Perlman and Jasper Phelps for maintaining the BANC data infrastructure in CAVE; Noah Pettit for the FAFB mitochondrion segmentation and the BANC mitochondrion-to-neuron assignment; Diane-Yayra Adjavon, Mala Murthy and Jan Funke for feedback on DCV detection; Sven Dorkenwald for advice on DCV discrimination; Ramin Khajeh for feedback on the modeling; Erika Dona, Sebastian Cachero, Anthony Azevedo, Yichen Luo, Yerbol Kurmangaliyev and Orkun Akin for discussions of neuropeptide identity and gene expression; Minsu Kim, Paul L. Tang and Emily Ye for ground-truth annotation; Ian Orchard and Angela Lange for the proctolin antibody; Shu Kondo, Tatsuo Okubo and Yi Rao for sharing published light microscopy data; and Erin Allen, Yerbol Kurmangaliyev, Weiwei Liu, Shuqiang Li and Neşet Özel for sharing processed single-cell transcriptomic data. The full author contributions are in the paper.

The work rests on the FAFB/FlyWire and BANC connectomes, their proofreading and annotation communities, and the tools (CAVE, Neuroglancer, FlyWire Codex) built around them. It benefited from the O2 High-Performance Compute Cluster of the Research Computing Group at Harvard Medical School.

### Funding

**NIH** R01NS121874 (W.-C.A.L.); **FWO** Odysseus Type I grant WIRED2FEED G0ASQ25N and **KU Leuven** C+ grant CPC1/26/008 (M.Z.); a **Wellcome Trust** Sir Henry Wellcome Postdoctoral Fellowship (222782/Z/21/Z) and a **Warren Alpert** Distinguished Scholar award (A.S.B.); a **W. M. Keck Foundation** award and an **NINDS** R35 award to Mala Murthy (W.G.). Stocks from the Bloomington Drosophila Stock Center (NIH P40OD018537) were used in this study.

## License

The code in this repository is released under the MIT License ([LICENSE](LICENSE)). The data in the Dataverse deposit are released under CC BY 4.0. FAFB electron microscopy, including the EM in the images in this README, is CC BY-NC 4.0.

<p align="center"><img src="docs/images/banner.png" width="640" alt="DNp27: a DCV-rich descending neuron with its dense core vesicles, from Data S1"></p>
