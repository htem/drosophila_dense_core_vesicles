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
| `dcvdetect` | Python package that runs the trained DCV detectors on new EM and fine-tunes them on new annotations | [GitHub](https://github.com/htem/dcvdetect); Zenodo [doi:10.5281/zenodo.24693670](https://doi.org/10.5281/zenodo.24693670) |
| DCV data deposit | Every detection and its neuropeptidergic call, per-neuron scores, ground truth, the weights of the detector, triage and appearance networks, volumes, Tables S1 to S5, Methods S1 and Data S1 | Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) |
| BANC DCV detections as a Neuroglancer layer | Whole volume, 8 × 8 × 45 nm | `precomputed://gs://fly_dense_core_vesicles/banc_dcv_detect_v1` |
| Per-neuron DCV scores in FlyWire Codex | Each FAFB and BANC neuron's DCV counts, density percentiles and whether its cell type is DCV-rich, on its Cell Info page | [Explainer](https://codex.flywire.ai/app/dense_core_vesicles) (summary by super class; sign-in required); [FAQ](https://codex.flywire.ai/faq); [data credits](https://codex.flywire.ai/about_flywire) |
| `drosophila_neuropeptides` | Neuropeptide expression per cell type from the literature, the paper's neuropeptide ground truth | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818143](https://doi.org/10.5281/zenodo.20818143) |

## Findings, figure by figure

The summaries below keep the figure numbers and values of the first preprint version. The revised manuscript regroups the panels into seven figures: Figure 1, DCVs across two connectomes; Figure 2, DCV-rich cell types; Figure 3, where DCV-rich neurons keep their DCVs; Figure 4, DCV-rich afferent and efferent neurons; Figure 5, wiring of DCV-rich neurons; Figure 6, internal-state pathways; Figure 7, DCV appearance and neuropeptide identity. The current pages, legends and numbers are in `dcv_analysis/figures/` and `dcv_analysis/manuscript/preprint/`.

## Figure 1. Detecting dense core vesicles in two connectomes, and which of them are neuropeptidergic

- One 2.5D U-Net per connectome, trained on human-labeled soma and whole-cell ground truth in electron microscopy (EM), detects dense core vesicles (DCVs) in cell bodies and across whole neurons: 437 million whole-cell DCVs, 211,439,033 in FAFB and 225,168,143 in BANC. On held-out soma ground truth, the FAFB detector reaches 83% precision and 88% recall, and the BANC detector 72% precision and 84% recall.
- Cell-type medians of soma NP-DCV density (the soma DCV density times the share of the neuron's DCVs that the triage network below calls neuropeptidergic, NP-DCVs) agree between the left and right hemispheres (R² 0.84 over 7,528 FAFB cell types, 0.66 over 8,589 BANC cell types), and cell-type soma DCV density ranks alike in the two connectomes (Spearman ρ 0.78 over 7,382 shared cell types).
- Soma DCV density predicts the DCV load at presynapses. Across 3,752 FAFB cell types, median soma DCV density correlates with whole-cell DCVs per presynapse (Spearman ρ 0.67). Across 54 BANC neuropils, measured DCVs per presynapse rank with the soma NP-DCV density of the presynapses' parent neurons (ρ 0.74).
- A triage network calls each whole-cell DCV. It is trained on cell types of known status: neuropeptidergic (NP, protein-level neuropeptide evidence), non-NP (DCV-poor cell types), serotonergic (5-HT) and octopaminergic (OA). A DCV is called NP when its p(NP) reaches the cut that keeps 80% of held-out DCVs of known NP cell types. On held-out BANC cell types, the network separates NP DCVs better than a model on 19 size, intensity and shape measurements (ROC AUC 0.73 against 0.60).
- Of 4,841,195 BANC DCVs, each called by a network that never saw its cell type, 64% are called NP, 21% non-NP, 8.9% 5-HT and 5.6% OA. The calls pass tests the network was not trained on: non-NP calls are enriched in DCV-poor neurons, and 5-HT and OA calls in serotonergic and octopaminergic neurons that are not DCV-rich.

<p align="center">
<img src="docs/images/fig1_vesicle_map_banc.png" width="240" alt="Map of all whole-cell DCV detections in BANC, frontal view, brain above and nerve cord below, colored by the percentile of detections per bin; the central brain neuropil and much of the nerve cord are bright, the optic lobes and neck connective darker">
<img src="docs/images/fig1_triage_map_banc.png" width="560" alt="Left, BANC whole-cell DCVs on a map of their 19 measurements, colored by triage call: NP (olive) fills the upper part of the map and non-NP (pink) the lower rim, with the 20 numbered metric classes and the most common position of each DCV-rich cell type as black dots. Right, the same layout tiled with EM crops framed in the color of each cell's commonest call">
</p>

## Figure 2. DCV-rich cell types, and how dense core vesicle appearance follows cell type

- The DCV-rich threshold is fitted on soma NP-DCV density: the soma dense core vesicle (DCV) density times the share of the neuron's DCVs that the triage network calls neuropeptidergic (NP-DCVs). A cell type is DCV-rich when its neurons' median lies above it. With the 72 BANC cell types with protein-level neuropeptide evidence as positives, the threshold separates them from other cell types with ROC AUC 0.96 and a cross-validated sensitivity of 0.91. 68 of the 72 lie above it, and neither of the 2 cell types known to express no neuropeptide does.
- 17% of BANC cell types (1,833 of 11,019) and 22% of FAFB cell types (1,748 of 8,003) are DCV-rich. 2,493 DCV-rich cell types, 96% of those DCV-rich in either connectome, have no neuropeptide annotation in the literature.
- Visceral/circulatory and motor neurons have the highest soma NP-DCV density, and optic lobe and visual projection neurons the lowest.
- A network trained on EM crops of NP-DCVs without labels recognizes cell type from pooled vesicles. With all of a neuron's NP-DCVs pooled, the nearest held-out neuron is of its own cell type for 38% of 1,492 held-out BANC neurons, against 18% with 13 hand-measured mask features and 0.26% by chance.
- Placed by that network, the 9,881 BANC cell types with at least 2 neurons form 8 appearance clusters. Motor, neurosecretory and visceral/circulatory neurons fall together: for 76% of them, the nearest neuron of another cell type is also in that group, against 3.6% for random cell types from the same soma regions.
- A supervised convolutional network, trained on primary-neurite and linker NP-DCVs of cell types with protein-level evidence, names 15 of 21 testable neuropeptides above chance in held-out cell types.

<p align="center">
<img src="docs/images/fig2_known_peptides.png" width="820" alt="Soma NP-DCV density of the 72 BANC cell types with protein-level neuropeptide evidence, ordered from highest to lowest, each median colored by its appearance cluster; nearly all lie above the dashed DCV-rich threshold, and the two known-negative cell types C3 and Dm2 lie below it">
</p>
<p align="center">
<img src="docs/images/fig2_celltype_map.png" width="600" alt="UMAP of BANC cell types placed by the label-free network, colored by the 8 appearance clusters A1 to A8, with motor cell types (triangles) gathered at the left edge, neuroendocrine cell types (squares) near clusters A3 and A8, and labeled cell types such as l_NSC_ITP, DNp27 and Li11">
</p>

## Figure 3. Where neurons keep neuropeptide vesicles: soma, primary neurite, at synapses and away from synapses

- Some neurons carry neuropeptidergic dense core vesicles (NP-DCVs) out of the soma in cytonemes, thin soma processes other than the primary neurite that carry at least 5 DCVs. In FAFB, 16% of neurons of DCV-rich cell types have a cytoneme, against 4% of a DCV-poor reference sample. All SIFamide (SIFa) neurons and 40% of small ventrolateral clock neurons (s-LNvs) have one.
- 99.8% of FAFB DCV-rich neurons carry NP-DCVs on the primary neurite. NP-DCVs cluster in packets: in BANC, 60% of NP-DCVs outside the soma lie in packets of at least 5 NP-DCVs within 1 µm of cable, against 0.68% when each neuron's NP-DCVs are shuffled uniformly along its cable.
- In BANC, the axon holds 1.7 times its share of cell volume in NP-DCVs, and the soma 1.0 times.
- NP-DCVs pile up at the neuron's own presynaptic sites. In FAFB, the axon holds 53% of its NP-DCVs at presynapse-bearing skeleton nodes, on 11% of its cable.
- Clock neurons and SIFa neurons are among the cell types that keep the most NP-DCVs away from synapses for their density near presynapses: 135 of 1,624 FAFB brain-intrinsic DCV-rich cell types lie above the robust fit (residual 95% confidence interval above 0, top decile). Omega profiles, the sign of DCV fusion, are visible on s-LNv boutons.

<p align="center">
<img src="docs/images/fig3_presynapse_distance.png" width="400" alt="Percentage of NP-DCVs (solid) and of cable (dashed) against distance from the neuron's own nearest presynapse, for axon and dendrite in FAFB; axonal NP-DCVs peak at 0 micrometers, far above the share of cable there, and fall off beyond 1 micrometer">
</p>
<p align="center">
<img src="docs/images/fig3_two_pools.png" width="600" alt="Scatter of NP-DCVs per micrometer away from the neuron's own presynapses against NP-DCVs per micrometer near them, one point per FAFB cell type, with a robust fit; SIFa, l-LNv, DN1a, s-LNv, DN1pA, EL, Lat and CB1026 lie well above the line">
</p>

## Figure 4. Identifying the neuroendocrine cells of the brain and nerve cord, the neuropeptide of motor neurons, and what reaches them

- 33% of BANC motor neuron cell types are DCV-rich, with dense core vesicle (DCV) density in the soma above the threshold of Figure 2.
- Proctolin is the neuropeptide most enriched in motor neuron transcriptomes: 5.5-fold over other neurons in the adult central brain and 3.5-fold in the pupal nerve cord, after matching sequencing depth. 69% of proctolin-positive brain motor neuron transcriptomes also detect the vesicular glutamate transporter.
- A proctolin reporter labels cells in both brain and nerve cord, and an antibody against proctolin labels cells of the motor neuron driver line OK6.
- The order of sensory influence agrees between the brain and nerve-cord cells of a class more for visceral/circulatory (VC) cells (Spearman ρ 0.89 over 92 sensory streams) than for motor neurons (ρ 0.67 over 101).
- VC cell types share their ascending (AN) and descending (DN) inputs. 20 AN/DN cell types each supply at least 2% of the input of 3 or more of the 51 VC cell types, and together carry a median 90% of a VC cell type's AN/DN input. Circuits through the ascending AN05B096/AN05B097 and ANXXX202 and the descending DNp58 carry this signal across the neck to endocrine output in both brain and nerve cord.

<p align="center">
<img src="docs/images/fig4_proctolin_enrichment.png" width="256" alt="Enrichment of neuropeptide and amine genes in motor neuron transcriptomes over other neurons, central brain and nerve cord; proctolin (Proc) is the most enriched gene in both">
<img src="docs/images/fig4_an_dn_input.png" width="533" alt="Heatmap of the share of input that each of 20 ascending or descending cell types provides to each visceral/circulatory cell type in the brain and nerve cord, with bars above showing the total ascending and descending share per target">
</p>

## Figure 5. DCV-rich afferents and networks of internal senses and endocrine outputs

- 10% of BANC sensory cell types are rich in dense core vesicles (DCVs) in their axons, mostly gustatory, nociceptive and visceral sensors.
- The DCV density of an afferent's axon predicts the soma neuropeptidergic DCV density of its intrinsic targets: Spearman ρ 0.64 over 333 BANC afferent cell types, and 0.44 within cell-function groups.
- The neurons most influenced by internal-organ sensory channels, such as pharyngeal taste, the aorta and gut mechanosensation, tend to be DCV-rich. The median correlation between channel-specific influence and soma DCV density is 0.23 over internal-organ channels and −0.13 over external-surface channels, and proprioceptive, auditory and visual channels correlate negatively.
- Traced backward from efferents, the neurons upstream of neurosecretory cells tend to be DCV-rich, and those upstream of motor neurons do not (median ρ 0.19 over neurosecretory classes, −0.25 over skeletal and visceral motor classes).

<p align="center">
<img src="docs/images/fig5_dcv_rich_afferents.png" width="533" alt="Distribution of axonal DCV density across BANC sensory neurons, with the DCV-rich afferent types named to the right of the dashed threshold and colored by modality, mostly gustatory, nociceptive and visceral; known sNPF olfactory receptor neurons lie below the threshold">
<img src="docs/images/fig5_sensory_channels.png" width="200" alt="Spearman correlation between influence and DCV density for each sensory channel; internal-organ channels such as pharyngeal taste, aorta and gut mechanosensation are positive, and proprioceptive, auditory and visual channels are negative">
</p>

## Figure 6. The wiring of DCV-rich cell types, and three circuits that use it

- Neurons wire to neurons of similar dense core vesicle (DCV) load. Over 19,173,795 synapses between BANC intrinsic neurons, the top 1% by soma DCV density contact one another 2.2 times as often as their neuropil footprint predicts, and the bottom 1% 2.1 times. The two extremes avoid each other (0.55 and 0.57 times).
- BANC cell types that share a neuropeptide wire more alike. 24% of same-neuropeptide pairs have input profiles with cosine similarity above 0.1, against 6.6% of other pairs (Fisher P = 3.2 × 10⁻¹⁷), and for output profiles 13% against 8.2% (P = 0.044), although 50% of same-neuropeptide pairs share no synaptic partner cell type.
- Embedded by input and output connectivity, the 3,138 DCV-rich cell types of FAFB and BANC form 35 shared connectivity groups (SCGs). A BANC cell type's FAFB copy is its nearest FAFB cell type in 69% of cases, although the group boundaries vary between bootstrap samples (adjusted Rand index 0.32).
- The SCGs include clock, neurosecretory, pharyngeal motor, fan-shaped body, leg premotor and antennal lobe groups, each shown with its known neuropeptides and its sensory and effector influence.
- DCV-rich interneurons lie on short paths from sensors to effectors: IN09A092 and IN09A057 from leg proprioceptors to tibia flexor motor neurons, CB0823 and CB0809 from pharyngeal mechanosensory and enteric afferents to the pharyngeal pump motor neuron MN12D, and MTe10 from R8 photoreceptor and interommatidial bristle input to neck motor neurons.

<p align="center">
<img src="docs/images/fig6_percentile_wiring.png" width="347" alt="Heatmap of observed over expected synapses between BANC intrinsic neurons binned by soma DCV percentile of source and target; the top and bottom 1% bins each connect to themselves about twice as often as expected, and the two extremes connect to each other about half as often">
</p>
<p align="center">
<img src="docs/images/fig6_scg_gallery.png" width="800" alt="Gallery of the 35 shared connectivity groups of DCV-rich cell types, each shown as rendered neurons in the brain or nerve cord, with its known neuropeptides and bars of sensory input and effector output influence by body part">
</p>

## Figure 7. A DCV-rich neuron that raises its partners' gain reallocates sensory drive

- Influence is the steady state of a linear model of the unsigned, input-normalized connectome (largest eigenvalue 0.852), with one sensory channel driven at a time and the others silenced. A modulator rich in dense core vesicles (DCV-rich) raises the gain of its direct postsynaptic partners 1.34-fold, and the readout is the share of a neuron's drive that changes channel.
- In the FAFB olfactory subnetwork of 61 channels, raising the gain of the partners of the MIP-expressing antennal lobe local neuron lLN2P_b reallocates 13% of lateral horn drive and 17% of Kenyon cell drive.
- Across 21 antennal lobe modulators, drive reallocated at the lateral horn ranges from 1.1% to 13%, and 19 of 21 reallocate more drive at Kenyon cells than at the lateral horn.
- In BANC, single DCV-rich cell types move little drive: 78% of 1,650 screened cell types move less than 0.1% of central-brain sensory drive.
- When the partners of each shared connectivity group (SCG) of DCV-rich cell types are gained, the most drive moves at targets driven by many senses (Spearman ρ 0.57 across 46 target groups). For 31 of 35 SCGs, drive shifts toward the senses that drive the SCG itself (median ρ 0.39, against 0.03 for mismatched pairs).

<p align="center">
<img src="docs/images/fig7_gain_schematic.png" width="533" alt="Schematic of the model: with the DCV-rich modulator off, a readout neuron receives 47% of its drive from a green channel and 53% from a blue channel; with the modulator on, raising the gain of its partner 1.34-fold shifts the split to 55% and 45%">
</p>
<p align="center">
<img src="docs/images/fig7_scg_reallocation.png" width="393" alt="Heatmap of sensory drive reallocated at each motor, visceral/circulatory and brain target group when the partners of each of the 35 DCV-rich shared connectivity groups are gained; central complex input and output, circadian and dopaminergic targets show the most change">
</p>

## The Dataverse deposit

[doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) holds the data behind the paper, about 1.5 TB. Each file has its own description in `documentation/`: its purpose, how it was made, and every column.

```
AJTJKJ/
├── README.md                        # Where to start, glossary, identifiers, from a detection to the EM
├── documentation/                   # One page per file
├── dcv_detections/
│   ├── banc/, fafb/                 # Every detection: soma scores, whole-cell detections (one row per
│   │                                #   2D section), the NP-DCV call on each, compartments, axonal density
│   ├── banc/volumes/, fafb/volumes/ # Detector probability and instance volumes (zarr, zipped in parts)
│   ├── thresholds/                  # DCV-rich cuts: cell body (both connectomes) and axonal (sensory)
│   └── models/                      # Weights of the detector, the triage network and the appearance networks
├── dcv_data/
│   ├── ground_truth/                # Hand-annotated soma and whole-cell DCVs, both connectomes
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
