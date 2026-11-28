<p align="center"><img src="docs/images/logo.png" width="96" alt="A dense core vesicle in electron microscopy"></p>

<div align="center">

# drosophila_dense_core_vesicles

### *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*

**First authors:** Yervand Azatian, Kevin M. Delgado
**Corresponding authors:** Meet Zandawala, [Alexander Shakeel Bates](https://scholar.google.com/citations?user=BOVTiXIAAAAJ&hl=en), [Wei-Chung Allen Lee](https://scholar.google.com/citations?user=y2s07ssAAAAJ&hl=en)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-to%20come-bd2c00?style=flat)](#citation)
[![Harvard Dataverse](https://img.shields.io/badge/Dataverse-10.7910%2FDVN%2FAJTJKJ-orange?style=flat)](https://doi.org/10.7910/DVN/AJTJKJ)
[![dcvdetect](https://img.shields.io/badge/code-dcvdetect-1f6feb?style=flat)](https://github.com/htem/dcvdetect)
[![License: MIT](https://img.shields.io/badge/code-MIT-green?style=flat)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey?style=flat)](https://creativecommons.org/licenses/by/4.0/)

</div>

Work in progress: this repository is private and not yet populated.

Neuropeptides are the largest class of neuromodulators, but how neuropeptide use is organized across a nervous system is largely unknown. Neuropeptides are packaged into dense core vesicles (DCVs), which are visible in electron microscopy (EM). This paper detects DCVs automatically in two *Drosophila* connectomes: FAFB, a whole adult brain, and BANC, an adult brain and nerve cord. It uses DCV density to find the neurons that are likely to be neuropeptidergic, describes where in each neuron the DCVs sit, and relates DCV-rich neurons to the synaptic wiring diagram. The summary below follows the paper's seven main figures. For methods, supplements and authors, see the paper.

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
│   ├── python/              # DCV appearance, triage, fetching data (fetch_data.py) and checks/
│   ├── o2/                  # Steps run on the HMS O2 cluster (whole-cell detections, networks)
│   ├── data/                # Small inputs and cached outputs; PROVENANCE.tsv names the producer of each
│   ├── settings/            # Colors, gene panels, data_sources.csv (where every external file lives)
│   ├── figures/             # figure_N/: the assembled pages, and links/ with every panel and its legend text
│   ├── manuscript/          # Legends, Supplemental Data and the numbers table
│   ├── dataverse/           # Manifest, per-file documentation and upload scripts for the deposit
│   └── build_paper.sh       # Rebuilds the paper: caches, panels, pages, then numbers
├── dcv_gt/                  # Ground-truth annotation tools and review tables
├── dcv_segmentation/        # Training, inference and evaluation of the DCV detectors
└── docs/images/             # Images in this README
```

## Related resources

This repository is one of four resources from the paper.

| Resource | What it holds | Where |
|---|---|---|
| `drosophila_dense_core_vesicles` (this one) | Code for the paper: the analysis (`dcv_analysis`), the ground-truth tooling (`dcv_gt`) and detector training (`dcv_segmentation`) | [GitHub](https://github.com/htem/drosophila_dense_core_vesicles); Zenodo DOI on release |
| `dcvdetect` | Python package that runs the trained DCV detectors on new EM and fine-tunes them on new annotations | [GitHub](https://github.com/htem/dcvdetect); Zenodo DOI on release |
| DCV data deposit | Every detection, per-neuron scores, ground truth, detector weights, volumes and the paper's tables | Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) |
| `drosophila_neuropeptides` | Neuropeptide expression per cell type from the literature, the paper's neuropeptide ground truth | [GitHub](https://github.com/flyconnectome/drosophila_neuropeptides); Zenodo [doi:10.5281/zenodo.20818144](https://doi.org/10.5281/zenodo.20818144) |

## Figure 1. Cell body DCV density identifies neuropeptidergic neurons

- Convolutional networks, one per connectome, trained on hand-labeled cell bodies and whole-cell cutouts, found 437 million DCVs: 211,439,033 in FAFB and 225,168,143 in BANC.
- Under cross-validation on hand-annotated somata, the BANC model detected DCVs with 72% precision and 84% recall, and the FAFB model with 83% precision and 88% recall.
- DCV density (DCV volume divided by soma volume) agrees between the left and right hemispheres (R² 0.85 in FAFB, 0.75 in BANC) and between the two connectomes (R² 0.7).
- The 72 cell types with protein-level evidence for a neuropeptide rank near the top. A threshold fit to them labels 18% of BANC cell types and 24% of FAFB cell types DCV-rich, and more than 96% of DCV-rich types (2,666 of 2,764) had not been reported as neuropeptidergic.
- Neuroendocrine and motor neurons have the highest DCV density, and optic lobe intrinsic neurons and glia the lowest. Across 32 nerve-cord hemilineages, DCV density rises with the expression of neuropeptide-processing genes.

<p align="center">
<img src="docs/images/fig1_vesicle_map_banc.png" width="240" alt="Map of all DCV detections in BANC, brain above and nerve cord below, colored by detections per bin as a percentile; the central brain and much of the nerve cord are bright, the optic lobes and neck connective dark">
<img src="docs/images/fig1_threshold_separation.png" width="400" alt="Violin plots of soma DCV density for known neuropeptidergic cell types and all other cell types, in BANC brain, BANC nerve cord and FAFB brain; known types such as Ilp2, PDF and DSK lie above the DCV-rich threshold and visual types Mi1 and T4 lie below it">
</p>

## Figure 2. DCV appearance is characteristic of a cell type

- Not every detection is a neuropeptidergic DCV. A triage network, trained per connectome on cell types of known status (types with protein-level neuropeptide evidence, DCV-poor types, and serotonergic and octopaminergic types), calls each whole-cell DCV neuropeptidergic (NP-DCV), non-neuropeptidergic, serotonergic or octopaminergic.
- On cell types it never saw, the network separates these classes better than a model built on 19 size, intensity and shape measurements, and its calls are tested against independent expectations: DCV-poor neurons, monoaminergic neurons that are not DCV-rich, dense cores, and nearness to the neuron's own presynapses.
- Single NP-DCVs say little about their neuron: the neuron of origin explains a small share of the variation in any measurement.
- A network trained on the EM without neuropeptide labels recognizes pooled NP-DCVs: the more of a neuron's NP-DCVs are pooled, the more often its nearest held-out neuron is of its own cell type, well above chance and above the measurements alone.
- In this space, motor, neurosecretory and other neuroendocrine cell types fall together, and cell types that share a neuropeptide tend to be neighbors.
- A second network, trained on cell types with protein-level evidence, names several neuropeptides above chance in held-out cell types.

<p align="center">
<img src="docs/images/fig2_classes_and_peptides.png" width="820" alt="Left, the UMAP of whole-cell DCV metric classes for BANC, colored by NP-evidence score with the 6 non-neuropeptidergic classes in gray, the densest position of each DCV-rich cell type as red dots, and the same layout tiled with EM crops. Right, per-neuropeptide maximum F1 of the supervised CNN on held-out neurons against a cell-type permutation null; ITP, NPF, EH, leucokinin, AstC, SIFamide and others are significant">
</p>

## Figure 3. Neuropeptidergic DCVs concentrate near presynaptic sites, and a few cell types hold large pools away from them

- The axon holds more than its share of NP-DCVs for its volume.
- Some cell types, including the SIFamide neurons and the small ventrolateral clock neurons (s-LNvs), carry NP-DCVs in thin processes that leave the soma.
- Axonal NP-DCVs are a median 15% smaller than those around the same neuron's soma, and their dense core fills 19% less of the vesicle.
- Most axonal NP-DCVs lie within 1 µm of the neuron's own presynaptic sites, and nearly every cell type is depleted of NP-DCVs beyond that distance.
- Clock neurons, SIFamide neurons and the central complex types EL and EPG hold far larger extrasynaptic pools than their synaptic load predicts. In s-LNvs, none of 59 hand-marked DCV fusion sites lay within 0.2 µm of the neuron's own T-bars, and fusion (omega) profiles were found on s-LNv boutons.

<p align="center">
<img src="docs/images/fig3_presynapse_distance.png" width="400" alt="Percentage of NP-DCVs and of cable in bins of distance from the neuron's own presynapses, for axon and dendrite; axonal NP-DCVs peak at 0 to 1 micrometer, well above the share of cable there, and fall off beyond 1 micrometer">
</p>
<p align="center">
<img src="docs/images/fig3_two_pools.png" width="533" alt="Scatter of NP-DCVs per micrometer away from synapses against NP-DCVs per micrometer near own synapses, one point per cell type, with a robust fit; SIFa, l-LNv, DN1a, s-LNv, EL and EPG lie well above the line">
</p>

## Figure 4. Neuroendocrine neurons and a third of motor neuron types are DCV-rich, and neuroendocrine neurons of brain and cord share interoceptive input

- Among efferent cell types with known targets, cell body DCV density alone largely separates neuroendocrine neurons from motor neurons, which points to candidate neuroendocrine neurons not yet identified.
- 34% of motor neuron types are DCV-rich. The neuropeptide proctolin is detected in 50% of brain and 31% of nerve-cord motor neuron transcriptomes, 1.7 and 1.9 times the rate in matched non-motor neurons, and 69% of the proctolin-positive brain transcriptomes also detect the vesicular glutamate transporter.
- A proctolin driver line labels pharyngeal, neck and wing motor neurons, and a motor neuron driver line co-labels with a proctolin antibody. Many fly motor neurons are therefore likely to co-transmit proctolin with glutamate.
- The sensory inputs to neuroendocrine neurons, ranked by network influence, are ordered more similarly between brain and nerve cord than those to motor neurons. Aorta sensory neurons, which respond to circulating sugar, and hemolymph sensory neurons have the strongest influence in both.
- Ascending and descending neurons connect directly to neuroendocrine neurons in both brain and nerve cord, and could supply this shared input.

<p align="center">
<img src="docs/images/fig4_proctolin_enrichment.png" width="256" alt="Enrichment of neuropeptide and amine genes in motor neuron transcriptomes over other neurons, central brain and nerve cord; proctolin (Proc) is the most enriched gene in both">
<img src="docs/images/fig4_an_dn_input.png" width="533" alt="Heatmap of the share of input that each ascending or descending neuron type provides to each visceral/circulatory cell type in the brain and nerve cord, with bars above showing the total ascending and descending share per target">
</p>

## Figure 5. Neurons close to internal senses and to visceral outputs tend to be DCV-rich

- In BANC, 10% of sensory cell types are DCV-rich, mostly taste and nociceptive neurons and sensors of internal organs and hemolymph.
- The more DCVs an afferent type has per µm³ of axon, the higher the cell body DCV density of its targets inside the CNS, within each sensory modality and in both connectomes.
- Influence from the pharynx, gut, reproductive tract, aorta and hemolymph sensory channels correlates more strongly with DCV density than influence from most external channels. Vision, proprioception and hearing correlate negatively.
- Traced backward from efferents, the neurons that most influence neuroendocrine neurons and crop and pharynx motor neurons tend to be DCV-rich; those upstream of skeletal motor neurons do not.

<p align="center">
<img src="docs/images/fig5_sensory_channels.png" width="302" alt="Spearman correlation between influence and DCV density for each sensory channel; internal-organ channels such as pharyngeal taste, aorta and gut mechanosensation are positive, and proprioceptive, auditory and visual channels are negative">
<img src="docs/images/fig5_efferent_classes.png" width="302" alt="Spearman correlation between influence on each efferent class and DCV density; neurosecretory and crop and pharynx motor classes are positive, and leg, wing and neck motor classes are slightly negative">
</p>

## Figure 6. DCV-rich neurons preferentially connect to one another

- The most DCV-rich neurons connect to one another 2.2 times as often as expected given the neuropils they share. DCV-poor neurons also prefer one another, and connections between DCV-rich and DCV-poor neurons are rarer than expected.
- Grouping DCV-rich cell types of both connectomes by the similarity of their synaptic partners gives 35 shared connectivity groups (SCGs), among them the circadian clock, neurosecretory cells, pharyngeal motor cells, fan-shaped body tangential neurons, leg premotor neurons and antennal lobe circuits. A cell type usually falls in the same SCG in FAFB and BANC.
- A neuropeptide is not confined to one SCG: 50% of cell-type pairs that share a neuropeptide share no synaptic partners.
- DCV-rich interneurons lie on short paths from sensors to effectors, for example from leg proprioceptors to tibia flexor motor neurons, and from pharyngeal and enteric sensors to the motor neurons of the pharyngeal pump.

<p align="center">
<img src="docs/images/fig6_percentile_wiring.png" width="347" alt="Heatmap of observed over expected connections between source and target neurons binned by soma DCV percentile; the most DCV-rich and the most DCV-poor bins each connect to themselves about twice as often as expected">
</p>
<p align="center">
<img src="docs/images/fig6_scg_gallery.png" width="800" alt="Gallery of the 35 shared connectivity groups of DCV-rich cell types, each shown as rendered neurons in the brain or nerve cord, with its known neuropeptides and bars of sensory influence by body part">
</p>

## Figure 7. In a network model, DCV-rich neurons that raise their partners' gain can reallocate sensory drive

- As a thought experiment, a linear, unsigned model of network influence let each DCV-rich cell type raise the gain of its direct postsynaptic partners 1.34-fold. One sensory channel was driven at a time, and the readout was the share of a neuron's sensory drive that moved between channels.
- Raising the gain of the partners of the MIP-expressing antennal lobe local neurons (lLN2P_b) reallocated 13% of lateral horn drive and 17% of Kenyon cell drive among 61 sensory channels. The glomeruli that gained or lost share matched the sign of the known effect of MIP on their receptor neurons.
- Each of 21 antennal lobe modulators reallocated drive, from 1.1% to 13% at the lateral horn, and 19 of 21 reallocated more drive at Kenyon cells than at the lateral horn.
- Across the CNS, single DCV-rich cell types rarely moved much drive: of 1,823 types, about three-quarters moved less than 0.1%.
- SCGs had larger, selective effects, mostly on targets that combine several senses, such as the central complex, clock neurons, dopaminergic neurons and neuroendocrine neurons. For 32 of 35 SCGs, drive shifted toward the senses that drive that SCG itself (median Spearman ρ 0.47, against 0.05 for mismatched pairs).

<p align="center">
<img src="docs/images/fig7_gain_schematic.png" width="533" alt="Schematic of the model: with the DCV-rich modulator off, a readout neuron receives 47% of its drive from a green channel and 53% from a blue channel; with the modulator on, raising the gain of its partner by 1.34 shifts the split to 55% and 45%">
</p>
<p align="center">
<img src="docs/images/fig7_scg_reallocation.png" width="393" alt="Heatmap of sensory drive reallocated at each target group, motor, visceral/circulatory and brain, when the partners of each of the 35 shared connectivity groups are gained">
</p>

## The Dataverse deposit

[doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) (draft until publication) holds the data behind the paper, about 1.5 TB. Each file has its own description in `documentation/`: its purpose, how it was made, and every column.

```
AJTJKJ/
├── README.md                        # Where to start, glossary, identifiers, from a detection to the EM
├── documentation/                   # One page per file
├── dcv_detections/
│   ├── banc/, fafb/                 # Every detection: soma scores, whole-cell detections (one row per
│   │                                #   2D section), NP-DCV class calls, compartments, axonal density
│   ├── banc/volumes/, fafb/volumes/ # Detector probability and instance volumes (zarr, zipped in parts)
│   ├── thresholds/                  # DCV-rich cuts: cell body (both connectomes) and axonal (sensory)
│   └── models/                      # Trained detector weights
├── dcv_data/
│   ├── ground_truth/                # Hand-annotated soma and whole-cell DCVs, both connectomes
│   ├── connectome_snapshots/        # The FAFB v783 and BANC v888 tables the analysis read
│   └── derived/                     # Supplemental Data and Information, annotations, neuropeptide
│                                    #   ground truth, clusters, influence, figure inputs, numbers.csv
├── drosophila_neuropeptides/        # Snapshot of the neuropeptide ground truth used
└── dcv_analysis/, dcv_gt/, dcv_segmentation/   # Snapshots of this repository's code
```

The EM itself is not re-hosted: BANC and FAFB images are on BossDB (links in the deposit README). Single-cell atlases from other groups are not deposited; the code fetches them from GEO.

## Citation

Please cite the paper and the Dataverse deposit:

> Azatian Y, Delgado KM, Gerhard S, McKim TH, Salman F, Chang Z, Anastassatos D, Chen S, Shin J, Gauthey W, Yacharn E, Joroff J, Xue E, Maggio R, Jefferis GSXE, Zandawala M, Bates AS, Lee W-CA (2026).
> *Dense core vesicles map neuropeptide signaling across the fly brain-and-cord.* bioRxiv (2026), DOI to be added.

```bibtex
@article{azatian2026dcv,
  author  = {Azatian, Yervand and Delgado, Kevin M. and Gerhard, Stephan and McKim, Theresa H. and Salman, Farzaan and Chang, Zeyu and Anastassatos, Diego and Chen, Selina and Shin, Joel and Gauthey, Wayan and Yacharn, Erika and Joroff, Jenna and Xue, Enxi and Maggio, Rosalinda and Jefferis, Gregory S.X.E. and Zandawala, Meet and Bates, Alexander Shakeel and Lee, Wei-Chung Allen},
  title   = {Dense core vesicles map neuropeptide signaling across the fly brain-and-cord},
  journal = {bioRxiv},
  year    = {2026},
  note    = {Preprint; DOI to be added}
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

<p align="center"><img src="docs/images/banner.png" width="640" alt="DNp27: a DCV-rich descending neuron with its dense core vesicles, from Supplemental Information 2"></p>
