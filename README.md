<p align="center"><img src="docs/images/logo.png" width="96" alt="A dense core vesicle in electron microscopy"></p>

<h1 align="center">drosophila_dense_core_vesicles</h1>

Code for the paper "Dense core vesicles map neuropeptide signaling across the fly brain-and-cord".

Work in progress: this repository is private and not yet populated.

Neuropeptides are the largest class of neuromodulators, but how neuropeptide use is organized across a nervous system is largely unknown. Neuropeptides are packaged into dense core vesicles (DCVs), which are visible in electron microscopy (EM). This paper detects DCVs automatically in two *Drosophila* connectomes: FAFB, a whole adult brain, and BANC, an adult brain and nerve cord. It uses DCV density to find the neurons that are likely to be neuropeptidergic, describes where in each neuron the DCVs sit, and relates DCV-rich neurons to the synaptic wiring diagram. The summary below follows the paper's seven main figures. For methods, supplements and authors, see the paper.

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
<img src="docs/images/fig1_vesicle_map_banc.png" width="260" alt="Map of all DCV detections in BANC, brain above and nerve cord below, colored by detections per bin as a percentile; the central brain and much of the nerve cord are bright, the optic lobes and neck connective dark">
<img src="docs/images/fig1_threshold_separation.png" width="520" alt="Violin plots of soma DCV density for known neuropeptidergic cell types and all other cell types, in BANC brain, BANC nerve cord and FAFB brain; known types such as Ilp2, PDF and DSK lie above the DCV-rich threshold and visual types Mi1 and T4 lie below it">
</p>

## Figure 2. DCV appearance is characteristic of a cell type

- Not every detection is a neuropeptidergic DCV. A triage network, trained per connectome on cell types of known status (types with protein-level neuropeptide evidence, DCV-poor types, and serotonergic and octopaminergic types), calls each whole-cell DCV neuropeptidergic (NP-DCV), non-neuropeptidergic, serotonergic or octopaminergic.
- On cell types it never saw, the network separates these classes better than a model built on 19 size, intensity and shape measurements, and its calls are tested against independent expectations: DCV-poor neurons, monoaminergic neurons that are not DCV-rich, dense cores, and nearness to the neuron's own presynapses.
- Single NP-DCVs say little about their neuron: the neuron of origin explains a small share of the variation in any measurement.
- A network trained on the EM without neuropeptide labels recognizes pooled NP-DCVs: the more of a neuron's NP-DCVs are pooled, the more often its nearest held-out neuron is of its own cell type, well above chance and above the measurements alone.
- In this space, motor, neurosecretory and other neuroendocrine cell types fall together, and cell types that share a neuropeptide tend to be neighbors.
- A second network, trained on cell types with protein-level evidence, names several neuropeptides above chance in held-out cell types.

<p align="center">
<img src="docs/images/fig2_pooling_retrieval.png" width="300" alt="Line plot of the fraction of held-out neurons whose nearest neuron is of their own cell type, against the number of DCVs pooled per neuron from 1 to all; the trained network rises well above the untrained network, the hand features and the shuffled baseline">
<img src="docs/images/fig2_peptide_classifier.png" width="330" alt="Per-neuropeptide F1 scores of the supervised classifier on held-out cell types against a null range; SIFamide, CNMamide, ITP, leucokinin and others are significant">
</p>

## Figure 3. Neuropeptidergic DCVs concentrate near presynaptic sites, and a few cell types hold large pools away from them

- The axon holds more than its share of NP-DCVs for its volume.
- Some cell types, including the SIFamide neurons and the small ventrolateral clock neurons (s-LNvs), carry NP-DCVs in thin processes that leave the soma.
- Axonal NP-DCVs are a median 15% smaller than those around the same neuron's soma, and their dense core fills 19% less of the vesicle.
- Most axonal NP-DCVs lie within 1 µm of the neuron's own presynaptic sites, and nearly every cell type is depleted of NP-DCVs beyond that distance.
- Clock neurons, SIFamide neurons and the central complex types EL and EPG hold far larger extrasynaptic pools than their synaptic load predicts. In s-LNvs, none of 59 hand-marked DCV fusion sites lay within 0.2 µm of the neuron's own T-bars, and fusion (omega) profiles were found on s-LNv boutons.

<p align="center">
<img src="docs/images/fig3_presynapse_distance.png" width="420" alt="Percentage of NP-DCVs and of cable in bins of distance from the neuron's own presynapses, for axon and dendrite; axonal NP-DCVs peak at 0 to 1 micrometer, well above the share of cable there, and fall off beyond 1 micrometer">
<img src="docs/images/fig3_two_pools.png" width="560" alt="Scatter of NP-DCVs per micrometer away from synapses against NP-DCVs per micrometer near own synapses, one point per cell type, with a robust fit; SIFa, l-LNv, DN1a, s-LNv, EL and EPG lie well above the line">
</p>

## Figure 4. Neuroendocrine neurons and a third of motor neuron types are DCV-rich, and neuroendocrine neurons of brain and cord share interoceptive input

- Among efferent cell types with known targets, cell body DCV density alone largely separates neuroendocrine neurons from motor neurons, which points to candidate neuroendocrine neurons not yet identified.
- 34% of motor neuron types are DCV-rich. The neuropeptide proctolin is detected in 50% of brain and 31% of nerve-cord motor neuron transcriptomes, 1.7 and 1.9 times the rate in matched non-motor neurons, and 69% of the proctolin-positive brain transcriptomes also detect the vesicular glutamate transporter.
- A proctolin driver line labels pharyngeal, neck and wing motor neurons, and a motor neuron driver line co-labels with a proctolin antibody. Many fly motor neurons are therefore likely to co-transmit proctolin with glutamate.
- The sensory inputs to neuroendocrine neurons, ranked by network influence, are ordered more similarly between brain and nerve cord than those to motor neurons. Aorta sensory neurons, which respond to circulating sugar, and hemolymph sensory neurons have the strongest influence in both.
- Ascending and descending neurons connect directly to neuroendocrine neurons in both brain and nerve cord, and could supply this shared input.

<p align="center">
<img src="docs/images/fig4_proctolin_enrichment.png" width="300" alt="Enrichment of neuropeptide and amine genes in motor neuron transcriptomes over other neurons, central brain and nerve cord; proctolin (Proc) is the most enriched gene in both">
<img src="docs/images/fig4_an_dn_input.png" width="520" alt="Heatmap of the share of input that each ascending or descending neuron type provides to each visceral/circulatory cell type in the brain and nerve cord, with bars above showing the total ascending and descending share per target">
</p>

## Figure 5. Neurons close to internal senses and to visceral outputs tend to be DCV-rich

- In BANC, 10% of sensory cell types are DCV-rich, mostly taste and nociceptive neurons and sensors of internal organs and hemolymph.
- The more DCVs an afferent type has per µm³ of axon, the higher the cell body DCV density of its targets inside the CNS, within each sensory modality and in both connectomes.
- Influence from the pharynx, gut, reproductive tract, aorta and hemolymph sensory channels correlates more strongly with DCV density than influence from most external channels. Vision, proprioception and hearing correlate negatively.
- Traced backward from efferents, the neurons that most influence neuroendocrine neurons and crop and pharynx motor neurons tend to be DCV-rich; those upstream of skeletal motor neurons do not.

<p align="center">
<img src="docs/images/fig5_sensory_channels.png" width="300" alt="Spearman correlation between influence and DCV density for each sensory channel; internal-organ channels such as pharyngeal taste, aorta and gut mechanosensation are positive, and proprioceptive, auditory and visual channels are negative">
<img src="docs/images/fig5_efferent_classes.png" width="300" alt="Spearman correlation between influence on each efferent class and DCV density; neurosecretory and crop and pharynx motor classes are positive, and leg, wing and neck motor classes are slightly negative">
</p>

## Figure 6. DCV-rich neurons preferentially connect to one another

- The most DCV-rich neurons connect to one another 2.2 times as often as expected given the neuropils they share. DCV-poor neurons also prefer one another, and connections between DCV-rich and DCV-poor neurons are rarer than expected.
- Grouping DCV-rich cell types of both connectomes by the similarity of their synaptic partners gives 35 shared connectivity groups (SCGs), among them the circadian clock, neurosecretory cells, pharyngeal motor cells, fan-shaped body tangential neurons, leg premotor neurons and antennal lobe circuits. A cell type usually falls in the same SCG in FAFB and BANC.
- A neuropeptide is not confined to one SCG: 50% of cell-type pairs that share a neuropeptide share no synaptic partners.
- DCV-rich interneurons lie on short paths from sensors to effectors, for example from leg proprioceptors to tibia flexor motor neurons, and from pharyngeal and enteric sensors to the motor neurons of the pharyngeal pump.

<p align="center">
<img src="docs/images/fig6_percentile_wiring.png" width="340" alt="Heatmap of observed over expected connections between source and target neurons binned by soma DCV percentile; the most DCV-rich and the most DCV-poor bins each connect to themselves about twice as often as expected">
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
<img src="docs/images/fig7_gain_schematic.png" width="640" alt="Schematic of the model: with the DCV-rich modulator off, a readout neuron receives 47% of its drive from a green channel and 53% from a blue channel; with the modulator on, raising the gain of its partner by 1.34 shifts the split to 55% and 45%">
<img src="docs/images/fig7_scg_reallocation.png" width="420" alt="Heatmap of sensory drive reallocated at each target group, motor, visceral/circulatory and brain, when the partners of each of the 35 shared connectivity groups are gained">
</p>

## Data

| Directory | Contents |
|---|---|
| `dcv_analysis/` | Analysis and figure code |
| `dcv_gt/` | Ground-truth annotations and review tables |
| `dcv_segmentation/` | Models for detecting and segmenting dense core vesicles |

Data: Harvard Dataverse, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) (draft, not yet published). The deposit holds every detected vesicle with its position and measurements, per-neuron DCV scores, the DCV-rich thresholds, the shared connectivity groups, the annotated ground truth and the detector weights. Per-neuron DCV counts, densities and volumes are also in Supplemental Data 1 and 2 of the paper.

## Code

Analysis and figure code is in `dcv_analysis/`; ground truth and the detection models are in `dcv_gt/` and `dcv_segmentation/`. The dcvdetect Python package, for running the DCV detectors on new EM data, is at [github.com/htem/dcvdetect](https://github.com/htem/dcvdetect) and will be public on publication.

## How to cite

The bioRxiv preprint is to come. Until then, cite the Harvard Dataverse deposit, [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ).

<p align="center"><img src="docs/images/banner.png" width="640" alt="DNp27: a DCV-rich descending neuron with its dense core vesicles, from Supplemental Information 2"></p>
