# Dataset description for the DCV Harvard Dataverse deposit

This file holds the **dataset-level** description posted to the Dataverse citation block
(`dsDescriptionValue`). describe.py reads everything below the `---` line. Format follows the
BANC deposit (BANC-project/manuscript/print/dataverse/dataset_description.md): short
paragraphs, `<br>` breaks, `<b>`/`<i>` allowed. **No em dashes** (they render inconsistently
across the Dataverse UI, DataCite and aggregators; describe.py warns on any it finds).

---

Data for Azatian, Delgado, et al. (2026), <i>Dense core vesicles map neuropeptide signaling across the fly brain-and-cord</i>: dense core vesicles (DCVs) detected in two electron microscopy (EM) connectomes of the adult female <i>Drosophila melanogaster</i> nervous system, FAFB (FlyWire v783, whole brain) and BANC (v888, brain and nerve cord). Start with README.md. documentation/ has one page per file.<br>
<br>
<b>Where things are</b><br>
* <b>dcv_detections/</b> (fafb/, banc/): every detected DCV, cell body and whole cell, with position, shape and intensity; the call on each whole-cell DCV as neuropeptidergic (NP-DCV) or not, and its compartment; per-neuron scores and NP-DCV counts; the DCV-rich thresholds; the detector weights; and the probability and instance volumes (zarr).<br>
* <b>dcv_data/</b>: the annotated ground-truth EM cutouts (ground_truth/); Tables S1 to S5, Methods S1 and Data S1 of the paper, figure inputs, figures and every number quoted, NP-DCVs by compartment, the cytoneme census, the source of each BANC skeleton, and mitochondrion to neuron tables for both connectomes, created by Noah Pettit (derived/); and the connectome tables as the paper read them (connectome_snapshots/).<br>
* <b>drosophila_neuropeptides/</b>: the neuropeptide ground truth, github.com/flyconnectome/drosophila_neuropeptides at the commit used.<br>
Files over the 46.6 GB per-file limit are split into numbered parts (_part01, ...); README.md says how to rejoin them.<br>
<br>
<b>Identifiers.</b> Neurons are root ids (v783 in FAFB, v888 in BANC). Read ids as text or unsigned 64-bit integers, never as doubles.<br>
<b>EM.</b> Not re-hosted. BANC: BossDB, doi:10.60533/boss-2025-941r. FAFB: BossDB (project flywire); Zheng, Lauritzen et al. 2018, CC BY-NC 4.0. FAFB positions are in FlyWire space (FAFB14.1).<br>
<b>Code.</b> Analysis code: github.com/htem/drosophila_dense_core_vesicles. DCV detector package: dcvdetect, doi:10.5281/zenodo.24693671.<br>
<b>Related.</b> BANC connectome: Harvard Dataverse doi:10.7910/DVN/7WTH1N. FAFB connectome: FlyWire Codex, https://codex.flywire.ai.
