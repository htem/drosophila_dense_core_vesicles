---
filename: dcv_appearance_network_checkpoints.zip
size_bytes: 1617449790
size_human: 1.6 GB
md5: a049d8c955381b5d92d5cea479567f87
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Appearance network weights of Figure 7 and Figure S20, per connectome: the contrastive network
  trained without labels (3 seeds) and the supervised neuropeptide network (3 x 6 fold models), with fold
  tables and a model card.'
categories:
- Data
- Code
directoryLabel: dcv_detections/models
restrict: false
tabIngest: false
---

# dcv_appearance_network_checkpoints.zip

## Purpose

These are the two kinds of network that describe the appearance of NP-DCVs in Figure 7 and Figure S20: a contrastive network trained without labels, and a supervised neuropeptide network. They let a reader recompute the embeddings and scores, or apply the networks to more NP-DCVs of the same connectome. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script release_models/build_release_models.py`, from the networks trained by `O2 cluster script fig2_redirect/contrast_set.py` (contrastive; sets of 64 NP-DCVs from two neurons of one cell type) and `O2 cluster script fig2_step2q/train_2q.py` (supervised), 2026-11-25 and 2026-11-26. Each deposited file holds the weights and plain settings only; every tensor was compared with its source.

## Schema

A zip of 50 files under `dcv_appearance_network_checkpoints/`.

| File | Content |
|---|---|
| `README.md` | Model card: input, architectures, training, use in the paper, limits |
| `appearance_networks.json` | Per file: seed, fold, outputs, parameter count, training summary, sha256 and size |
| `contrastive/<dataset>/dcv-contrastive-<dataset>-s42.pt`, `-s1.pt`, `-s2.pt` | Contrastive network, one per seed (0.7 MB each). Seed 42 drew the figure panels |
| `supervised/<dataset>/dcv-peptide-<dataset>-s<seed>-fold<fold>.pt` | Supervised network: seeds 0, 1, 2 (three fold assignments) x folds 0 to 5 (44.8 MB each, 18 per connectome) |
| `supervised/<dataset>/folds_<dataset>_s<seed>.json` | Outputs (neuropeptides), fold of each cell type, sole-carrier cell types, training recipe |

`<dataset>` is `banc` or `fafb`. Each `.pt` file is a PyTorch dictionary with `state` (state dict) and plain values: `dataset`, `seed`; for the contrastive network `set_size`, `feature_dim`, `embedding_dim`; for the supervised network `fold`, `outputs`, `test_cell_types`, `dropout`.

**Input (both networks).** One crop per NP-DCV, 64 x 64 pixels at 4 nm per pixel (256 nm), one section, one channel: the input of the triage network (`dcv_triage_checkpoints.zip.md`, "Input"). The EM is divided by the crop's own cytoplasm reference, minus 1, inside the DCV's own mask dilated by 24 nm, and is -1 outside it, so the surround of the DCV does not enter the network. BANC crops come from the 4 nm EM. FAFB crops come from the 8 nm EM, each pixel repeated twice.

| Network | Architecture | Output |
|---|---|---|
| Contrastive | Five 3 x 3 convolution blocks (32, 32, 64, 64, 128 channels; batch normalization, GELU; max-pooling after the second and fourth), global average pooling, linear layer: 128 features per DCV. Head (128 to 128 to 64) on the mean feature of a set of DCVs | 64-dimensional unit-length embedding of a set of DCVs (a neuron); 128 features per DCV |
| Supervised | ResNet-18 with a 3 x 3 stride-1 first convolution and no max-pool, dropout 0.5 | One sigmoid score per neuropeptide (BANC 26, FAFB 27; names in `outputs`) |

## Usage

```r
# Python only
```

```python
import torch
ckpt = torch.load("supervised/banc/dcv-peptide-banc-s0-fold0.pt", map_location="cpu", weights_only=True)
ckpt["outputs"], ckpt["test_cell_types"], ckpt["state"]["fc.1.weight"].shape
# model definitions: O2 cluster script fig2_redirect/contrast_set.py (class Enc) and O2 cluster script fig2_step2m/peptide_cnn_2m.py
# (build_resnet18) in github.com/htem/drosophila_dense_core_vesicles
```

## Related files

- `dcv_triage_checkpoints.zip`: the triage network, which selects the NP-DCVs and defines the input.
- `dcv_data/derived/dcv_appearance/`: the DCVs behind the contrastive network.
- `figure_inputs.zip`: the tables behind Figure 7 and Figure S20.

## Notes and limits

- Contrastive training: no neuropeptide labels. Two sets of 64 NP-DCVs from two different neurons of one cell type are pulled together against the other cell types of the batch (symmetric InfoNCE, temperature 0.1). The cell-type name only pairs neurons. Test cell types were never read. BANC 3,675 training and 878 validation neurons; FAFB 4,039 and 923.
- Supervised training: primary-neurite and linker NP-DCVs of DCV-rich neurons of cell types with protein-level neuropeptide evidence. BANC 18,494 DCVs of 254 neurons, 63 cell types; FAFB 30,593 DCVs of 217 neurons, 54 cell types. 6 folds by cell type, drawn 3 times; each file never saw the cell types of its fold.
- Use in the paper: contrastive seed 42 for Figure 7A, 7B and 7D (BANC) and the FAFB panels of Figure S20; all three seeds for Figure 7C; the supervised fold networks for Figure 7E and Figure S20.
- Each network is for its own connectome; the staining of BANC and FAFB differs. The networks were trained on NP-DCVs only, with masks from the detector's instance labels, and are not validated on other DCVs, masks or EM.
- A supervised score is evidence about the neuron that holds the DCV, because the labels are cell-type labels. It is not a measurement of the content of one DCV.
- These networks are not part of `dcvdetect`.
