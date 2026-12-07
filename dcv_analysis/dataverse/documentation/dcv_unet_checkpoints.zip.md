---
filename: dcv_unet_checkpoints.zip
size_bytes: 43152808
size_human: 43.2 MB
md5: f9d8af747764058f470390705dc696a5
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'DCV detector weights: one 2.5D U-Net per connectome, trained on its soma and whole-cell
  annotations. Produced the deposited detections. Methods, "DCV ground truth and detection". Producer:
  github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/).'
categories:
- Data
- Code
directoryLabel: dcv_detections/models
restrict: false
tabIngest: false
---

# dcv_unet_checkpoints.zip

## Purpose

These weights let a reader run the detector on more EM. Terms are defined in the glossary in `README.md`.

## Provenance

Trained with github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/), on 8 x 8 nm images, with focal binary cross-entropy plus Dice loss. `inference/configs/banc_cns_v6.yaml` and `fafb_cell_783_v6.yaml` name the two runs: `unet_20261019_0908_v2_banc_bancsyn8nmraw_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine` (BANC) and `unet_20261019_0801_v2_fafbsoma_fafbsyn8nm_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine` (FAFB).

## Schema

A zip of 2 PyTorch checkpoints, `bancsyn/<run>/best_model.pt`, one per run above. Each holds the network weights and the optimizer state (`opt`).

## Usage

```r
# Python only
```

```python
import torch
ckpt = torch.load("<run>/best_model.pt", map_location="cpu")
```

## Related files

- `dcv_ground_truth_*.zip`: the training annotations.
- github.com/htem/drosophila_dense_core_vesicles (dcv_segmentation/): the model code and configs.
- `banc_888_cell_dcv_v2.parquet`, `fafb_783_cell_dcv_reannot_v2.parquet`: the output.

## Notes

- Each model is for its own connectome. Models trained on a single connectome recalled fewer DCVs in the other.
- Probabilities are thresholded at 0.8 to produce the deposited detections.
- The checkpoints hold optimizer state in `opt`. Inference needs only the weights.
