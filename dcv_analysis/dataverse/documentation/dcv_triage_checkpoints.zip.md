---
filename: dcv_triage_checkpoints.zip
size_bytes: 268548753
size_human: 268.5 MB
md5: 0d152bf4d299428d554c6e2715938b39
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Triage network weights: the networks that make the per-DCV neuropeptide (NP-DCV) call, three
  per connectome (seeds 42, 1, 2), with thresholds, input definition and training cell types. Methods,
  "Triage network". Run with github.com/htem/dcvdetect.'
categories:
- Data
- Code
directoryLabel: dcv_detections/models
restrict: false
tabIngest: false
---

# dcv_triage_checkpoints.zip

## Purpose

These weights let a reader make the NP-DCV call on DCVs detected in more BANC or FAFB EM. An NP-DCV is a DCV that the triage network calls neuropeptidergic. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `O2 cluster script release_models/build_release_models.py`, from the networks trained by `O2 cluster script fig2_final/triage/train_triage.py` on all labeled cell types (2026-11-24). These are the networks that wrote `banc_888_cell_dcv_triage_call.parquet` and `fafb_783_cell_dcv_triage_call.parquet`. Each deposited file holds the weights and plain settings only; every tensor was compared with its source.

## Schema

A zip of 12 files under `dcv_triage_checkpoints/`.

| File | Content |
|---|---|
| `README.md` | Model card: network, input, output, training, limits |
| `triage_models.json` | Per model: classes, threshold on `p_np`, input definition, architecture, training summary, validation numbers, and the sha256 and size of each weights file |
| `banc/dcv-triage-banc-v1-s42.pt`, `-s1.pt`, `-s2.pt` | BANC networks, one per seed (44.8 MB each) |
| `fafb/dcv-triage-fafb-v1-s42.pt`, `-s1.pt`, `-s2.pt` | FAFB networks, one per seed (44.8 MB each) |
| `banc/training_cell_types_banc.csv`, `fafb/training_cell_types_fafb.csv` | The labeled cell types: `cell_type`, `triage_class` (np, nonnp, ser, oa), `class_code` (0 to 3), `split`, `fold` (0 to 4), `n_neurons` |
| `banc/threshold_banc.json`, `fafb/threshold_fafb.json` | How the threshold was set: `t_np`, retention target and retention achieved, per-fold thresholds, held-out true class by call |

Each `.pt` file is a PyTorch dictionary: `state` (state dict of the network), `name`, `dataset`, `seed`, `classes`, `steps`, `dropout`, `format`.

**Network.** ResNet-18 with a 3 x 3 stride-1 first convolution and no max-pool, one input channel, dropout 0.5, four outputs. Softmax gives `p_np`, `p_nonnp`, `p_ser`, `p_oa`.

**Input.** One crop per DCV, 64 x 64 pixels at 4 nm per pixel (256 nm), one section.

| Step | Definition |
|---|---|
| Section | The section of the DCV with the largest area |
| Field | 96 x 96 pixels (384 nm) at 4 nm, centered on the DCV. EM as uint8. BANC: the 4 nm EM. FAFB: the 8 nm EM (FlyWire frame), each pixel repeated twice |
| Own mask | The DCV's own instance in the 16 nm instance volume (`*_cell_dcv_instance_16nm_v6_thr0.8.zarr`); 4 nm pixel `i` takes label pixel `(i + 1) // 4` |
| Crop | 64 x 64 pixels of the field, centered on the centroid of the own mask, zero beyond the field |
| Normalization | Own mask dilated by 6 pixels (24 nm). Reference: 95th percentile of the Gaussian-blurred EM (sigma 3 pixels; EM as 0 to 1) outside the dilated mask. Input: EM / reference - 1 inside the dilated mask, -1 outside |

**Output.** Four probabilities per DCV, the mean over the three networks. The call is `np` when `p_np` is at or above the threshold (BANC 0.1919, FAFB 0.1667; full values in `triage_models.json`), and otherwise the most probable of `nonnp`, `ser`, `oa`.

## Usage

```r
# Python only
```

```python
# with dcvdetect (github.com/htem/dcvdetect), after `dcvdetect detect ... --output run.zarr`:
#   dcvdetect triage run.zarr EM --dataset banc --weights dcv_triage_checkpoints.zip
import dcvdetect
triage = dcvdetect.load_triage("banc", weights="dcv_triage_checkpoints.zip")
called = triage.call(dcvs.table, em, dcvs.labels, voxel_size_nm=(45, 4, 4), detected_with="banc")
called["np_dcv"]          # the NP-DCV call; p_np, p_nonnp, p_ser, p_oa and triage_call are added too
```

## Related files

- `banc_888_cell_dcv_triage_call.parquet`, `fafb_783_cell_dcv_triage_call.parquet`: the calls these networks made on every whole-cell DCV.
- `dcv_unet_checkpoints.zip`: the detector, which runs first.
- `banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.zip`, `fafb_cell_dcv_instance_16nm_v6_thr0.8.zarr.zip`: the instance volumes the masks come from.

## Notes and limits

- Training: every DCV carries the class of its cell type (np, protein-level neuropeptide evidence; nonnp, DCV-poor; ser and oa, verified serotonin and octopamine). BANC 158,212 DCVs of 703 cell types; FAFB 101,280 DCVs of 508 cell types.
- Validation: 5 folds by cell type. Held-out one-vs-rest AUC for np, nonnp, ser, oa: BANC 0.73, 0.79, 0.68, 0.79; FAFB 0.72, 0.74, 0.75, 0.85. The threshold keeps 80% of held-out DCVs of known neuropeptidergic cell types.
- The BANC and FAFB networks are separate and are not interchangeable: the staining of the two datasets differs. Neither is validated on other EM.
- The call is enriched for neuropeptide DCVs; it is not a pure set. Neurons with known neuropeptides hold mostly, but not only, neuropeptide DCVs. Use shares over many DCVs, not single calls.
- The deposited networks saw every labeled cell type. The fold networks behind the held-out numbers are not deposited.
