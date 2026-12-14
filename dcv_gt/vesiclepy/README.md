# VesiclePy vs our DCV detector on the painted soma ground truth

We compared our dense-core vesicle (DCV) detector with VesiclePy, a published vesicle segmentation
toolbox for volume EM. Both were scored on the painted soma cutouts in this repository. We also ran
the reverse test (our models on VesiclePy's own labelled data) and a cross-dataset test (our FAFB model
on BANC ground truth, and the reverse).

**Summary.** Our detector is `dcvdetect`'s default model, `joint_fafb_banc_v1`, one network trained on
FAFB and BANC together. Zero-shot, VesiclePy fails on fly DCVs: it misses most small DCVs in FAFB and
finds almost nothing in BANC. Fine-tuned on our painted cutouts, and with objects made by the same
instancing step as the ground truth and our detector, VesiclePy's network comes closer but stays below
ours in both datasets: per-vesicle precision and recall (IoU >= 0.5) are 0.77 / 0.78 vs 0.83 / 0.83 in
FAFB, and 0.55 / 0.60 vs 0.66 / 0.69 in BANC. Ours is ahead in every DCV size bin. Trained from scratch
on the same cutouts, with no Hydra pre-training, VesiclePy does almost as well as fine-tuned (FAFB
0.75 / 0.75, BANC 0.54 / 0.60). Our earlier per-dataset U-Nets (v2) sit between the two (FAFB
0.74 / 0.79, BANC 0.57 / 0.68). Neither VesiclePy nor our per-dataset models transfer between species
and preparations, and the per-dataset models do not transfer between FAFB and BANC.

**Which model the paper uses.** Every DCV detection and number in the paper, its VesiclePy comparison
included, comes from the per-dataset models (`dcv-fafb-v2` and `dcv-banc-v2` in `dcvdetect`), shown here as
"ours, per-dataset". The joint model was trained later and is what `dcvdetect` runs by default on new data.

All numbers are pooled over the 46 held-out cutouts of each dataset (counts summed over cutouts, then
divided) and rounded to two significant figures. The full-precision values are in `results/`.

## What was compared

**Our detector** (`ours_joint`). `joint_fafb_banc_v1`, the default model of `dcvdetect`: an nnU-Net 2D
network trained on the FAFB and BANC ground truth together, with a 3-section input, thresholded at its
production thresholds (FAFB 0.4, BANC 0.6). Each cutout was predicted by the model of the five-fold
cross-validation (CV) fold that did not train or validate on it; the joint folds use the same test lists
as KMD's folds, in both datasets (`results/joint/joint_fold_check.csv`: 92 of 92 cutouts held out).
Objects are made by KMD's instancing at that threshold. Our scored counts equal the joint model's CV
record in 46 of 46 cutouts of each dataset (`results/joint/joint_cv_record_check.csv`). The production
thresholds were chosen on the pooled CV results, so they correspond to VesiclePy's `_ORACLE` rows
(one threshold chosen on all 46 cutouts), not to its per-fold tuned rows; ours leads either way.

**Our per-dataset models** (`ours`, secondary). The v2 soma models (one for FAFB, one for BANC): a 2.5D
U-Net, thresholded at 0.8, on the same CV folds. These were the first comparison's "ours". Our
re-inferred maps reproduce KMD's pooled CV voxel precision and recall exactly
(`results/zeroshot/kmd_check_*.csv`).

**VesiclePy** (Adhinarta et al., 2025; code at d5d65fa). Its segmentation network `ves_seg` is a
PyTorch Connectomics 3D U-Net (`unet_3d`, input 9 x 65 x 65 voxels) that predicts a binary map, an
instance contour and a distance map. A watershed (`bcd_watershed`) turns these into one id per
vesicle. `ves_seg` segments all vesicles, clear and dense-core. A separate classifier, `ves_cls`, labels
each vesicle as clear (CV), dense-core (DV) or dense-core with a halo (DVH). The released checkpoint
was trained on high-pressure-frozen serial EM of *Hydra vulgaris* at 30 x 8 x 8 nm (z, y, x).

**Ground truth.** The 46 FAFB and 46 BANC painted soma cutouts documented in this repository: the union
of KMD's five CV test lists. Each cutout has 6 painted sections (8 with one context section on each
side), 8 nm in xy, 40 nm (FAFB) or 45 nm (BANC) in z. The painting is a binary DCV mask, with DCVs
narrower than 50 nm removed. Ground-truth objects are made from the mask with KMD's deployed 2D
watershed and 3D stitching. After the 50 nm floor and the border rule below, FAFB has 9,637 scored DCVs
and BANC 12,973.

**Scored region.** Voxels inside the cell segmentation (`cell_seg`), minus a 64 px border, on the 6
painted sections. These are KMD's CV settings.

**Metrics** (`code/score_dcv_pr.py`, one scorer for both models):
- *Voxel* precision and recall. For our detector the voxel mask is probability >= 0.8; for VesiclePy it
  is its final instance mask.
- *Object* precision and recall, two one-to-one matching rules: 3D IoU >= 0.5 ("IoU"), or 3D
  centroids within 50 nm ("centroid"). The 50 nm diameter floor is applied to every predicted object
  set.
- *Detection rate by size*: the fraction of ground-truth DCVs matched, in bins of largest-section
  diameter.

The object numbers here use IoU matching, which is stricter than the instance metric of KMD's CV
(overlap >= 0.25). Under KMD's metric the joint model's object precision and recall are 0.91 / 0.89
(FAFB) and 0.80 / 0.83 (BANC) (`results/joint/joint_cv_record_check.csv`); the per-dataset models'
are 0.83 / 0.88 and 0.72 / 0.84 (`results/zeroshot/ours_kmd_instance_check.csv`). The cross-dataset table below
uses KMD's metric.

## Decisions

1. **Zero-shot and fine-tuned.** Zero-shot alone tests only whether a Hydra-trained model works on fly
   EM. Fine-tuning tests whether the VesiclePy architecture can learn our task.
2. **Soma cutouts only.** Our detectors' training also used KMD's whole-cell cutouts in every CV fold,
   so those cutouts are never held out and were not scored. They were not used to fine-tune VesiclePy.
   The joint model's folds also train on the other dataset's soma cutouts (its other four folds). These
   differences in training data favour our detector.
3. **Dense-core filter.** Zero-shot, `ves_seg` finds all vesicles, so the primary zero-shot arm keeps
   only the instances that `ves_cls` calls DV or DVH ("dense-core"). The unfiltered arm ("all
   vesicles") is a reference. After fine-tuning, `ves_seg` was trained on DCVs only, so its unfiltered
   output is already a DCV call. We report it beside the dense-core arm, which tests whether the
   released classifier still helps.
4. **Thresholds.** VesiclePy is reported at its default watershed settings (thres3 0.3, thres4 0.35)
   and at tuned settings. For each held-out fold, the setting with the highest pooled voxel F1 on the
   other four folds was chosen from a grid (thres3 0.1-0.6 x thres4 0.1-0.65 x small-object size 128,
   64, 32) and applied to the held-out fold. Our detectors stay at their production thresholds (joint
   model FAFB 0.4, BANC 0.6; per-dataset models 0.8).
5. **Input.** VesiclePy's CLAHE (clip 2.0, 7 x 7 tiles) on the 8-section cutout, plus one reflected
   section at each end to reach its 9-section input. The cutouts are already 8 nm in xy, so nothing was
   resampled, and predictions lie on the ground-truth grid voxel for voxel. Sections stay at their
   native thickness (40 or 45 nm, against VesiclePy's 30 nm).
6. **Fine-tuning recipe** (`code/train_ft.py`, `code/prep_ft_data.py`). VesiclePy's own "continue
   retraining from a checkpoint" recipe, starting from its released checkpoint, with five folds that
   match our CV folds. For held-out fold k, training used the cutouts of the other four folds, minus
   one validation cutout from each (31-37 training and 4 validation cutouts per fold). Targets are
   KMD's instancing of our DCV mask. Each fold trained for 10,000 iterations (learning rate 0.002,
   batch 32, 500-iteration warm-up). A checkpoint and a validation loss were saved every 1,000
   iterations; the checkpoint with the lowest validation loss was used (iterations 2,000-9,000;
   `results/finetune/ft_training.csv`). The held-out fold was never read during training.
7. **Two recipe fixes.** A first round of fine-tuning had two defects, and all ten fold models were
   retrained with the corrected recipe. Round-1 numbers are void and are not in this directory.
   - Painted voxels outside `cell_seg` were not zeroed in the training labels. They now are; the
     valid mask is `cell_seg` on the 6 painted sections.
   - Checkpoint selection ignored validation losses that were NaN. It now matches losses to
     checkpoints NaN-aware, and warns if it falls back to the last checkpoint.
8. **Instancing control: the primary fine-tuned arm.** The ground-truth objects and our objects are both
   made by KMD's instancing (a 2D watershed and 3D stitching of a binary mask), while VesiclePy makes
   its objects with its own watershed. A review asked whether this difference, not the network, caused
   VesiclePy's lower per-vesicle recall. The control arm (`vesiclepy_ft_kmdinst_tunedvox`) thresholds
   VesiclePy's foreground (binary) channel and splits it into objects with KMD's instancing, then
   applies the same 50 nm floor and scorer (`code/vpy_postproc_controls.py --kmdinst-only`,
   `code/aggregate_controls.py`). The threshold (0.3-0.9 in steps of 0.1) was chosen for each held-out
   fold by pooled voxel F1 on the other four folds, as for the watershed arms; the fine-tuned models
   chose 0.6-0.8. This arm has no size gate beyond the 50 nm floor that the ground truth also has. It
   is the primary fine-tuned arm; the watershed arms are secondary.

## Results

### Zero-shot (`results/zeroshot/pooled_metrics.csv`)

| dataset | arm | voxel P | voxel R | voxel F1 | IoU P | IoU R | centroid P | centroid R | n pred |
|---|---|---|---|---|---|---|---|---|---|
| FAFB | **ours, joint (0.4)** | 0.87 | 0.85 | 0.86 | 0.83 | 0.83 | 0.89 | 0.89 | 9,629 |
| FAFB | ours, per-dataset (0.8) | 0.89 | 0.76 | 0.82 | 0.74 | 0.79 | 0.82 | 0.89 | 10,395 |
| FAFB | VesiclePy dense-core, default | 0.72 | 0.70 | 0.71 | 0.71 | 0.31 | 0.81 | 0.36 | 4,254 |
| FAFB | VesiclePy dense-core, tuned | 0.75 | 0.69 | 0.72 | 0.73 | 0.33 | 0.80 | 0.36 | 4,319 |
| FAFB | VesiclePy all vesicles, default | 0.69 | 0.74 | 0.71 | 0.68 | 0.33 | 0.77 | 0.37 | 4,648 |
| BANC | **ours, joint (0.6)** | 0.81 | 0.74 | 0.77 | 0.66 | 0.69 | 0.76 | 0.80 | 13,551 |
| BANC | ours, per-dataset (0.8) | 0.80 | 0.69 | 0.74 | 0.57 | 0.68 | 0.69 | 0.81 | 15,321 |
| BANC | VesiclePy dense-core, default | 0.52 | 0.18 | 0.18 | 0.39 | 0.038 | 0.47 | 0.046 | 1,254 |
| BANC | VesiclePy dense-core, tuned | 0.43 | 0.20 | 0.17 | 0.27 | 0.028 | 0.44 | 0.045 | 1,350 |
| BANC | VesiclePy all vesicles, default | 0.54 | 0.33 | 0.35 | 0.42 | 0.075 | 0.49 | 0.087 | 2,287 |

Zero-shot, VesiclePy finds about a third of the FAFB DCVs as objects and almost none of the BANC DCVs.
Its classifier removes 12% of FAFB instances and 42% of BANC instances as clear vesicles
(`classifier_counts.csv`). Tuning changes voxel F1 by 0.01 or less. In the BANC overlay, VesiclePy
segments nothing in a window with about 100 painted DCVs; BANC DCVs there look pale with dark rims.

### Fine-tuned

**Primary arm: fine-tuned network, objects from our instancing**
(`results/finetune_instancing_control/kmdinst_controls_pooled_metrics.csv`)

| dataset | arm | voxel P | voxel R | voxel F1 | IoU P | IoU R | centroid P | centroid R | n pred |
|---|---|---|---|---|---|---|---|---|---|
| FAFB | **ours, joint (0.4)** | 0.87 | 0.85 | 0.86 | 0.83 | 0.83 | 0.89 | 0.89 | 9,629 |
| FAFB | ours, per-dataset (0.8) | 0.89 | 0.76 | 0.82 | 0.74 | 0.79 | 0.82 | 0.89 | 10,395 |
| FAFB | VesiclePy fine-tuned, our instancing | 0.82 | 0.82 | 0.82 | 0.77 | 0.78 | 0.85 | 0.87 | 9,844 |
| FAFB | VesiclePy zero-shot, our instancing | 0.71 | 0.75 | 0.73 | 0.66 | 0.46 | 0.78 | 0.54 | 6,731 |
| BANC | **ours, joint (0.6)** | 0.81 | 0.74 | 0.77 | 0.66 | 0.69 | 0.76 | 0.80 | 13,551 |
| BANC | ours, per-dataset (0.8) | 0.80 | 0.69 | 0.74 | 0.57 | 0.68 | 0.69 | 0.81 | 15,321 |
| BANC | VesiclePy fine-tuned, our instancing | 0.72 | 0.73 | 0.73 | 0.55 | 0.60 | 0.68 | 0.74 | 13,998 |
| BANC | VesiclePy zero-shot, our instancing | 0.49 | 0.37 | 0.37 | 0.31 | 0.13 | 0.45 | 0.19 | 5,475 |

With our instancing, fine-tuned VesiclePy's per-vesicle recall in FAFB rises from 0.62 (its own
watershed) to 0.78, against 0.79 for our per-dataset model and 0.83 for the joint model. Most of the
per-vesicle gap with the watershed arm was therefore post-processing, not DCVs the network missed.
Tuning the threshold on per-vesicle F1 instead of voxel F1 changes little (`tunedves` rows: FAFB
0.78 / 0.78, BANC 0.59 / 0.60). The `_ORACLE` rows choose one threshold on all 46 cutouts and are an
upper bound, not a held-out result; they are the like-for-like comparison for the joint model's
production thresholds. The best of them reaches per-vesicle F1 0.78 in FAFB and 0.60 in BANC, against
0.83 and 0.67 for the joint model.

**Secondary arms: fine-tuned network, VesiclePy's own watershed** (`results/finetune/ft_pooled_metrics.csv`)

| dataset | arm | voxel P | voxel R | voxel F1 | IoU P | IoU R | centroid P | centroid R | n pred |
|---|---|---|---|---|---|---|---|---|---|
| FAFB | **ours, joint (0.4)** | 0.87 | 0.85 | 0.86 | 0.83 | 0.83 | 0.89 | 0.89 | 9,629 |
| FAFB | ours, per-dataset (0.8) | 0.89 | 0.76 | 0.82 | 0.74 | 0.79 | 0.82 | 0.89 | 10,395 |
| FAFB | VesiclePy fine-tuned, dense-core, default | 0.92 | 0.69 | 0.79 | 0.82 | 0.49 | 0.87 | 0.52 | 5,782 |
| FAFB | VesiclePy fine-tuned, dense-core, tuned | 0.91 | 0.72 | 0.81 | 0.80 | 0.59 | 0.88 | 0.65 | 7,111 |
| FAFB | VesiclePy fine-tuned, unfiltered, default | 0.92 | 0.71 | 0.80 | 0.81 | 0.50 | 0.87 | 0.54 | 6,008 |
| FAFB | VesiclePy fine-tuned, unfiltered, tuned | 0.91 | 0.75 | 0.82 | 0.79 | 0.62 | 0.87 | 0.69 | 7,563 |
| BANC | **ours, joint (0.6)** | 0.81 | 0.74 | 0.77 | 0.66 | 0.69 | 0.76 | 0.80 | 13,551 |
| BANC | ours, per-dataset (0.8) | 0.80 | 0.69 | 0.74 | 0.57 | 0.68 | 0.69 | 0.81 | 15,321 |
| BANC | VesiclePy fine-tuned, dense-core, default | 0.90 | 0.33 | 0.48 | 0.68 | 0.20 | 0.81 | 0.24 | 3,780 |
| BANC | VesiclePy fine-tuned, dense-core, tuned | 0.88 | 0.38 | 0.53 | 0.65 | 0.30 | 0.80 | 0.37 | 6,041 |
| BANC | VesiclePy fine-tuned, unfiltered, default | 0.88 | 0.54 | 0.67 | 0.65 | 0.30 | 0.80 | 0.36 | 5,928 |
| BANC | VesiclePy fine-tuned, unfiltered, tuned | 0.87 | 0.61 | 0.72 | 0.63 | 0.43 | 0.79 | 0.54 | 8,941 |

After fine-tuning, the dense-core classifier removes 5.6-8.2% of FAFB detections and 32-35% of BANC
detections (`ft_classifier_counts.csv`), and lowers recall in both datasets, so it no longer helps.
The per-fold spread is in `ft_per_fold.csv` and `kmdinst_controls_per_fold.csv`.

**Detection rate by DCV diameter** (IoU rule; `results/joint/joint_size_bins.csv`, `results/zeroshot/size_bins.csv`,
`results/finetune_instancing_control/kmdinst_controls_size_bins.csv`,
`results/finetune/ft_size_bins.csv`). "Fine-tuned" is the primary arm (our instancing); "watershed" is
the fine-tuned network with VesiclePy's watershed (unfiltered, tuned). "Joint" is our detector;
"per-dataset" our v2 models.

| diameter (nm) | FAFB joint | FAFB per-dataset | FAFB zero-shot (dense-core) | FAFB fine-tuned | FAFB watershed | BANC joint | BANC per-dataset | BANC zero-shot | BANC fine-tuned | BANC watershed |
|---|---|---|---|---|---|---|---|---|---|---|
| 50-60 | 0.25 | 0.28 | 0 | 0.19 | 0.035 | 0.16 | 0.18 | 0 | 0.10 | 0.031 |
| 60-70 | 0.60 | 0.64 | 0.0099 | 0.52 | 0.29 | 0.41 | 0.44 | 0 | 0.27 | 0.097 |
| 70-80 | 0.74 | 0.73 | 0.022 | 0.66 | 0.49 | 0.59 | 0.61 | 0 | 0.48 | 0.27 |
| 80-90 | 0.78 | 0.78 | 0.034 | 0.72 | 0.54 | 0.72 | 0.73 | 0.00056 | 0.59 | 0.42 |
| 90-100 | 0.81 | 0.79 | 0.11 | 0.75 | 0.59 | 0.73 | 0.72 | 0.0050 | 0.66 | 0.52 |
| 100-120 | 0.84 | 0.79 | 0.31 | 0.80 | 0.66 | 0.78 | 0.75 | 0.020 | 0.68 | 0.56 |
| 120-150 | 0.90 | 0.86 | 0.52 | 0.88 | 0.73 | 0.81 | 0.78 | 0.090 | 0.73 | 0.55 |
| >= 150 | 0.92 | 0.85 | 0.67 | 0.89 | 0.73 | 0.79 | 0.71 | 0.14 | 0.74 | 0.53 |

The joint model detects a larger share than fine-tuned VesiclePy in every size bin of both datasets.
In FAFB it matches 7,952 DCVs against VesiclePy's 7,561; in BANC 8,941 against 7,754. Against our
per-dataset models it gains at 90 nm and above and loses a few points under 70 nm (FAFB 7,952 vs
7,647 matched; BANC 8,941 vs 8,769).

### Trained from scratch on our ground truth (method vs method)

KMD asked for VesiclePy trained from scratch on our painted DCVs rather than fine-tuned, so that the
comparison is between methods, not between a pre-trained model and ours.

**VesiclePy's channels.** VesiclePy's U-Net takes ONE input channel, CLAHE-enhanced EM
(`ves_seg/configs/03_base.yaml`: `IN_PLANES: 1`, input [9, 65, 65]). Its three channels are OUTPUTS
(`bcd_config.yaml`: `OUT_PLANES: 3`, targets binary `0`, contour `4-0-1`, distance `5-3d-1-0-1.0`),
which `bcd_watershed` turns into instances. Our detector also takes EM only (3 sections, 2.5D).

**Recipe.** Identical to the fine-tuned arm (same 5 folds per dataset, same training cutouts and the
same 4-cutout validation slice per fold, same targets with labels outside `cell_seg` zeroed, checkpoint
by lowest validation loss every 1,000 iterations, same inference, post-processing and scorer). The only
change is random initialisation (`train_ft.py --init random`). Solver: VesiclePy's own from-scratch
values from `03_base.yaml` (learning rate 0.02, batch 96, WarmupCosineLR, PyTorch Connectomics'
default warm-up of 1,000), except the length. Their 1,000,000 iterations would take months on our GPUs;
we used the 24,000 steps of our v2 detector (`train/train_v2.py` `MAX_STEPS`, in htem/dcv-segmentation).
Per step this is about 3.6 M input voxels for VesiclePy (96 x 9 x 65 x 65) against about 4.9 M for ours
(16 x 3 x 320 x 320), so the two budgets are of the same order.

**Training** (`results/scratch/scratch_training.csv`). One Quadro RTX 6000 (24 GB) per fold model.
Wall time FAFB 6.5-7.2 h, BANC 10.6-11.8 h (about 90 GPU-hours for the 10 models). Chosen checkpoints
14,000-24,000; 6 of 10 at 20,000 or later, and validation loss was still falling slowly at the end,
so a longer schedule might help a little.

**Results** (`results/scratch/scratch_kmdinst_controls_pooled_metrics.csv`,
`results/scratch/scratch_pooled_metrics.csv`; fine-tuned rows repeated from above for comparison)

| dataset | arm | voxel P | voxel R | voxel F1 | IoU P | IoU R | centroid P | centroid R | n pred |
|---|---|---|---|---|---|---|---|---|---|
| FAFB | **ours, joint (0.4)** | 0.87 | 0.85 | 0.86 | 0.83 | 0.83 | 0.89 | 0.89 | 9,629 |
| FAFB | ours, per-dataset (0.8) | 0.89 | 0.76 | 0.82 | 0.74 | 0.79 | 0.82 | 0.89 | 10,395 |
| FAFB | VesiclePy from scratch, our instancing | 0.82 | 0.78 | 0.80 | 0.75 | 0.75 | 0.85 | 0.86 | 9,730 |
| FAFB | VesiclePy fine-tuned, our instancing | 0.82 | 0.82 | 0.82 | 0.77 | 0.78 | 0.85 | 0.87 | 9,844 |
| FAFB | VesiclePy from scratch, its watershed (unfiltered, tuned) | 0.91 | 0.74 | 0.81 | 0.79 | 0.61 | 0.88 | 0.68 | 7,411 |
| FAFB | VesiclePy from scratch, its watershed (unfiltered, default) | 0.91 | 0.70 | 0.80 | 0.81 | 0.51 | 0.88 | 0.55 | 6,013 |
| FAFB | VesiclePy from scratch, its watershed + dense-core filter, tuned | 0.91 | 0.71 | 0.80 | 0.80 | 0.59 | 0.88 | 0.64 | 7,013 |
| BANC | **ours, joint (0.6)** | 0.81 | 0.74 | 0.77 | 0.66 | 0.69 | 0.76 | 0.80 | 13,551 |
| BANC | ours, per-dataset (0.8) | 0.80 | 0.69 | 0.74 | 0.57 | 0.68 | 0.69 | 0.81 | 15,321 |
| BANC | VesiclePy from scratch, our instancing | 0.72 | 0.71 | 0.71 | 0.54 | 0.60 | 0.69 | 0.77 | 14,511 |
| BANC | VesiclePy fine-tuned, our instancing | 0.72 | 0.73 | 0.73 | 0.55 | 0.60 | 0.68 | 0.74 | 13,998 |
| BANC | VesiclePy from scratch, its watershed (unfiltered, tuned) | 0.86 | 0.63 | 0.73 | 0.65 | 0.46 | 0.81 | 0.57 | 9,184 |
| BANC | VesiclePy from scratch, its watershed (unfiltered, default) | 0.88 | 0.57 | 0.69 | 0.67 | 0.32 | 0.82 | 0.39 | 6,207 |
| BANC | VesiclePy from scratch, its watershed + dense-core filter, tuned | 0.86 | 0.40 | 0.54 | 0.66 | 0.32 | 0.81 | 0.40 | 6,307 |

Thresholds were tuned on the training folds only (our-instancing threshold 0.6 in four FAFB folds and
0.8 in one; 0.7 in four BANC folds and 0.8 in one; `scratch_kmdinst_controls_tuned_settings.csv`).
From scratch, VesiclePy's network is at most 0.03 below the fine-tuned network on every per-vesicle
number. Against our per-dataset models the gap is the same as for the fine-tuned network: none in FAFB
(per-vesicle F1 0.75 vs 0.76), a recall gap in BANC (0.60 vs 0.68). Against the joint model it is
larger (per-vesicle F1 FAFB 0.75 vs 0.83, BANC 0.57 vs 0.67). Hydra pre-training therefore adds little once the
network is trained on our cutouts. By size (`scratch_kmdinst_controls_size_bins.csv`), the from-scratch
network finds DCVs under 90 nm at the same rates as the fine-tuned one (FAFB 1,717 vs 1,751 of 2,723;
BANC 2,372 vs 2,150 of 4,960). Its own watershed again costs per-vesicle recall (FAFB 0.61, BANC 0.46),
and the dense-core filter again removes 7.8% of FAFB and 31% of BANC tuned detections
(`scratch_classifier_counts.csv`). Per-fold spread: `scratch_per_fold.csv`,
`scratch_kmdinst_controls_per_fold.csv`.

**Checks** (`code/check_scratch.py`). Per-cutout rows sum to the pooled counts for both datasets; GT
counts equal the other arms' (FAFB 9,637, BANC 12,973 scored DCVs); every test cutout is outside its
fold model's training and validation slices; and the voxel counts of one cutout (FAFB dcvsoma51, fold 0,
threshold 0.6) recomputed by hand from the saved prediction equal the table exactly (TP 208,879,
FP 105,331, FN 14,357).

### Reverse transfer: our models on VesiclePy's Hydra data (`results/reverse_transfer/`)

This test and the cross-dataset test below used the per-dataset v2 models, not the joint model. The
joint model on Hydra, before and after fine-tuning on VesiclePy's labels, is the worked example in the
`dcvdetect` README (zero-shot it finds none of the Hydra DCVs; after 206 s of fine-tuning, F1 0.47).

VesiclePy ships one labelled volume, 7-13 (80 x 1000 x 1000 voxels at 30 x 8 x 8 nm, already
CLAHE-enhanced), with a segmentation of large vesicles of every class. Its ids are uint8 and wrap
around, and its class file is the classifier's own output, not human labels. We therefore scored 7-13
as binary ground truth: all large vesicles, 614 objects after KMD's re-instancing, inside the neuron
mask. Scoring used `dcvdetect.evaluate` (KMD's rules) at threshold 0.8; VesiclePy is scored on its
instance masks.

| arm | voxel P | voxel R | object P | object R | n pred |
|---|---|---|---|---|---|
| ours, FAFB model | 0.095 | 0.000066 | 0 | 0 | 11 |
| ours, BANC model | 0.50 | 0.0025 | 0.18 | 0.0098 | 50 |
| VesiclePy, all vesicles | 0.69 | 0.88 | 0.84 | 0.87 | 624 |
| VesiclePy, dense-core | 0.71 | 0.52 | 0.84 | 0.52 | 379 |

The dense-core arm's recall against all large vesicles is the share it calls dense-core, not a miss
rate. Lowering our threshold to 0.3 does not help (FAFB 0 of 614 detected, BANC 10 of 614).

VesiclePy also ships SHL55: 2,757 per-vesicle patches (5 x 31 x 31 voxels) with human class labels.
Share of each class called a DCV at threshold 0.8 (`reverse_transfer_shl55_rates.csv`):

| arm | clear, CV (n = 629) | dense-core, DV (n = 2,094) | dense-core with halo, DVH (n = 34) |
|---|---|---|---|
| ours, FAFB model | 6.7% | 8.7% | 2.9% |
| ours, BANC model | 25% | 1.4% | 21% |
| VesiclePy classifier (probably trained on these cells) | 32% | 92% | 59% |

For CV, the share called a DCV is a false-positive rate. Controls (`reverse_transfer_controls.csv`):
VesiclePy's CLAHE applied to our fly cutouts changes our object recall by at most 0.06, and a fly DCV
predicted as a lone 5 x 31 x 31 patch is called as often as in its full cutout (FAFB 96% vs 97%, BANC
94% vs 95%). So neither the contrast enhancement nor the patch format explains the failure. Two
independent scorers (`dcvdetect` and KMD's `evaluate_model.py`) agree count for count
(`reverse_transfer_crosscheck.csv`).

### Cross-dataset: FAFB model on BANC, BANC model on FAFB (`results/cross_dataset/`)

Each production soma model was run on all 46 cutouts of the other dataset; neither model saw the other
dataset during training or checkpoint selection. Scoring used KMD's `evaluate_model.py` with his CV
settings (instance overlap 0.25), threshold 0.8.

| model | ground truth | GT DCVs | voxel P | voxel R | object P | object R |
|---|---|---|---|---|---|---|
| FAFB production | BANC | 13,302 | 0.59 | 0.10 | 0.50 | 0.24 |
| BANC production | FAFB | 10,105 | 0.95 | 0.030 | 0.76 | 0.056 |
| FAFB five-fold CV | FAFB | 10,105 | 0.89 | 0.76 | 0.83 | 0.88 |
| BANC five-fold CV | BANC | 13,302 | 0.80 | 0.69 | 0.72 | 0.84 |

No threshold rescues the transfer: voxel average precision is 0.18 (FAFB to BANC) and 0.17 (BANC to
FAFB), and the best voxel F1 over all thresholds is 0.30 and 0.29. Every DCV detection in the
manuscript uses the model trained on the same dataset.

## Conclusions

1. **Zero-shot, VesiclePy fails on fly DCVs.** Trained on Hydra, it finds 31% of FAFB DCVs and 3.8% of
   BANC DCVs as objects (dense-core arm). In FAFB it finds at most 3.4% of DCVs under 90 nm, against
   0.25-0.78 for our detector; in BANC it finds at most 14% in any size bin.
2. **Fine-tuned on our painted cutouts, VesiclePy's network stays below our joint model in both
   datasets, once objects are made the same way.** Per-vesicle precision and recall are 0.77 / 0.78 vs
   0.83 / 0.83 in FAFB, and 0.55 / 0.60 vs 0.66 / 0.69 in BANC. Voxel F1 is 0.82 vs 0.86 (FAFB) and
   0.73 vs 0.77 (BANC). The joint model detects more DCVs in every size bin. Against our per-dataset
   models, fine-tuned VesiclePy was level in FAFB (0.77 / 0.78 vs 0.74 / 0.79) and lower in recall in
   BANC (0.60 vs 0.68). With VesiclePy's own watershed, per-vesicle recall is much lower (0.62 and
   0.43), so most of its shortfall there came from post-processing.
3. **Trained from scratch on our cutouts (method vs method), VesiclePy does almost as well as
   fine-tuned.** With our instancing, per-vesicle precision and recall are 0.75 / 0.75 in FAFB and
   0.54 / 0.60 in BANC, against 0.83 / 0.83 and 0.66 / 0.69 for the joint model. Its pre-training on
   Hydra contributes little.
4. **No per-dataset detector transfers between species and preparations, or between FAFB and BANC.** Our fly models
   find almost none of the large vesicles in VesiclePy's Hydra volume. Each of our models loses most of
   its recall on the other fly dataset (object recall 0.24 and 0.056). The differences between Hydra and
   fly data (organism, high-pressure freezing vs chemical fixation, 30 vs 40-45 nm sections, vesicle
   size of about 220 nm in Hydra) are confounded, so these tests cannot say which one causes the
   failure.
5. **VesiclePy's dense-core classifier does not help on fly EM after fine-tuning.** It removes a third
   of the fine-tuned BANC detections, and recall falls with them.

**Caveats.**
- Our detectors are compared at one fixed operating point each (joint FAFB 0.4, BANC 0.6; per-dataset
  0.8). The joint thresholds were chosen on the pooled CV results, while VesiclePy's tuned thresholds
  were chosen on the training folds only; its `_ORACLE` rows are the like-for-like comparison, and the
  joint model leads them too.
- The joint model trains on both datasets (each fold on the other four folds of FAFB and of BANC) plus
  whole-cell cutouts; VesiclePy was fine-tuned on one dataset's soma cutouts at a time.
- Ground-truth objects are made by our instancing step. The primary fine-tuned arm uses the same step,
  so it measures VesiclePy's network, not its full pipeline.
- Our fold models also trained on the whole-cell cutouts; fine-tuned VesiclePy did not see them. Fine-tuning ran
  for 10,000 iterations, and training from scratch for 24,000 (our detector's budget), far fewer than
  VesiclePy's own 1,000,000 iterations. One training seed per fold. Longer
  training or more data might narrow the gap.
- VesiclePy's input differs from its training data in section thickness (40 or 45 nm vs 30 nm), and
  our raw EM was given its CLAHE.
- In the reverse test, small vesicles in 7-13 are unlabelled, so our predictions on them count as false
  positives. The SHL55 DVH class has 34 vesicles. Volume 7-13 may be in VesiclePy's own training or
  validation data.

## Figures (`figures/`)

- `soma_dcv_vesiclepy_page_combined.png`: the comparison page (an unnumbered exploratory page, not in
  the manuscript; drawn before the joint model, so "ours" there is the per-dataset v2 models). (a) Voxel precision against recall, FAFB and BANC; large points pooled, small points
  per fold; grey curves of constant F1. Magenta, ours; violet, fine-tuned VesiclePy (filled, our
  instancing; open, its watershed); blue, zero-shot VesiclePy dense-core (filled, default; open,
  tuned); pale blue, zero-shot all vesicles. (b) The same per vesicle (IoU >= 0.5). (c) Fraction of
  painted DCVs detected by diameter. (d) One painted section each from FAFB dcvsoma51 and BANC
  bancdcvsoma000 (both held out in fold 0): EM, painted DCVs, ours, zero-shot VesiclePy and fine-tuned
  VesiclePy (our instancing); gold outlines, painted DCVs; scale bar 500 nm.

- `overlay_fafb_dcvsoma51.png`: FAFB cutout dcvsoma51 (CV fold 0), ground truth, our prediction and
  zero-shot VesiclePy. The instances VesiclePy calls dense-core sit on painted DCVs.
- `overlay_banc_bancdcvsoma000.png`: BANC cutout bancdcvsoma000, the same panels. Zero-shot VesiclePy
  segments nothing in a window with about 100 painted DCVs.
- `reverse_transfer_overlay_7-13.png`: VesiclePy's volume 7-13, section 44, a 3.8 um window: EM,
  VesiclePy's large-vesicle ground truth, our FAFB model, our BANC model, VesiclePy (all vesicles) and
  VesiclePy (dense-core). VesiclePy outlines nearly every labelled vesicle. Our FAFB model marks none of
  them and fires only on 50-70 nm dark puncta in one unlabelled multivesicular-body-like compartment.
  Our BANC model marks a handful of small objects.

## Results files

| directory | files |
|---|---|
| `results/joint/` | our detector, `joint_fafb_banc_v1`: `joint_pooled_metrics.csv` (`ours_joint` and the per-dataset `ours`, same scorer), `joint_per_fold.csv`, `joint_per_cutout.csv`, `joint_size_bins.csv`, `joint_cv_record_check.csv` (our counts equal the joint CV record), `joint_fold_check.csv` (every test cutout outside its fold model's training and validation) |
| `results/zeroshot/` | `pooled_metrics.csv` (dataset x arm), `per_cutout.csv`, `size_bins.csv`, `tuned_settings.csv` (setting chosen per held-out fold), `classifier_counts.csv`, `kmd_check_{fafb,banc}.csv` and `ours_kmd_instance_check.csv` (our maps reproduce KMD's CV) |
| `results/finetune/` | `ft_pooled_metrics.csv`, `ft_per_fold.csv`, `ft_size_bins.csv`, `ft_tuned_settings.csv`, `ft_classifier_counts.csv`, `ft_training.csv` (per fold model: cutouts, iterations, chosen checkpoint, losses) |
| `results/finetune_instancing_control/` | `kmdinst_controls_pooled_metrics.csv` (primary fine-tuned arm `vesiclepy_ft_kmdinst_tunedvox`, the per-vesicle-tuned `tunedves` variant, the zero-shot network with our instancing, and `_ORACLE` upper bounds), `kmdinst_controls_per_fold.csv`, `kmdinst_controls_size_bins.csv`, `kmdinst_controls_tuned_settings.csv`, `kmdinst_controls_oracle.csv` |
| `results/scratch/` | from-scratch arm: `scratch_kmdinst_controls_pooled_metrics.csv` (primary arm `vesiclepy_scratch_kmdinst_tunedvox`, the `tunedves` variant, `_ORACLE` upper bounds), `scratch_kmdinst_controls_{per_fold,size_bins,tuned_settings,oracle}.csv`; its own watershed: `scratch_pooled_metrics.csv` (with ours and zero-shot), `scratch_per_fold.csv`, `scratch_size_bins.csv`, `scratch_tuned_settings.csv`, `scratch_classifier_counts.csv`; `scratch_training.csv` (per fold model: cutouts, iterations, LR, batch, GPU, wall time, chosen checkpoint, validation losses) |
| `results/reverse_transfer/` | `reverse_transfer_volume_7-13.csv` (threshold sweep), `reverse_transfer_volume_7-13_pred_objects.csv`, `reverse_transfer_shl55_rates.csv`, `reverse_transfer_inventory.csv` (what VesiclePy ships and what was used), `reverse_transfer_controls.csv`, `reverse_transfer_crosscheck.csv` |
| `results/cross_dataset/` | `pooled_cross_dataset.csv` (thresholds 0.3-0.9, cross and in-dataset), `per_cutout_cross_dataset.csv` |

## Code and run order (`code/`)

The scripts ran on a Slurm cluster. Set three environment variables before submitting:

| Variable | Meaning | Default |
|---|---|---|
| `DCV_SSL_DATA1` | parent of the working directory `CMP=$DCV_SSL_DATA1/vesiclepy_cmp` (venv, inputs, predictions, `logs/`; copy `code/` to `$CMP/scripts`) | `/path/to/dcv_ssl` |
| `DCV_DETECTOR_ROOT` | `KD`: a checkout of the detector repository (`dcv_segmentation/` here) with the ground-truth zarrs, CV lists and fold checkpoints; read-only | `/path/to/banc_dcv` |
| `DCV_BASE_PYTHON` | python 3.11 with torch 2.3.1+cu121, on which `setup_env.sbatch` builds the venv | `python3` |

Submit from `$CMP` with `sbatch --export=ALL`: the `#SBATCH -o` lines write to `logs/` relative to the
submission directory. The `-A` (account) and `-p` (partition) lines name our cluster's and need yours.
The CV lists under `dcv_segmentation/train/dataset/` hold `/path/to/banc_dcv/...` placeholders (see
`dcv_segmentation/README.md`). All package installs ran inside sbatch jobs, never on a login node.

**Environment.** `setup_env.sbatch`: a venv over python 3.11 with torch 2.3.1+cu121; legacy PyTorch
Connectomics at 8f242a5a (VesiclePy needs its yacs/`Trainer` API, which the current rewrite lacks), and
`em_util`; monai 1.4.0 installed without dependencies (it declares numpy < 2). `pilot_gpu.sbatch` +
`pilot_load_checkpoint.py` check that the VesiclePy checkpoint loads with every key matched.
`inspect_gt.sbatch` + `inspect_gt.py` inventory the 92 cutouts.

**Zero-shot.**
1. `pilot_zeroshot.sbatch`: one cutout end to end, with the check that our map reproduces KMD's
   per-cutout voxel P/R (dcvsoma51: 0.9139 / 0.8129).
2. `infer_all.sbatch` (`DS=fafb`, `DS=banc`; GPU): `predict_ours.py` (held-out maps from the fold
   checkpoints) and `predict_vesiclepy.py` (CLAHE, padding, VesiclePy network output).
3. `check_kmd.sbatch`: our maps against KMD's pooled CV numbers (`score_dcv_pr.py --check-kmd`).
4. `postproc_array.sbatch` (92 elements): `vpy_postproc.py` runs the watershed grid and the `ves_cls`
   filter (`vpy_classify.py`) and scores every arm with `score_dcv_pr.py`.
5. `aggregate.sbatch`: `aggregate_vpy.py` pools, tunes per held-out fold and writes the zero-shot tables.
6. `overlay_agg.sbatch`: `render_overlay.py` draws an overlay.

**Fine-tuned.**
1. `prep_ft.sbatch`: `prep_ft_data.py` writes the training image, instance labels and valid mask per
   cutout; `check_targets.sbatch` re-renders the target checks for inspection by eye.
2. `train_fold.sbatch` (`DS`, `FOLD` 0-4, `ITERS=10000`, `LR=0.002`, `BATCH=32`, `SAVE=1000`; GPU), ten
   jobs: `train_ft.py` fine-tunes and chooses the checkpoint, then `predict_vesiclepy.py --pred-name
   vpyft` predicts the held-out fold.
3. `postproc_ft_array.sbatch` (92 elements): the same post-processing and scorer as zero-shot.
4. `aggregate_ft.sbatch`: `aggregate_ft.py` writes the fine-tuned tables.
5. `kmdinst_controls.sbatch`: the instancing control. `vpy_postproc_controls.py --kmdinst-only` runs KMD's
   instancing on the foreground channel of the zero-shot and fine-tuned networks for every cutout, and
   `aggregate_controls.py` pools and tunes per held-out fold. `postproc_controls_array.sbatch` +
   `aggregate_controls.sbatch` would also run an extended watershed grid; that array was piloted but
   cancelled, so no results from it are reported.

**Trained from scratch.**
1. `train_fold.sbatch` with `INIT=random` (`train_ft.py --init random`): `train_scratch_array.sbatch`
   runs the ten fold models (`ITERS=24000`, `LR=0.02`, `BATCH=96`, `WARMUP=1000`, `TAG=scratch`,
   `PRED=vpyscratch`; fold 0 FAFB first as a single pilot), each followed by held-out inference.
2. `postproc_ft_array.sbatch` with `PRED=vpyscratch ARM=vesiclepy_scratch`: the same post-processing.
3. `scratch_score.sbatch`: the instancing control (`vpy_postproc_controls.py --kmdinst-only`,
   `aggregate_controls.py --preds vpyscratch`) and the watershed tables (`aggregate_ft.py --pred-name
   vpyscratch --prefix scratch`).
4. `check_scratch.sbatch`: `check_scratch.py` (sums, fold provenance, one cutout by hand).
The held-out network outputs stay on O2 at `$CMP/preds/vpyscratch/<dataset>/<cutout>.npy`
((3, 8, Y, X) uint8: foreground, contour, distance over the 8 sections; 1-6 are the painted sections),
where htem/dcv-segmentation `v3/adapters/vesiclepy.py` reads them as detector-upgrade candidates.

**Joint model** (`prepare_joint_preds.py`, `score_ours_joint.py`, `joint_score.sbatch`,
`joint_regression.sbatch`). `prepare_joint_preds.py` collects the held-out probability maps of the
`joint_fafb_banc_v1` CV fold models (`joint_fafb_banc_v1-cvf0` ... `cvf4`) onto the ground-truth grid and
checks fold membership; `score_ours_joint.py` scores them at the production thresholds with the same
scorer, writes `results/joint/` and checks the counts against the joint CV record;
`joint_regression.sbatch` runs `dcvdetect`'s regression test on the same maps.

**Page examples.** `export_examples.sbatch` + `export_example_crops.py` export the two example crops in
panel (d) of the page. The page itself is drawn by `R/figures/panels_vesiclepy_comparison.R` in the
manuscript repository, which is not copied here.

Shared helpers: `vpy_common.py` (CV lists, cutout loading), `kmd_code.py` (loads KMD's instancing and
post-processing from his repository without modifying it).

**Reverse transfer.** The scripts (`score2.py`, `score_vp.py`, `clahe_control.py`, `ctx_fly.py`,
`overlay.py`) used `dcvdetect` 0.1.0 and stayed on O2 under `$CMP/reverse/`; they are not in this
directory. The same test, written on KMD's `evaluate_model.py`, is in htem/dcv-segmentation, branch
`external-eval-vesiclepy` (pull request #4).

**Cross-dataset** (`code/cross_dataset/`). `xeval.sbatch` runs `gt_and_ckpt_check.py` (ground-truth
version and checkpoint hashes), `run_kmd_eval.py` (KMD's `evaluate_model.py` unchanged, with the CV
settings; modules used only by training or mesh code are stubbed and each stub is printed) and
`tensor_hashes.py` (the `dcvdetect` release weights equal the production checkpoints, 118 of 118
tensors). `pool_cross_dataset.py` pools the per-cutout outputs and asserts that the CV rows equal KMD's
pooled table.

## Citations and licences

- **VesiclePy.** Adhinarta JK, Fan Y, Gohain A, Lin M, Nurkin P, Ren R, Roth M, Zhang S, Yakobe A,
  Yuste R, Wei D. VesiclePy: a machine learning vesicle analysis toolbox for volume electron
  microscopy. *PLoS Comput Biol*, doi:[10.1371/journal.pcbi.1013499](https://doi.org/10.1371/journal.pcbi.1013499).
  Preprint: bioRxiv, doi:[10.1101/2025.09.08.674799](https://doi.org/10.1101/2025.09.08.674799).
  Code: <https://github.com/PytorchConnectomics/VesiclePy> (MIT licence), commit d5d65fa; legacy
  PyTorch Connectomics (<https://github.com/PytorchConnectomics/pytorch_connectomics>) pinned at
  8f242a5a. No VesiclePy files are copied here: the scripts import it, and `vpy_classify.py` re-implements its
  classifier's patch extraction to apply the released checkpoint.
- **DCV data.** Harvard Dataverse, doi:10.7910/DVN/AJTJKJ (draft deposit, not yet public).
- **Our packaged detector.** `dcvdetect`, <https://github.com/htem/dcvdetect> (private until
  publication).
