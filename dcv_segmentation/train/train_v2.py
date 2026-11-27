"""
train_v2.py

2D UNet DCV detection. Same experiment as train.py; the dataset and loss come
from utils_v2.py, which fixes three things that were wrong or inert in v1.
Every fix has a flag so a v1 run can be reproduced exactly:

    POSITIVE_CROP_DATASETS   v1 behaviour: set()      (the call was commented out)
    MASK_DICE_AFTER_SIGMOID  v1 behaviour: False      (v1 masked the logits)
    POS_WEIGHT               v1 behaviour: 1.0        (v1 never passed it)

See the header of utils_v2.py for the measurements behind each.

Run:  CUDA_VISIBLE_DEVICES=3 python -u train_v2.py
"""

import math
import os
import re
import random
import numpy as np
import torch
import torch.nn.functional as F
import torch.cuda.amp as amp
from torch.utils.data import DataLoader, WeightedRandomSampler
import albumentations as A
from albumentations.pytorch import ToTensorV2
from torch.utils.tensorboard import SummaryWriter
from datetime import datetime
from tqdm import tqdm

from utils_v2 import (UNet, Zarr2DDatasetV2, collate_fn, masked_focal_dice_loss,
                      centre_crop, ap_from_histograms, N_BINS)

# --------------------------------------------------------------------------- #
# DATA
# --------------------------------------------------------------------------- #
#   banc     : BANC soma cutouts        (cell_seg ROI, loss masked to the soma)
#   fafb     : FAFB soma cutouts        (cell_seg ROI, loss masked to the soma)
#   fafb_syn : FAFB whole-cell/neuropil, dense re-annotation (no cell_seg -> full FOV)
#   banc_syn : BANC whole-cell/neuropil (no cell_seg -> full FOV). 600x600x30 at 8/8/45.
#              Only 2 cutouts exist: syn000 trains, syn001 validates.
#   fafb_sg  : FAFB whole-cell/neuropil, ORIGINAL sparse annotation.
# Overridable from the environment so one file serves both datasets without edits:
#   DCV_DATASETS="fafb,fafb_syn" python train_v2.py
SELECTED_DATASETS = os.environ.get("DCV_DATASETS", "banc,banc_syn").split(",")
VAL_EXTRA_DATASETS = []          # validated but not trained on

DATASET_LISTS = {
    # v2 = the re-annotated soma GT (44 cutouts, Meet's inclusive convention)
    "fafb_train": "dataset/fafbtrain_v3.lst",
    "fafb_val":   "dataset/fafbval_v3.lst",
    "fafb_test":  "dataset/fafbtest_v3.lst",   # scored once, after training
    # v2 = every-5th-by-voxels split; val has 8 cutouts / 4,846 objects instead of
    # 4 / 2,414, and no single cutout is 87% of it
    "banc_train": "dataset/banctrain_v3.lst",
    "banc_val":   "dataset/bancval_v3.lst",
    "banc_test":  "dataset/banctest_v3.lst",   # scored once, after training
    # v3 = 001-004 + 008 train, 005 + 006/007[z0:12] val. 006/007 are family-B
    #      (64-70 nm convention) so val now covers both conventions; only their
    #      first 12 sections are cleaned, hence the range.
    "fafb_syn_train": "dataset/fafbsyntrain_v3.lst",
    "fafb_syn_val":   "dataset/fafbsynval_v3.lst",
    "fafb_sg_train":  "dataset/fafbsgtrain.lst",
    "fafb_sg_val":    "dataset/fafbsgval.lst",
    # v2 = syn000 + the two new dense outer-neuropil cutouts; val stays syn001
    "banc_syn_train": "dataset/bancsyntrain_v2.lst",
    "banc_syn_val":   "dataset/bancsynval_v2.lst",
}

# Any entry above can be replaced from the environment as DCV_LST_<KEY UPPERCASED>, e.g.
#   DCV_LST_FAFB_TRAIN=dataset/cv/fafb_f0_train.lst
# This exists so CROSS-VALIDATION can reuse this file unchanged across folds. Editing the
# dict per fold, or copying the script five times, would mean five training runs whose
# provenance is five slightly different files -- the thing a cross-validation is supposed
# to rule out. Unset variables leave the defaults alone, so every existing invocation
# behaves exactly as before.
for _k in list(DATASET_LISTS):
    _v = os.environ.get(f"DCV_LST_{_k.upper()}")
    if _v:
        DATASET_LISTS[_k] = _v
        print(f"list override: {_k} -> {_v}")

# --------------------------------------------------------------------------- #
# FINE-TUNING
# --------------------------------------------------------------------------- #
INIT_CHECKPOINT = None            # train from scratch
LOAD_OPTIMIZER = False           # stale Adam moments fight a fresh LR

# --------------------------------------------------------------------------- #
# GROUND-TRUTH FILTERS
# --------------------------------------------------------------------------- #
MIN_GT_VOXELS = {}

# Drop GT objects whose largest per-section apparent diameter is below this many
# pixels, stated the way annotators state an inclusion rule. Objects are split
# with the DEPLOYED watershed, so a clump of touching vesicles is measured per
# vesicle. 6.3125 px = 50.5 nm at 8 nm/px.
#
# banc_syn has NO entry, so BANC whole-cell GT is currently unfiltered and
# sub-DCV objects are in the training target. That is still an open decision --
# it defines what BANC-CELL-DCV counts -- so it is left explicit rather than
# silently inheriting fafb_syn's floor.
MIN_GT_DIAMETER_PX = {}   # the 6.25 px / 50 nm floor is now BAKED INTO the zarrs
                          # by groundtruth/filter_gt_by_diameter.py (original kept
                          # as volumes/dcv_annot_original). Setting it here too
                          # would filter twice. Leave {} unless reading a zarr that
                          # predates the bake -- check root.attrs["gt_min_diameter_px"].

# --------------------------------------------------------------------------- #
# SAMPLING
# --------------------------------------------------------------------------- #
# Draw each domain equally often per epoch regardless of slice count. With the
# BANC mix (228 soma + 30 syn slices) this means each syn slice is seen ~4.3x
# per epoch and each soma slice ~0.57x.
BALANCE_DATASETS = True

# Domains whose TRAINING crops are rejection-sampled until the crop contains at
# least one annotated voxel. Measured fraction of crops with no DCV at all:
#     banc_syn  12% without, 0% with
#     banc      64% without   <-- the soma domain benefits MORE, because a 256
#                                 crop often misses cell_seg entirely and the
#                                 loss is masked to zero there
# None => every domain; set() => none (v1 behaviour, where the call was dead).
# Measured: poscrop ON gave AP 0.751 vs 0.744 OFF (noise), but it shifted the
# operating point to thr 0.71 and was WORSE at the deployed 0.425/0.5
# (inst F1 0.655 vs 0.713 at 0.5). Biasing crops toward positives inflates the
# class prior and miscalibrates the probabilities you then threshold. Off.
POSITIVE_CROP_DATASETS = set()

# --------------------------------------------------------------------------- #
# HYPERPARAMETERS
# --------------------------------------------------------------------------- #
# 2.5D: k adjacent sections in as channels, centre section out. See utils_v2.
Z_CONTEXT = 3                    # 2.5D: k adjacent sections as channels, predict the
                                 # centre. All 44 FAFB soma zarrs carry em_zctx, so the
                                 # edge slices see REAL neighbouring tissue rather than
                                 # replicate padding. syn zarrs are 100 deep (2% edge).

# Feed CROP_SIZE, supervise the centre LOSS_SIZE. 95% of the trained model's
# gradient mass sits within +-48 px and 99% within +-64 px, so a 320 crop
# supervised on its centre 256 gives every supervised pixel real context
# instead of reflect-padding, matching the deployed --margin 64.
CROP_SIZE = 320
LOSS_SIZE = 256
VAL_MARGIN = 64                  # border excluded from the val metrics

BATCH_SIZE = 16
VAL_BATCH_SIZE = 1
NUM_WORKERS = 12
LR = 1e-3                        # 1e-4 pins whole-cell runs at an optimisation ceiling
WEIGHT_DECAY = 1e-4              # AdamW; the v1/v2 runs had no regularisation at all
# TRAIN LENGTH IS COUNTED IN GRADIENT STEPS, NOT EPOCHS.
# An "epoch" here is len(train_loader), which is training-slice count / BATCH_SIZE --
# an artefact of how many sections each dataset's cutouts happen to have, not a pass
# over comparable amounts of data. Measured: at EPOCHS=800 the FAFB run took 31,200
# steps (39 batches/epoch, its syn cutouts are 100 sections) while BANC took only
# 14,400 (18 batches/epoch). The same nominal setting gave BANC less than half the
# training, which silently confounded every BANC-vs-FAFB comparison. Fixing the step
# count makes runs comparable across datasets and splits.
MAX_STEPS = 24000                # gradient steps; None falls back to EPOCHS
EPOCHS = 800                     # only used when MAX_STEPS is None
LR_SCHEDULE = "cosine"           # None | "cosine" | "plateau"
LR_MIN = 1e-5
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
# For a SINGLE model serving both soma and whole-cell, selection must cover
# both domains: picking on banc_syn alone can take an epoch that is strong on
# cell-wide and has quietly lost soma (the syn-only run scored syn Dice 0.634
# with soma Dice 0.143). "mean" averages the per-domain scores.
BEST_METRIC_DOMAIN = "mean"      # a dataset name, or "mean"
# Select on voxel AP, not Dice@0.5. Dice picked the wrong epoch in 3 of 3 runs:
# syn-only scored the best Dice (0.634) and the worst AP (0.659).
SELECT_ON = "ap"                 # "ap" | "dice"
# A BANC validation pass costs ~32 s (36 soma slices at 1500^2) against FAFB's 1-4 s.
# At 400 it was ~160 validations = ~101 min, about half of BANC's wall clock, to pick a
# checkpoint that 50-odd samples would locate just as well. VAL_BBOX_MARGIN crops each
# val slice to the cell bbox, which leaves the metrics unchanged (they are masked by
# cell_seg anyway) and cuts the pass several-fold.
VAL_EVERY_STEPS = 1200           # validation / checkpoint cadence, in steps
VAL_BBOX_MARGIN = 192            # >= VAL_MARGIN and >= the receptive field; 0 disables
VAL_EVERY = 10                   # only used when MAX_STEPS is None

# Loss. POS_WEIGHT is now actually applied (v1 defined it and never passed it);
# 1.0 reproduces v1. MASK_DICE_AFTER_SIGMOID=True fixes the logit-masking bug
# that made outside-ROI pixels predict 0.5; False reproduces v1.
POS_WEIGHT = 1.0
GRAD_CLIP = 1.0                  # max grad-norm; 0 disables. See train_one_epoch.
DICE_WEIGHT = 0.5                # the dice fix alone cost 0.044 AP at weight 1.0
FOCAL_WEIGHT = 1.0
FOCAL_ALPHA = 1.0
FOCAL_GAMMA = 2.0
MASK_DICE_AFTER_SIGMOID = True

# Multi-task head, after VesiclePy (Adhinarta et al. 2026): predict a per-object
# normalised distance map alongside the binary mask, so watershed seeds come
# from evidence INDEPENDENT of the binary threshold. The current pipeline seeds
# from the distance transform OF the thresholded binary, so one threshold
# controls seeds and extent together -- which is why soma wants 0.50 and
# whole-cell wants 0.80. Contour (their third channel) is not predicted yet.
PREDICT_DIST = False
DIST_WEIGHT = 1.0                # weight of the distance regression term
DIST_FG_WEIGHT = 10.0            # foreground is ~0.3% of voxels; weight it up

SEED = 42

# --------------------------------------------------------------------------- #
# NAMING
# --------------------------------------------------------------------------- #
TIMESTAMP = datetime.now().strftime("%Y%m%d_%H%M")
_DS_TAG = "_".join({"fafb": "fafbsoma", "banc": "banc", "fafb_syn": "fafbsyn8nm",
                    "fafb_sg": "fafbsg8nm", "banc_syn": "bancsyn8nmraw"}[d]
                   for d in SELECTED_DATASETS)
EXTENSION = (f"_v2_{_DS_TAG}_4depth"
             + (f"_z{Z_CONTEXT}" if Z_CONTEXT > 1 else "")
             + (f"_crop{CROP_SIZE}loss{LOSS_SIZE}" if CROP_SIZE != LOSS_SIZE else "")
             + ("_dist" if PREDICT_DIST else "")
             + ("_finetune" if INIT_CHECKPOINT else "_scratch")
             + (f"_poscrop" if POSITIVE_CROP_DATASETS else "")
             + ("_dicefix" if MASK_DICE_AFTER_SIGMOID else "")
             + (f"_pw{POS_WEIGHT:g}" if POS_WEIGHT != 1.0 else "")
             + f"_lr{LR:g}"
             + (f"_{LR_SCHEDULE}" if LR_SCHEDULE else ""))
# DCV_RUN_SUFFIX keeps concurrent folds from colliding: TIMESTAMP has minute resolution
# and an array of folds starts within the same minute, so without it they would share one
# OUT_DIR and overwrite each other's best_model.pt.
RUN_NAME = f"bancsyn/unet_{TIMESTAMP}{EXTENSION}" + os.environ.get("DCV_RUN_SUFFIX", "")
OUT_DIR = f"./checkpoints/{RUN_NAME}"


# --------------------------------------------------------------------------- #
def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.benchmark = True


# A list line is a quoted zarr path, with an optional [z0:z1] section range:
#     '/path/to/x.zarr'
#     '/path/to/x.zarr'[0:12]
# The range restricts which sections are USED as items. It does not restrict what
# is read: the 2.5D z-context window still pulls real neighbouring EM from outside
# the range, so only z0 itself sits against a clamped edge. Use it when only part
# of a cutout's annotation is trustworthy -- fafbdcvsyn006/007 are cleaned for
# z0-11 and still need work from z12 on.
_LST_LINE = re.compile(r"^'(?P<path>[^']+)'\s*(?:\[(?P<z0>\d+):(?P<z1>\d+)\])?\s*$")


def read_dataset_list(list_path, label):
    """-> ([(path, label), ...], {path: (z0, z1)})"""
    if not os.path.exists(list_path):
        print(f"Warning: list file {list_path} not found. Skipping {label}.")
        return [], {}
    paths, z_ranges = [], {}
    with open(list_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            m = _LST_LINE.match(line)
            if not m:
                raise ValueError(f"{list_path}: cannot parse line {line!r}")
            paths.append(m.group("path"))
            if m.group("z0") is not None:
                z_ranges[m.group("path")] = (int(m.group("z0")), int(m.group("z1")))
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(
            f"{len(missing)}/{len(paths)} paths in {list_path} do not exist, "
            f"e.g. {missing[0]}")
    return [(p, label) for p in paths], z_ranges


def get_transforms(train=True):
    targets = {"mask": "mask", "cell": "mask", "dist": "mask",
               "boundary_weight": "mask"}
    if not train:
        return A.Compose([ToTensorV2()], additional_targets=targets)
    return A.Compose([
        A.RandomCrop(CROP_SIZE, CROP_SIZE),
        A.HorizontalFlip(p=0.5),
        A.VerticalFlip(p=0.5),
        A.RandomGamma(p=0.5),
        A.Rotate(limit=180, p=0.5),
        A.RandomBrightnessContrast(brightness_limit=0.2, contrast_limit=0.2, p=0.5),
        ToTensorV2(),
    ], additional_targets=targets)


def dist_loss_fn(pred, target, cells):
    """Weighted L1 on the distance channel, restricted to cells.

    Foreground is ~0.3% of voxels, so an unweighted regression collapses to
    predicting 0 everywhere. DIST_FG_WEIGHT upweights voxels inside objects.
    """
    w = cells * (1.0 + (DIST_FG_WEIGHT - 1.0) * (target > 0).float())
    return ((pred - target).abs() * w).sum() / (w.sum() + 1e-8)


def loss_fn(logits, masks, cells):
    return masked_focal_dice_loss(
        logits, masks, cells,
        focal_alpha=FOCAL_ALPHA, focal_gamma=FOCAL_GAMMA, focal_weight=FOCAL_WEIGHT,
        dice_weight=DICE_WEIGHT, pos_weight=POS_WEIGHT,
        mask_dice_after_sigmoid=MASK_DICE_AFTER_SIGMOID)


def train_one_epoch(model, loader, optimizer, scaler, writer, epoch):
    model.train()
    tot = tot_f = tot_d = 0.0
    pbar = tqdm(enumerate(loader), total=len(loader), desc=f"Epoch {epoch} [Train]")
    for i, (images, masks, cells, dists, _, _) in pbar:
        images = images.to(DEVICE, non_blocking=True).float()
        masks = masks.to(DEVICE, non_blocking=True)
        cells = cells.to(DEVICE, non_blocking=True)
        dists = dists.to(DEVICE, non_blocking=True).float()

        optimizer.zero_grad(set_to_none=True)
        with amp.autocast():
            out = model(images)
            out = centre_crop(out, LOSS_SIZE)
            m_, c_ = centre_crop(masks, LOSS_SIZE), centre_crop(cells, LOSS_SIZE)
            logits = out[:, :1]
            loss, focal, dice_loss = loss_fn(logits, m_, c_)
            if PREDICT_DIST:
                d_ = centre_crop(dists, LOSS_SIZE).unsqueeze(1)
                loss = loss + DIST_WEIGHT * dist_loss_fn(
                    torch.sigmoid(out[:, 1:2]), d_, c_)

        scaler.scale(loss).backward()
        # GRADIENT CLIPPING. There was none, and the 2026-10-18 22:04 BANC run diverged at
        # epoch ~2145 because of it: dice_loss jumped 0.49 -> 0.92 in six epochs and never
        # recovered, taking soma val AP from 0.807 to 0.407 with the best-F1 threshold
        # going degenerate (0.002, then 0.994). No NaN -- a single bad update, amplified.
        # It matters more since the focal normalisation was fixed: focal is now ~6x
        # smaller, so the Dice term dominates the gradient, and soft Dice on 0.3%
        # foreground is prone to exactly this. unscale_ first, because the AMP scaler
        # multiplies the gradients and clipping an unscaled norm would be meaningless.
        if GRAD_CLIP:
            scaler.unscale_(optimizer)
            torch.nn.utils.clip_grad_norm_(model.parameters(), GRAD_CLIP)
        scaler.step(optimizer)
        scaler.update()

        tot += loss.item(); tot_f += focal.item(); tot_d += dice_loss.item()
        pbar.set_postfix(loss=tot / (i + 1), focal_loss=tot_f / (i + 1),
                         dice_loss=tot_d / (i + 1))

    n = max(len(loader), 1)
    # All three are LOSSES: lower is better. dice_coef = 1 - dice_loss is logged
    # too, because the loss form saturates near 1.0 and is hard to read.
    writer.add_scalar("train/loss", tot / n, epoch)
    writer.add_scalar("train/focal_loss", tot_f / n, epoch)
    writer.add_scalar("train/dice_loss", tot_d / n, epoch)
    writer.add_scalar("train/dice_coef", 1.0 - tot_d / n, epoch)
    return tot / n


@torch.no_grad()
def validate(model, loader, writer, epoch, domain="all"):
    """Returns (loss, voxel F1 @0.5, voxel AP).

    AP is accumulated from probability histograms over the supervised region,
    excluding a VAL_MARGIN border, and mirrors
    eval/evaluate_model.py:sweep_from_histograms -- so the quantity selected on
    here is the quantity reported afterwards.
    """
    model.eval()
    avg_loss = 0.0
    tp_total = fp_total = fn_total = 0.0
    pos_hist = np.zeros(N_BINS, dtype=np.int64)
    neg_hist = np.zeros(N_BINS, dtype=np.int64)

    for i, (images, masks, cells, _, _, _) in tqdm(
            enumerate(loader), total=len(loader), desc=f"Epoch {epoch} [Val]"):
        images = images.to(DEVICE).float()
        masks = masks.to(DEVICE)
        cells = cells.to(DEVICE)

        h, w = images.shape[-2:]
        pad_h, pad_w = (16 - h % 16) % 16, (16 - w % 16) % 16
        if pad_h or pad_w:
            images = F.pad(images, (0, pad_w, 0, pad_h), mode="reflect")

        with amp.autocast():
            logits = model(images)[:, :1]
            if pad_h or pad_w:
                logits = logits[:, :, :h, :w]
            probs = torch.sigmoid(logits)
            loss, _, _ = loss_fn(logits, masks, cells)

        m = VAL_MARGIN if min(h, w) > 4 * VAL_MARGIN else 0
        sl = (slice(None), slice(None), slice(m, h - m), slice(m, w - m))
        p_, g_, c_ = probs[sl].float(), masks[sl], cells[sl]

        pred = (p_ > 0.5).float()
        tp_total += (pred * g_ * c_).sum().item()
        fp_total += (pred * (1 - g_) * c_).sum().item()
        fn_total += ((1 - pred) * g_ * c_).sum().item()

        valid = c_ > 0
        pv = p_[valid]; gv = g_[valid] > 0.5
        b = torch.clamp((pv * N_BINS).long(), 0, N_BINS - 1)
        pos_hist += torch.bincount(b[gv], minlength=N_BINS).cpu().numpy()
        neg_hist += torch.bincount(b[~gv], minlength=N_BINS).cpu().numpy()

        avg_loss += loss.item()

        if i == 0:
            em = images[0, Z_CONTEXT // 2, :h, :w].cpu()
            pm = probs[0, 0].cpu()
            overlay = torch.zeros((3, h, w))
            overlay[0], overlay[1], overlay[2] = pm, em, em
            writer.add_image(f"val_overlay/{domain}", overlay, epoch)

    val_loss = avg_loss / max(len(loader), 1)
    precision = tp_total / (tp_total + fp_total + 1e-8)
    recall = tp_total / (tp_total + fn_total + 1e-8)
    f1 = 2 * tp_total / (2 * tp_total + fp_total + fn_total + 1e-8)
    ap, best_f1, best_thr = ap_from_histograms(pos_hist, neg_hist)

    for k, v in [("loss", val_loss), ("dice", f1), ("precision", precision),
                 ("recall", recall), ("f1", f1), ("ap", ap),
                 ("best_f1", best_f1), ("best_f1_thr", best_thr)]:
        writer.add_scalar(f"val/{domain}/{k}", v, epoch)
    print(f"Val Epoch {epoch} [{domain}] | Loss: {val_loss:.4f} | AP: {ap:.4f} | "
          f"Dice@0.5: {f1:.4f} | P: {precision:.4f} | R: {recall:.4f} | "
          f"bestF1 {best_f1:.4f}@{best_thr:.3f}")
    return val_loss, f1, ap


def main():
    set_seed(SEED)
    os.makedirs(OUT_DIR, exist_ok=True)
    writer = SummaryWriter(f"runs/{RUN_NAME}")

    train_paths, val_paths_by_domain = [], {}
    z_ranges = {}
    for ds in SELECTED_DATASETS:
        pp, zz = read_dataset_list(DATASET_LISTS[f"{ds}_train"], ds)
        train_paths += pp
        z_ranges.update(zz)
        pp, zz = read_dataset_list(DATASET_LISTS[f"{ds}_val"], ds)
        val_paths_by_domain[ds] = pp
        z_ranges.update(zz)
    for ds in VAL_EXTRA_DATASETS:
        pp, zz = read_dataset_list(DATASET_LISTS[f"{ds}_val"], ds)
        val_paths_by_domain[ds] = pp
        z_ranges.update(zz)
        print(f"  validate-only domain: {ds} (not trained on)")
    for p, (z0, z1) in sorted(z_ranges.items()):
        print(f"  z-range {os.path.basename(p)}: sections {z0}-{z1 - 1} only")

    print(f"Initialized training with {len(train_paths)} zarrs from: {SELECTED_DATASETS}")

    train_ds = Zarr2DDatasetV2(train_paths, transforms=get_transforms(True),
                               img_size=CROP_SIZE, z_context=Z_CONTEXT,
                               z_ranges=z_ranges,
                               positive_crop=True, pre_crop=True, train_mode=True,
                               dist_target=PREDICT_DIST,
                               positive_crop_tags=POSITIVE_CROP_DATASETS,
                               min_gt_voxels=MIN_GT_VOXELS,
                               min_gt_diameter_px=MIN_GT_DIAMETER_PX)

    pc = (sorted(set(POSITIVE_CROP_DATASETS) & set(SELECTED_DATASETS))
          if POSITIVE_CROP_DATASETS is not None else sorted(SELECTED_DATASETS))
    print(f"Positive (foreground-biased) cropping for: {pc or 'none'}")
    print(f"Dice masked after sigmoid: {MASK_DICE_AFTER_SIGMOID}   "
          f"pos_weight: {POS_WEIGHT}   dice_weight: {DICE_WEIGHT}")
    print(f"2.5D z_context: {Z_CONTEXT}   crop {CROP_SIZE} -> supervise centre "
          f"{LOSS_SIZE}   val margin {VAL_MARGIN}")
    print(f"optimiser: AdamW lr={LR:g} wd={WEIGHT_DECAY:g}   "
          f"select on: {SELECT_ON.upper()}")
    print(f"heads: binary" + (f" + distance (w={DIST_WEIGHT:g}, "
          f"fg_w={DIST_FG_WEIGHT:g})" if PREDICT_DIST else ""))

    domain_counts = {}
    for _, tag, _ in train_ds.items:
        domain_counts[tag] = domain_counts.get(tag, 0) + 1
    print(f"Train slices per domain: {domain_counts} (total {len(train_ds)})")

    val_loaders = {}
    for ds, paths in val_paths_by_domain.items():
        if not paths:
            continue
        vds = Zarr2DDatasetV2(paths, transforms=get_transforms(False),
                              img_size=CROP_SIZE, z_context=Z_CONTEXT,
                              z_ranges=z_ranges,
                              positive_crop=False, pre_crop=False, train_mode=False,
                              val_bbox_margin=VAL_BBOX_MARGIN,
                              dist_target=PREDICT_DIST,
                              min_gt_voxels=MIN_GT_VOXELS,
                              min_gt_diameter_px=MIN_GT_DIAMETER_PX)
        val_loaders[ds] = DataLoader(vds, batch_size=VAL_BATCH_SIZE, shuffle=False,
                                     num_workers=NUM_WORKERS, collate_fn=collate_fn,
                                     persistent_workers=NUM_WORKERS > 0,
                                     pin_memory=True)
        print(f"  val[{ds}]: {len(vds)} slices from {len(paths)} zarrs")

    if BALANCE_DATASETS and len(domain_counts) > 1:
        weights = [1.0 / domain_counts[tag] for _, tag, _ in train_ds.items]
        sampler = WeightedRandomSampler(weights, num_samples=len(train_ds),
                                        replacement=True)
        # persistent_workers is essential: without it the workers are respawned
        # every epoch and each one re-decodes every zarr it touches (~0.5 GB),
        # which dominated the epoch time.
        train_loader = DataLoader(train_ds, batch_size=BATCH_SIZE, sampler=sampler,
                                  num_workers=NUM_WORKERS, collate_fn=collate_fn,
                                  persistent_workers=NUM_WORKERS > 0,
                                  pin_memory=True, prefetch_factor=4)
        print(f"Balanced sampling across {len(domain_counts)} domains")
    else:
        train_loader = DataLoader(train_ds, batch_size=BATCH_SIZE, shuffle=True,
                                  num_workers=NUM_WORKERS, collate_fn=collate_fn,
                                  persistent_workers=NUM_WORKERS > 0,
                                  pin_memory=True, prefetch_factor=4)

    # ---- train length in STEPS (see MAX_STEPS above) -----------------------
    steps_per_epoch = len(train_loader)
    if MAX_STEPS:
        total_epochs = max(1, math.ceil(MAX_STEPS / steps_per_epoch))
        val_every = max(1, round(VAL_EVERY_STEPS / steps_per_epoch))
    else:
        total_epochs, val_every = EPOCHS, VAL_EVERY
    print(f"train length: {steps_per_epoch} steps/epoch x {total_epochs} epochs "
          f"= {steps_per_epoch * total_epochs:,} steps "
          f"({steps_per_epoch * total_epochs * BATCH_SIZE:,} crops)"
          + (f"   [MAX_STEPS={MAX_STEPS:,}]" if MAX_STEPS else "   [epoch-based]"))
    print(f"validating every {val_every} epochs (~{val_every * steps_per_epoch} steps)")

    model = UNet(in_channels=Z_CONTEXT, out_channels=1 + int(PREDICT_DIST),
                 depth=4, initial_features=16).to(DEVICE)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LR,
                                  weight_decay=WEIGHT_DECAY)
    scaler = amp.GradScaler()

    sched = None
    if LR_SCHEDULE == "cosine":
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=total_epochs,
                                                           eta_min=LR_MIN)
    elif LR_SCHEDULE == "plateau":
        sched = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode="max",
                                                           factor=0.5, patience=10,
                                                           min_lr=LR_MIN)
    if sched is not None:
        print(f"LR schedule: {LR_SCHEDULE} (start {LR:g}, min {LR_MIN:g})")

    if INIT_CHECKPOINT:
        print(f"Fine-tuning from: {INIT_CHECKPOINT} (lr={LR})")
        ck = torch.load(INIT_CHECKPOINT, map_location=DEVICE)
        model.load_state_dict(ck.get("model", ck), strict=True)
        print(f"  loaded weights from epoch {ck.get('epoch', '?')}")
        if LOAD_OPTIMIZER and "opt" in ck:
            optimizer.load_state_dict(ck["opt"])
            for g in optimizer.param_groups:
                g["lr"] = LR
            print("  restored optimizer state")

    best = 0.0
    for epoch in range(1, total_epochs + 1):
        step = epoch * steps_per_epoch
        train_loss = train_one_epoch(model, train_loader, optimizer, scaler, writer, epoch)
        writer.add_scalar("train/lr", optimizer.param_groups[0]["lr"], epoch)
        if LR_SCHEDULE == "cosine":
            sched.step()

        if epoch % val_every and epoch != 1 and epoch != total_epochs:
            continue

        val_losses, val_dices, val_aps = {}, {}, {}
        for ds, loader in val_loaders.items():
            val_losses[ds], val_dices[ds], val_aps[ds] = validate(
                model, loader, writer, epoch, ds)

        mean_dice = sum(val_dices.values()) / len(val_dices)
        mean_loss = sum(val_losses.values()) / len(val_losses)
        mean_ap = sum(val_aps.values()) / len(val_aps)
        writer.add_scalar("val/mean/dice", mean_dice, epoch)
        writer.add_scalar("val/mean/loss", mean_loss, epoch)
        writer.add_scalar("val/mean/ap", mean_ap, epoch)

        pick = val_aps if SELECT_ON == "ap" else val_dices
        mean_pick = mean_ap if SELECT_ON == "ap" else mean_dice
        score = mean_pick if BEST_METRIC_DOMAIN == "mean" else pick[BEST_METRIC_DOMAIN]
        if LR_SCHEDULE == "plateau":
            sched.step(score)

        ckpt = {
            "model": model.state_dict(),
            "opt": optimizer.state_dict(),
            "epoch": epoch,
            "step": step,
            "steps_per_epoch": steps_per_epoch,
            "max_steps": MAX_STEPS,
            "train_loss": train_loss,
            "val_loss": mean_loss,
            "val_loss_per_domain": val_losses,
            "val_dice_per_domain": val_dices,
            "val_ap_per_domain": val_aps,
            "select_on": SELECT_ON,
            "z_context": Z_CONTEXT,
            "crop_size": CROP_SIZE,
            "loss_size": LOSS_SIZE,
            "weight_decay": WEIGHT_DECAY,
            "predict_dist": PREDICT_DIST,
            "out_channels": 1 + int(PREDICT_DIST),
            "init_checkpoint": INIT_CHECKPOINT,
            "datasets": SELECTED_DATASETS,
            "val_extra_datasets": VAL_EXTRA_DATASETS,
            "min_gt_voxels": MIN_GT_VOXELS,
            "min_gt_diameter_px": MIN_GT_DIAMETER_PX,
            "positive_crop_datasets": (sorted(POSITIVE_CROP_DATASETS)
                                       if POSITIVE_CROP_DATASETS is not None else None),
            "mask_dice_after_sigmoid": MASK_DICE_AFTER_SIGMOID,
            "pos_weight": POS_WEIGHT,
            "lr": LR,
            "lr_schedule": LR_SCHEDULE,
            "seed": SEED,
        }
        torch.save(ckpt, os.path.join(OUT_DIR, f"ckpt_epoch_{epoch:03d}.pt"))
        if score > best:
            best = score
            torch.save(ckpt, os.path.join(OUT_DIR, "best_model.pt"))
            print(f"New Best Model Saved! ({BEST_METRIC_DOMAIN} {SELECT_ON.upper()}: {best:.4f})")

    writer.close()
    print(f"\nDone. Best {BEST_METRIC_DOMAIN} {SELECT_ON.upper()}: {best:.4f}")
    print(f"Checkpoints: {OUT_DIR}")


if __name__ == "__main__":
    main()
