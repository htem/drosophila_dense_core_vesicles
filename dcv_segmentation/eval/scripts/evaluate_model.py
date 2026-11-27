"""
evaluate_model.py

Evaluate a 2D UNet DCV checkpoint against ground-truth Zarrs, one domain at a time.

Two GT domains exist and they are scored differently:

  soma  (fafbsoma / bancsoma) : has volumes/cell_seg. Only voxels inside the labeled
                                soma are scored -- everything outside is unlabeled, so
                                scoring it would invent false positives.
  syn   (fafbdcvsyn)          : no volumes/cell_seg. The full field of view is labeled
                                exhaustively, so every voxel is scored.

The ROI is chosen automatically from the presence of cell_seg, so the same command works
for both.

Inference modes (default `margin` mirrors the deployed pipeline):

  margin : reflect-pad the slice by MARGIN, run it in one pass, discard the margin. Every
           scored pixel therefore has >= MARGIN px of real context, as in inference.py.
  tiled  : explicit INNER+2*MARGIN tiling, keeping tile centers. Use to check for
           tiling seams.
  full   : whole slice padded only up to a multiple of 16. Matches train.py's validate(),
           so numbers are comparable to the TensorBoard curves.

Reported metrics:
  voxel-level     P / R / F1(=Dice) at each --thresholds value, plus a threshold sweep
                  (best F1 and its threshold) and average precision, computed from
                  probability histograms so nothing large is held in memory. Unaffected
                  by any of the instance flags below.
  instance-level  A GT vesicle counts as detected when >= --inst-overlap of its voxels are
                  predicted foreground; a predicted object touching no GT vesicle is a
                  false positive. This answers "what fraction of vesicles do we find".

How instance objects are formed matters, and the two sides should match:
  --postproc        cc (3D connected components) | pipeline (the deployed watershed,
                    imported from inference/pipeline/utils.py)
  --gt-instances    cc | cc26 | pipeline. GT arrays are binary -- per-vesicle ids were not
                    preserved at ingest -- so GT objects are always derived, never read.
  --instance-xy-stride 2   run instancing at 16 nm as the deployed pipeline does
  --min-inst-voxels N      drop predicted objects below N voxels before matching

The reported (paper) configuration is `--postproc pipeline --gt-instances pipeline
--instance-xy-stride 1`, as run_final_eval.sh passes. Defaults are cc/8 nm, which
are fine for quick model-to-model comparisons but are NOT what the pipeline deploys.

Outputs (under --out-dir):
  <tag>_per_zarr.csv     one row per GT zarr
  <tag>_summary.json     aggregate metrics + full config used
  <tag>_metrics.csv      the same metrics, flat (one row per threshold x level)
  <tag>_pr_curve.csv     the full voxel threshold sweep, one row per point
  <tag>_pr_curve.png     voxel PR curve

Example
-------
python evaluate_model.py \
    --checkpoint ../train/checkpoints/bancsyn/unet_20261019_0801_v2_fafbsoma_fafbsyn8nm_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine/best_model.pt \
    --lst ../train/dataset/fafbtest_v3.lst \
    --tag fafbsoma_test

run_final_eval.sh is what produced the reported numbers; it passes the full settings
block this example leaves at its defaults.
"""

import argparse
import re
import csv
import json
import os
import sys
from datetime import datetime

import numpy as np
import torch
import torch.nn.functional as F
import zarr
from scipy import ndimage as ndi
from tqdm import tqdm

# UNet lives with the training code
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "train"))
from models import UNet  # noqa: E402

N_BINS = 1000  # probability histogram resolution for the threshold sweep

# Deployed instance segmentation, imported (not reimplemented) from the pipeline so eval
# cannot drift from production: per-slice binary_opening(disk(1)) -> distance transform ->
# peak_local_max(min_distance=2) -> watershed, then 3D stitching by per-slice IoU.
_PIPELINE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "..", "..", "inference", "pipeline")
try:
    # Load by explicit path: `utils` is ambiguous (train/utils.py is also on sys.path)
    import importlib.util as _ilu
    _spec = _ilu.spec_from_file_location("dcv_pipeline_utils",
                                         os.path.join(_PIPELINE, "utils.py"))
    _pu = _ilu.module_from_spec(_spec)
    sys.modules["dcv_pipeline_utils"] = _pu
    _spec.loader.exec_module(_pu)
    _process_single_slice = _pu._process_single_slice
    stitch_2d_labels_to_3d = _pu.stitch_2d_labels_to_3d
    from skimage.morphology import disk  # noqa: E402
    HAVE_PIPELINE_POSTPROC = True
except Exception as _e:  # pragma: no cover
    HAVE_PIPELINE_POSTPROC = False
    _PIPELINE_IMPORT_ERROR = _e

PIPELINE_IOU_THRESH = 0.15   # stitch_2d_labels_to_3d defaults used by the pipeline
PIPELINE_MIN_OVERLAP_PX = 3


def pipeline_instance_labels(prob, threshold, grid_nm=None):
    """Replicate the deployed 2D-watershed + 3D-stitch instance segmentation.

    prob: (Z, Y, X) float32 probabilities. Returns (Z, Y, X) int32 3D instance labels.
    """
    if not HAVE_PIPELINE_POSTPROC:
        raise RuntimeError(f"could not import pipeline postprocessing: "
                           f"{_PIPELINE_IMPORT_ERROR}")
    selem = disk(1)
    Z = prob.shape[0]
    labels = np.zeros(prob.shape, dtype=np.uint32)
    counter = 0
    for z in range(Z):
        zi, roi, n = _process_single_slice(z, prob[z], threshold, selem, grid_nm)
        if roi is None:
            continue
        y0, y1, x0, x1, lab = roi          # slice-local ROI, label ids start at 1
        lab = lab.copy()
        lab[lab > 0] += counter            # keep ids unique across slices
        labels[zi, y0:y1, x0:x1] = lab
        counter += n
    if counter == 0:
        return np.zeros(prob.shape, dtype=np.int32)
    # stitch_2d_labels_to_3d expects (X, Y, Z); ours is (Z, Y, X)
    group_of_label, _ = stitch_2d_labels_to_3d(
        np.ascontiguousarray(labels.transpose(1, 2, 0)),
        iou_thresh=PIPELINE_IOU_THRESH, min_overlap_px=PIPELINE_MIN_OVERLAP_PX)
    return group_of_label[labels].astype(np.int32)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--checkpoint", required=True, help="Path to a .pt checkpoint")
    p.add_argument("--lst", required=True,
                   help="Dataset list file of quoted zarr paths (train/dataset/*.lst)")
    p.add_argument("--tag", required=True, help="Prefix for output files")
    p.add_argument("--out-dir", default="results")

    p.add_argument("--mode", choices=["margin", "tiled", "full"], default="margin")
    p.add_argument("--margin", type=int, default=64,
                   help="Context discarded from each tile edge (inference.py uses 64)")
    p.add_argument("--inner", type=int, default=1024,
                   help="Tile interior size for --mode tiled (inference.py uses 1024)")

    p.add_argument("--thresholds", type=float, nargs="+", default=[0.3, 0.5, 0.7],
                   help="Probability thresholds to report instance metrics at")
    p.add_argument("--max-z", type=int, default=0,
                   help="Score only the first N z sections of each volume (0 = all). The "
                        "deployed watershed is single-threaded and runs per threshold, so "
                        "a 100x500x500 syn cutout costs ~25M voxel-watersheds per "
                        "threshold -- restricting z is what makes a sweep over a large "
                        "stack finish in minutes rather than hours. Note the last scored "
                        "section loses its +1 z-context and replicate-pads instead.")
    p.add_argument("--roi-mode", choices=["clip", "whole"], default="clip",
                   help="How cell_seg restricts instances. 'clip' (default, the historical "
                        "behaviour) masks voxels, so objects straddling the mask boundary "
                        "are cut. 'whole' instead keeps an object intact when at least "
                        "--roi-min-frac of its voxels are inside, which stops a ragged "
                        "cell_seg from penalising detection.")
    p.add_argument("--roi-min-frac", type=float, default=0.5,
                   help="With --roi-mode whole: fraction of an object's voxels that must "
                        "lie inside cell_seg for it to count (default 0.5)")
    p.add_argument("--inst-overlap", type=float, default=0.25,
                   help="Fraction of a GT component that must be predicted for a hit")
    p.add_argument("--postproc", choices=["cc", "pipeline"], default="cc",
                   help="How predicted instances are formed. 'cc' = plain 3D connected "
                        "components. 'pipeline' = the deployed instance segmentation "
                        "imported from inference/pipeline/utils.py (per-slice "
                        "binary_opening(disk(1)) -> distance transform -> "
                        "peak_local_max(min_distance=2) -> watershed, then 3D stitching by "
                        "per-slice IoU >= 0.15). Voxel metrics always use the raw threshold; "
                        "only instance metrics are affected.")
    p.add_argument("--gt-instances", choices=["cc", "cc26", "pipeline"], default="cc",
                   help="How GT instances are formed. 'cc' = 3D connected components "
                        "(6-conn). 'cc26' = 26-connectivity. 'pipeline' = the same "
                        "watershed used for predictions, applied to the binary GT -- the "
                        "SYMMETRIC choice, and the only safe one when annotations touch. "
                        "GT arrays are binary (per-vesicle ids were lost at ingest), so GT "
                        "instances are always derived, never read.")
    p.add_argument("--instance-xy-stride", type=int, default=1,
                   help="Stride prob and GT in xy by this factor before forming instances, "
                        "mirroring production: generate_per_soma_instance_seg_v2.py reads "
                        "the 8nm prediction as [x::2, y::2, z] so the watershed runs at "
                        "16nm. Use 2 to reproduce deployed instance counts from 8nm GT. "
                        "min_distance/disk radii are in pixels, so running at 8nm (stride 1) "
                        "splits more aggressively than production does.")
    p.add_argument("--min-gt-diameter-px", type=float, default=0.0,
                   help="Drop GROUND-TRUTH objects whose largest per-section apparent "
                        "diameter (2*sqrt(area/pi)) is below this, in px of the zarr grid. "
                        "Use to put a mixed val set on one inclusion convention: the dense "
                        "stacks were annotated to a 32 nm floor, the newer ones to DCV "
                        "scale. 6.3125 px = 50.5 nm at 8 nm, matching the training filter. "
                        "Objects are separated with the deployed watershed, as in training.")
    p.add_argument("--min-pred-diameter-px", dest="min_pred_diameter_px", type=float,
                   default=0.0,
                   help="Drop predicted instances whose largest-section apparent diameter "
                        "is below this, using the identical rule the GT was filtered with "
                        "(groundtruth/filter_gt_by_diameter.py). Use 6.25 (= 50 nm at "
                        "8 nm/px) to score both sides against the same object definition. "
                        "This is NOT --min-inst-voxels, which is a 3D voxel count.")
    p.add_argument("--min-inst-voxels", type=int, default=0,
                   help="Drop predicted components smaller than this before matching")

    p.add_argument("--roi-annotated-slices", action="store_true",
                   help="For GT without cell_seg, restrict the ROI to z slices holding at "
                        "least one GT voxel. Use for PARTIALLY annotated GT (e.g. an "
                        "annotator stopped part-way through the stack): scoring the "
                        "unannotated slices would count correct detections as false "
                        "positives. Do not use on exhaustively labeled GT -- it would "
                        "discard genuinely empty slices and inflate precision.")
    p.add_argument("--quantize-uint8", action="store_true", default=True,
                   help="Round probabilities to uint8 as the deployed pipeline does")
    p.add_argument("--no-quantize-uint8", dest="quantize_uint8", action="store_false")
    p.add_argument("--score-margin", type=int, default=0,
                   help="Exclude this many pixels at the XY border of each cutout from "
                        "scoring. The prediction there is partly conditioned on "
                        "reflect-padding rather than real tissue; at deployment every "
                        "voxel has genuine context. 64 covers 99%% of the measured "
                        "effective receptive field. 0 = score everything (default, and "
                        "what every earlier number in this repo used).")
    p.add_argument("--z-context", type=int, default=None,
                   help="2.5D: feed k adjacent sections as channels and predict the "
                        "centre one. Must match training. Default: read from the "
                        "checkpoint's z_context field, else 1.")
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--initial-features", type=int, default=16)
    p.add_argument("--limit", type=int, default=None, help="Only evaluate the first N zarrs")
    p.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    return p.parse_args()


# Mirrors read_dataset_list in train_v2.py: a line is a quoted absolute path with an
# optional [z0:z1] section range. Scoring the same sections training validated on keeps
# eval honest -- fafbdcvsyn006/007 are only cleaned for z0-11.
def _git_head():
    """Short HEAD of the repo this ran from, or None. The seeding constants are code, so
    the commit is the only complete record of what produced a run."""
    import subprocess
    try:
        return subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)),
                               "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, timeout=10).stdout.strip() or None
    except Exception:
        return None


# Read off the ALREADY-LOADED pipeline module (_pu), never `from utils import ...`:
# `utils` is ambiguous here -- train/utils.py is on sys.path too -- so a plain import
# would record the wrong module's constants, or silently none at all, which is the exact
# class of failure this field exists to close.
def _seed_consts():
    if not HAVE_PIPELINE_POSTPROC:
        return (None, None), (None, None)
    g = lambda n: (float(getattr(_pu, n)) if hasattr(_pu, n) else None)
    return ((g("SEED_MIN_DISTANCE_NM"), g("SEED_SMOOTH_SIGMA_NM")),
            (g("SEED_MIN_DISTANCE"), g("SEED_SMOOTH_SIGMA")))


_SEED_NM, _SEED_PX = _seed_consts()
if _SEED_NM[0] is None:
    print("WARNING: could not read the watershed seeding constants from "
          f"{_PIPELINE}/utils.py -- the summary will not record them", file=sys.stderr)


_LST_LINE = re.compile(r"^'(?P<path>[^']+)'\s*(?:\[(?P<z0>\d+):(?P<z1>\d+)\])?\s*$")


def read_lst(path):
    """-> ([path, ...], {path: (z0, z1)})"""
    paths, z_ranges = [], {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            m = _LST_LINE.match(line)
            if not m:
                raise ValueError(f"{path}: cannot parse line {line!r}")
            paths.append(m.group("path"))
            if m.group("z0") is not None:
                z_ranges[m.group("path")] = (int(m.group("z0")), int(m.group("z1")))
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(f"{len(missing)}/{len(paths)} paths missing, e.g. {missing[0]}")
    return paths, z_ranges


def load_model(args):
    ckpt = torch.load(args.checkpoint, map_location=args.device)
    state = ckpt.get("model", ckpt)
    if args.z_context is None:
        # prefer what the run recorded; fall back to the shape of conv1
        args.z_context = int(ckpt.get("z_context", 0)) or None
    if args.z_context is None:
        w = next((v for k, v in state.items() if v.ndim == 4 and v.shape[1] in (1, 3, 5)),
                 None)
        args.z_context = int(w.shape[1]) if w is not None else 1
    model = UNet(in_channels=args.z_context, out_channels=1,
                 depth=args.depth, initial_features=args.initial_features).to(args.device)
    model.load_state_dict(state, strict=True)
    model.eval()
    meta = {k: ckpt[k] for k in ("epoch", "train_loss", "val_loss", "datasets",
                                 "z_context", "crop_size", "loss_size") if k in ckpt}
    return model, meta


@torch.no_grad()
def predict_slice(model, em, args):
    """em: (H, W) or (k, H, W) float32 in [0, 1] -> probability map (H, W).

    (k, H, W) is the 2.5D case: k adjacent sections as channels, centre predicted.
    """
    dev = args.device
    if em.ndim == 2:
        em = em[None]
    C, H, W = em.shape

    if args.mode == "tiled":
        inner, margin = args.inner, args.margin
        acc = np.zeros((H, W), dtype=np.float32)
        padded = np.pad(em, ((0, 0), (margin, margin), (margin, margin)), mode="reflect")
        for y0 in range(0, H, inner):
            for x0 in range(0, W, inner):
                y1, x1 = min(y0 + inner, H), min(x0 + inner, W)
                tile = padded[:, y0:y1 + 2 * margin, x0:x1 + 2 * margin]
                th, tw = tile.shape[-2:]
                ph, pw = (16 - th % 16) % 16, (16 - tw % 16) % 16
                t = torch.from_numpy(tile)[None].to(dev)
                if ph or pw:
                    t = F.pad(t, (0, pw, 0, ph), mode="reflect")
                out = torch.sigmoid(model(t))[0, 0, :th, :tw]
                core = out[margin:margin + (y1 - y0), margin:margin + (x1 - x0)]
                acc[y0:y1, x0:x1] = core.float().cpu().numpy()
        return acc

    if args.mode == "margin":
        margin = args.margin
        arr = np.pad(em, ((0, 0), (margin, margin), (margin, margin)), mode="reflect")
    else:  # full
        margin = 0
        arr = em

    h, w = arr.shape[-2:]
    ph, pw = (16 - h % 16) % 16, (16 - w % 16) % 16
    t = torch.from_numpy(arr)[None].to(dev)
    if ph or pw:
        t = F.pad(t, (0, pw, 0, ph), mode="reflect")
    out = torch.sigmoid(model(t))[0, 0, :h, :w]
    out = out.float().cpu().numpy()
    return out[margin:h - margin, margin:w - margin] if margin else out


def filter_gt_by_size(gt, min_diam):
    """Drop GT objects below min_diam px apparent diameter. Mirrors the training filter in
    train/models.py: objects are separated with the deployed watershed (not connected
    components, which would measure a clump of touching vesicles as one large object), and
    the rims the watershed's opening leaves unlabelled are handed to their nearest instance
    so dropping an object takes its rim with it."""
    lab = pipeline_instance_labels(gt.astype(np.float32), 0.5)
    n = int(lab.max())
    if not n:
        return gt, 0, 0
    area = np.zeros(n + 1)
    for z in range(gt.shape[0]):
        s_ = lab[z][lab[z] > 0]
        if s_.size:
            area = np.maximum(area, np.bincount(s_, minlength=n + 1))
    drop = (2 * np.sqrt(area / np.pi)) < min_diam
    drop[0] = False
    small = np.flatnonzero(drop)

    orphan = gt & (lab == 0)
    for z in np.flatnonzero(orphan.any(axis=(1, 2))):
        if not (lab[z] > 0).any():
            continue
        idx = ndi.distance_transform_edt(lab[z] == 0, return_distances=False,
                                         return_indices=True)
        m = orphan[z]
        lab[z][m] = lab[z][tuple(idx)][m]
    keep = ~np.isin(lab, small) if small.size else np.ones(lab.shape, dtype=bool)
    keep &= ~(gt & (lab == 0))
    return gt & keep, n - len(small), len(small)


def gt_instance_labels(gt, how, grid_nm=None):
    """Form GT instances. gt is a bool volume; returns int32 labels."""
    if how == "cc":
        return ndi.label(gt)[0].astype(np.int32)
    if how == "cc26":
        return ndi.label(gt, structure=np.ones((3, 3, 3)))[0].astype(np.int32)
    return pipeline_instance_labels(gt.astype(np.float32), 0.5, grid_nm)


def _keep_whole_by_roi(lab, roi, min_frac):
    """Zero out objects that fall mostly outside roi, but KEEP THE REST INTACT.

    The alternative -- lab[~roi] = 0 -- clips every object at the mask boundary. A
    vesicle sitting on the membrane then keeps only its inside-the-cell fragment, which
    can drop below min_voxels, lose enough volume to fail the IoU coverage test, or be
    cut into pieces. That penalty has nothing to do with detection quality and it scales
    with how ragged cell_seg is, so it hits exactly the cutouts where the segmentation
    is worst (bancdcvsoma028: cell_seg is thin wandering processes, 60% core fill).

    Here an object is judged by what fraction of its voxels lie inside roi; if it passes
    it is kept whole, mask boundary included.
    """
    ids = np.unique(lab)
    ids = ids[ids > 0]
    if not len(ids):
        return lab
    inside = ndi.sum(roi.astype(np.float32), lab, index=ids)
    total = ndi.sum(np.ones_like(lab, dtype=np.float32), lab, index=ids)
    drop = ids[(inside / np.maximum(total, 1)) < min_frac]
    return np.where(np.isin(lab, drop), 0, lab) if len(drop) else lab


def apparent_diameters(lab, ids):
    """Max-over-sections apparent diameter 2*sqrt(area/pi) per instance, in px.

    This is the SAME quantity the GT size filter thresholds on, so pred-vs-GT is a
    like-for-like comparison. It is NOT a sphere-equivalent diameter from the 3D voxel
    count -- that runs ~25% smaller and silently fails any comparison against the 6.25px
    (50 nm at 8 nm) floor.
    """
    if not len(ids):
        return np.array([])
    n = int(lab.max()) + 1
    area = np.zeros(n, dtype=np.int64)
    for z in range(lab.shape[0]):
        sl = lab[z][lab[z] > 0]
        if sl.size:
            area = np.maximum(area, np.bincount(sl, minlength=n))
    return 2 * np.sqrt(area[np.asarray(ids, dtype=np.int64)] / np.pi)


def instance_metrics(gt, pred, roi, inst_overlap, min_voxels, min_pred_diam=0.0,
                     pred_lab=None, gt_lab=None,
                     roi_mode="clip", roi_min_frac=0.5):
    """Instance detection counts. gt/pred/roi are bool volumes.

    pred_lab: optional precomputed 3D instance labels for the prediction (e.g. from the
    deployed watershed). When None, predicted instances are plain 3D connected components.
    """
    whole = roi_mode == "whole"
    if not whole:
        gt = gt & roi
        pred = pred & roi

    if gt_lab is None:
        gt_lab = ndi.label(gt)[0]
    else:
        gt_lab = np.where(gt, gt_lab, 0)
    if whole:
        gt_lab = _keep_whole_by_roi(gt_lab, roi, roi_min_frac)
        gt = gt_lab > 0
    gt_ids = np.unique(gt_lab); gt_ids = gt_ids[gt_ids > 0]
    n_gt = int(len(gt_ids))
    if pred_lab is None:
        pred_lab, n_pred = ndi.label(pred)
        if whole:
            pred_lab = _keep_whole_by_roi(pred_lab, roi, roi_min_frac)
            pred = pred_lab > 0
    else:
        pred_lab = (_keep_whole_by_roi(pred_lab, roi, roi_min_frac) if whole
                    else np.where(roi, pred_lab, 0))
        pred = pred_lab > 0
        n_pred = int(len(np.unique(pred_lab)) - (1 if (pred_lab == 0).any() else 0))

    pred_ids = np.unique(pred_lab)
    pred_ids = pred_ids[pred_ids > 0]

    if min_voxels > 1 and len(pred_ids):
        # Drop small instances without relabeling -- relabeling would merge watershed splits
        sizes = np.bincount(pred_lab.ravel())
        too_small = np.flatnonzero(sizes < min_voxels)
        if len(too_small):
            pred_lab = np.where(np.isin(pred_lab, too_small), 0, pred_lab)
            pred = pred_lab > 0
            pred_ids = np.unique(pred_lab)
            pred_ids = pred_ids[pred_ids > 0]

    if min_pred_diam > 0 and len(pred_ids):
        # THE SAME RULE THE GT CARRIES. filter_gt_by_diameter keeps an object when its
        # LARGEST SECTION has apparent diameter 2*sqrt(area/pi) >= min_diam. Applying a
        # total-3D-voxel floor instead (--min-inst-voxels) is a different and much harsher
        # test: on BANC soma test, --min-inst-voxels 31 took recall from 0.943 to 0.520
        # because a correct prediction of a thin multi-section vesicle can total fewer
        # voxels than one fat single-section one. Judge predictions the way the GT was
        # judged, or the two sides are not measuring the same object class.
        area = np.zeros(int(pred_lab.max()) + 1)
        for z in range(pred_lab.shape[0]):
            s_ = pred_lab[z][pred_lab[z] > 0]
            if s_.size:
                area = np.maximum(area, np.bincount(s_, minlength=area.size))
        thin = np.flatnonzero((2 * np.sqrt(area / np.pi)) < min_pred_diam)
        thin = thin[thin > 0]
        if len(thin):
            pred_lab = np.where(np.isin(pred_lab, thin), 0, pred_lab)
            pred = pred_lab > 0
            pred_ids = np.unique(pred_lab)
            pred_ids = pred_ids[pred_ids > 0]
    n_pred = int(len(pred_ids))

    # A GT component is detected when enough of it is covered by predicted foreground
    tp_gt = 0
    if n_gt:
        covered = ndi.sum(pred.astype(np.float32), gt_lab, index=gt_ids)
        total = ndi.sum(np.ones_like(gt, dtype=np.float32), gt_lab, index=gt_ids)
        tp_gt = int(np.sum((covered / np.maximum(total, 1)) >= inst_overlap))

    # A predicted component is a false positive when it touches no GT voxel at all
    fp_pred = 0
    if n_pred:
        hits = ndi.sum(gt.astype(np.float32), pred_lab, index=pred_ids)
        fp_pred = int(np.sum(np.atleast_1d(hits) == 0))

    return dict(n_gt=n_gt, n_pred=n_pred, inst_tp=tp_gt,
                inst_fn=n_gt - tp_gt, inst_fp=fp_pred,
                gt_diams=apparent_diameters(gt_lab, gt_ids),
                pred_diams=apparent_diameters(pred_lab, pred_ids))


def prf(tp, fp, fn):
    p = tp / (tp + fp) if (tp + fp) else 0.0
    r = tp / (tp + fn) if (tp + fn) else 0.0
    f = 2 * p * r / (p + r) if (p + r) else 0.0
    return p, r, f


def sweep_from_histograms(pos_hist, neg_hist):
    """PR curve / best F1 / AP from probability histograms (descending threshold)."""
    edges = np.linspace(0.0, 1.0, N_BINS + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    # cumulative from the high end: predictions with prob >= threshold
    tp = np.cumsum(pos_hist[::-1])[::-1].astype(np.float64)
    fp = np.cumsum(neg_hist[::-1])[::-1].astype(np.float64)
    n_pos = pos_hist.sum()
    fn = n_pos - tp

    precision = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=(tp + fp) > 0)
    recall = np.divide(tp, tp + fn, out=np.zeros_like(tp), where=(tp + fn) > 0)
    f1 = np.divide(2 * precision * recall, precision + recall,
                   out=np.zeros_like(tp), where=(precision + recall) > 0)

    best = int(np.argmax(f1))
    # AP as the recall-weighted precision sum, walking from high threshold to low
    order = np.argsort(recall)
    r_sorted, p_sorted = recall[order], precision[order]
    ap = float(np.sum(np.diff(np.concatenate([[0.0], r_sorted])) * p_sorted))

    return dict(
        thresholds=centers.tolist(),
        precision=precision.tolist(),
        recall=recall.tolist(),
        best_f1=float(f1[best]),
        best_f1_threshold=float(centers[best]),
        best_f1_precision=float(precision[best]),
        best_f1_recall=float(recall[best]),
        average_precision=ap,
    )


def plot_pr(sweep, out_path, title, marks):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib unavailable; skipping PR curve")
        return

    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.plot(sweep["recall"], sweep["precision"], lw=1.5)
    for thr, (p, r, f) in marks.items():
        ax.plot(r, p, "o", ms=6, label=f"thr={thr:g}  F1={f:.3f}")
    ax.plot(sweep["best_f1_recall"], sweep["best_f1_precision"], "*", ms=14, color="crimson",
            label=f"best F1={sweep['best_f1']:.3f} @ {sweep['best_f1_threshold']:.3f}")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.grid(alpha=0.3)
    ax.set_title(f"{title}\nAP={sweep['average_precision']:.3f}", fontsize=10)
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"wrote {out_path}")


def main():
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    paths, lst_z_ranges = read_lst(args.lst)
    if args.limit:
        paths = paths[:args.limit]
    for p, (z0, z1) in sorted(lst_z_ranges.items()):
        print(f"  z-range {os.path.basename(p)}: scoring sections {z0}-{z1 - 1} only")

    model, ckpt_meta = load_model(args)
    print(f"checkpoint: {args.checkpoint}")
    print(f"  meta: {ckpt_meta}")
    print(f"mode={args.mode} margin={args.margin} quantize_uint8={args.quantize_uint8} "
          f"postproc={args.postproc} gt_instances={args.gt_instances} "
          f"instance_xy_stride={args.instance_xy_stride}")
    print(f"{len(paths)} zarrs from {args.lst}\n")

    pos_hist = np.zeros(N_BINS, dtype=np.int64)
    neg_hist = np.zeros(N_BINS, dtype=np.int64)
    voxel_totals = {t: dict(tp=0, fp=0, fn=0, tn=0) for t in args.thresholds}
    inst_totals = {t: dict(n_gt=0, n_pred=0, inst_tp=0, inst_fn=0, inst_fp=0)
                   for t in args.thresholds}
    # per-object diameters pooled over volumes; a median cannot be summed
    diam_pool = {t: dict(gt=[], pred=[]) for t in args.thresholds}
    rows = []
    n_roi_voxels = 0

    for path in tqdm(paths, desc="zarrs"):
        vols = zarr.open(path, mode="r")["volumes"]
        em = np.asarray(vols["em"][:], dtype=np.float32) / 255.0
        gt = np.asarray(vols["dcv_annot"][:])
        gt = gt > (127 if gt.max() > 1 else 0)          # {0,1} and {0,255} encodings

        if args.min_gt_diameter_px > 0:
            n_before = int(gt.sum())
            gt, n_kept, n_dropped = filter_gt_by_size(gt, args.min_gt_diameter_px)
            print(f"  {os.path.basename(path)}: GT size filter >="
                  f"{args.min_gt_diameter_px:g}px -> kept {n_kept}, dropped {n_dropped} "
                  f"objects ({100*(1-gt.sum()/max(n_before,1)):.1f}% of voxels removed)")

        zr = lst_z_ranges.get(path)
        if zr:
            n0 = em.shape[0]
            z0, z1 = max(0, zr[0]), min(n0, zr[1])
            em, gt = em[z0:z1], gt[z0:z1]
            print(f"  z-range: scoring z {z0}..{z1-1} of {n0}")
        if args.max_z:
            n0 = em.shape[0]
            em = em[:args.max_z]
            gt = gt[:args.max_z]
            print(f"  --max-z {args.max_z}: scoring z 0..{em.shape[0]-1} of {n0}")
        if "cell_seg" in vols:
            roi = np.asarray(vols["cell_seg"][:]).astype(bool)
            if zr:
                roi = roi[max(0, zr[0]):min(roi.shape[0], zr[1])]
            if args.max_z:
                roi = roi[:args.max_z]
            domain = "soma"
        elif args.roi_annotated_slices:
            annotated_z = gt.any(axis=(1, 2))           # partially annotated stack
            roi = np.zeros_like(gt, dtype=bool)
            roi[annotated_z] = True
            domain = "syn_annotated_slices"
            print(f"  {os.path.basename(path)}: scoring {int(annotated_z.sum())}/"
                  f"{gt.shape[0]} annotated z slices")
        else:
            roi = np.ones_like(gt, dtype=bool)          # full FOV is labeled
            domain = "syn"

        if args.score_margin > 0:
            m = args.score_margin
            if min(gt.shape[1], gt.shape[2]) > 2 * m + 16:
                keep = np.zeros_like(roi)
                keep[:, m:gt.shape[1] - m, m:gt.shape[2] - m] = True
                roi &= keep
            else:
                print(f"  ! {os.path.basename(path)}: too small for "
                      f"--score-margin {m}; scoring the full field")

        gt_lab = (gt_instance_labels(gt, args.gt_instances)
                  if args.gt_instances != "cc" else None)

        prob = np.empty(em.shape, dtype=np.float32)
        nz = em.shape[0]
        r = args.z_context // 2
        for z in range(nz):
            if args.z_context == 1:
                stack = em[z]
            else:   # replicate-pad at the stack edges, as in training
                idx = [min(max(z + d, 0), nz - 1) for d in range(-r, r + 1)]
                stack = np.stack([em[i] for i in idx], axis=0)
            prob[z] = predict_slice(model, stack, args)
        if args.quantize_uint8:
            prob = np.round(prob * 255.0) / 255.0

        # histograms over ROI voxels only
        pr_roi = prob[roi]
        gt_roi = gt[roi]
        pos_hist += np.histogram(pr_roi[gt_roi], bins=N_BINS, range=(0.0, 1.0))[0]
        neg_hist += np.histogram(pr_roi[~gt_roi], bins=N_BINS, range=(0.0, 1.0))[0]
        n_roi_voxels += int(roi.sum())

        row = dict(zarr=os.path.basename(path), domain=domain,
                   shape="x".join(map(str, em.shape)),
                   roi_voxels=int(roi.sum()), gt_voxels=int((gt & roi).sum()))

        for thr in args.thresholds:
            pred = prob >= thr
            tp = int((pred & gt & roi).sum())
            fp = int((pred & ~gt & roi).sum())
            fn = int((~pred & gt & roi).sum())
            tn = int((~pred & ~gt & roi).sum())
            voxel_totals[thr]["tp"] += tp
            voxel_totals[thr]["fp"] += fp
            voxel_totals[thr]["fn"] += fn
            voxel_totals[thr]["tn"] += tn

            k = args.instance_xy_stride
            # the watershed must know the grid it is on: seeding is specified in nm
            grid_nm = 8.0 * k
            if k > 1:
                # Same strided read production uses, applied to every volume alike
                i_prob, i_gt, i_roi = prob[:, ::k, ::k], gt[:, ::k, ::k], roi[:, ::k, ::k]
                i_gt_lab = (gt_instance_labels(i_gt, args.gt_instances, grid_nm)
                            if args.gt_instances != "cc" else None)
            else:
                i_prob, i_gt, i_roi, i_gt_lab = prob, gt, roi, gt_lab
            pred_lab = (pipeline_instance_labels(i_prob, thr, grid_nm)
                        if args.postproc == "pipeline" else None)
            im = instance_metrics(i_gt, i_prob >= thr, i_roi, args.inst_overlap,
                                  args.min_inst_voxels, args.min_pred_diameter_px, pred_lab=pred_lab,
                                  gt_lab=i_gt_lab, roi_mode=args.roi_mode,
                                  roi_min_frac=args.roi_min_frac)
            diam_pool[thr]["gt"].append(im.pop("gt_diams"))
            diam_pool[thr]["pred"].append(im.pop("pred_diams"))
            for k, v in im.items():
                inst_totals[thr][k] += v

            p, r, f = prf(tp, fp, fn)
            ip, ir, if1 = prf(im["inst_tp"], im["inst_fp"], im["inst_fn"])
            row.update({
                f"voxel_p@{thr:g}": round(p, 4),
                f"voxel_r@{thr:g}": round(r, 4),
                f"voxel_f1@{thr:g}": round(f, 4),
                f"inst_p@{thr:g}": round(ip, 4),
                f"inst_r@{thr:g}": round(ir, 4),
                f"inst_f1@{thr:g}": round(if1, 4),
                f"n_gt@{thr:g}": im["n_gt"],
                f"n_pred@{thr:g}": im["n_pred"],
            })
        rows.append(row)

    # ---- aggregate ----
    sweep = sweep_from_histograms(pos_hist, neg_hist)

    summary = dict(
        tag=args.tag,
        checkpoint=os.path.abspath(args.checkpoint),
        checkpoint_meta=ckpt_meta,
        lst=os.path.abspath(args.lst),
        n_zarrs=len(paths),
        domain=rows[0]["domain"] if rows else None,
        roi_voxels=n_roi_voxels,
        gt_voxels=int(pos_hist.sum()),
        gt_positive_fraction=float(pos_hist.sum() / max(n_roi_voxels, 1)),
        mode=args.mode, margin=args.margin, inner=args.inner,
        quantize_uint8=args.quantize_uint8,
        postproc=args.postproc, gt_instances=args.gt_instances,
        instance_xy_stride=args.instance_xy_stride,
        inst_overlap=args.inst_overlap, min_inst_voxels=args.min_inst_voxels,
        min_pred_diam=args.min_pred_diameter_px,
        # THE SCORED REGION. Added 2026-10-29 for the same reason as the seeding below:
        # it is the single parameter that moved every number in the last re-run (a 64 px
        # border is 16-38% of a soma cutout, 38-63% of a whole-cell one), and it was not
        # written down, so telling two runs apart meant re-deriving it from roi_voxels.
        score_margin=args.score_margin,
        roi_mode=args.roi_mode,
        # THE WATERSHED SEEDING, which decides how many objects exist at all. It lives in
        # inference/pipeline/utils.py as module globals and was NOT recorded here, so two
        # runs that differ only in seeding looked identical in their metadata: fafbWS and
        # fafbFINAL have the same checkpoint, the same settings and byte-identical VOXEL
        # metrics, yet 1208 against 1336 ground-truth objects, and nothing on disk said
        # why. Recorded as nm (the tuned quantity) and as the px actually used.
        seed_min_distance_nm=_SEED_NM[0], seed_smooth_sigma_nm=_SEED_NM[1],
        seed_min_distance_px=_SEED_PX[0], seed_smooth_sigma_px=_SEED_PX[1],
        git_head=_git_head(),
        timestamp=datetime.now().isoformat(timespec="seconds"),
        voxel=dict(), instance=dict(),
        sweep={k: v for k, v in sweep.items() if k not in ("thresholds", "precision", "recall")},
    )

    marks = {}
    print(f"\n{'='*78}\n{args.tag}  ({summary['domain']} domain, {len(paths)} zarrs, "
          f"{summary['gt_voxels']:,} GT voxels, {summary['gt_positive_fraction']*100:.3f}% of ROI)\n{'='*78}")
    for thr in args.thresholds:
        v = voxel_totals[thr]
        p, r, f = prf(v["tp"], v["fp"], v["fn"])
        summary["voxel"][f"{thr:g}"] = dict(precision=p, recall=r, f1=f, dice=f, **v)
        marks[thr] = (p, r, f)

        i = inst_totals[thr]
        ip, ir, if1 = prf(i["inst_tp"], i["inst_fp"], i["inst_fn"])
        summary["instance"][f"{thr:g}"] = dict(precision=ip, recall=ir, f1=if1, **i)

        print(f"thr={thr:g}")
        print(f"   voxel     P={p:.4f}  R={r:.4f}  F1={f:.4f}   "
              f"(TP={v['tp']:,} FP={v['fp']:,} FN={v['fn']:,})")
        print(f"   instance  P={ip:.4f}  R={ir:.4f}  F1={if1:.4f}   "
              f"({i['inst_tp']}/{i['n_gt']} GT vesicles detected, {i['inst_fp']} spurious "
              f"of {i['n_pred']} predicted)")
        gd = np.concatenate(diam_pool[thr]["gt"]) if diam_pool[thr]["gt"] else np.array([])
        pd_ = np.concatenate(diam_pool[thr]["pred"]) if diam_pool[thr]["pred"] else np.array([])
        if gd.size and pd_.size:
            mg, mp = float(np.median(gd)), float(np.median(pd_))
            summary["instance"][f"{thr:g}"].update(
                gt_diam_px=mg, pred_diam_px=mp, diam_ratio=mp / mg)
            print(f"   size      median diameter  GT={mg:.2f}px  pred={mp:.2f}px  "
                  f"ratio={mp / mg:.3f}   (1.000 = predictions the right size; "
                  f"<1 = eroded below the {args.min_gt_diameter_px or 6.25:g}px floor)")

    print(f"\nsweep: best voxel F1={sweep['best_f1']:.4f} @ thr={sweep['best_f1_threshold']:.3f} "
          f"(P={sweep['best_f1_precision']:.4f} R={sweep['best_f1_recall']:.4f}), "
          f"AP={sweep['average_precision']:.4f}")

    # ---- write outputs ----
    csv_path = os.path.join(args.out_dir, f"{args.tag}_per_zarr.csv")
    if rows:
        keys = list(rows[0].keys())
        with open(csv_path, "w") as f:
            f.write(",".join(keys) + "\n")
            for row in rows:
                f.write(",".join(str(row.get(k, "")) for k in keys) + "\n")
        print(f"\nwrote {csv_path}")

    json_path = os.path.join(args.out_dir, f"{args.tag}_summary.json")
    with open(json_path, "w") as f:
        json.dump(dict(summary, pr_curve=dict(thresholds=sweep["thresholds"],
                                              precision=sweep["precision"],
                                              recall=sweep["recall"])), f, indent=2)
    print(f"wrote {json_path}")

    # Flat CSVs alongside the JSON: the same numbers, in the form plot_soma_metrics.py and
    # any spreadsheet can read directly, so no downstream script has to parse the JSON.
    metrics_path = os.path.join(args.out_dir, f"{args.tag}_metrics.csv")
    fields = ["tag", "domain", "level", "threshold", "n_zarrs", "precision", "recall", "f1",
              "average_precision", "best_f1", "best_f1_threshold", "gt_voxels", "roi_voxels",
              "tp", "fp", "fn", "n_gt", "detected", "n_pred", "checkpoint", "lst"]
    with open(metrics_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for thr in args.thresholds:
            key = f"{thr:g}"
            base = dict(tag=args.tag, domain=summary["domain"], threshold=key,
                        n_zarrs=summary["n_zarrs"], checkpoint=summary["checkpoint"],
                        lst=summary["lst"], gt_voxels=summary["gt_voxels"],
                        roi_voxels=summary["roi_voxels"],
                        average_precision=sweep["average_precision"],
                        best_f1=sweep["best_f1"],
                        best_f1_threshold=sweep["best_f1_threshold"])
            v = summary["voxel"][key]
            w.writerow(dict(base, level="voxel", precision=v["precision"],
                            recall=v["recall"], f1=v["f1"],
                            tp=v["tp"], fp=v["fp"], fn=v["fn"]))
            i = summary["instance"][key]
            w.writerow(dict(base, level="instance", precision=i["precision"],
                            recall=i["recall"], f1=i["f1"], n_gt=i["n_gt"],
                            detected=i["inst_tp"], n_pred=i["n_pred"]))
    print(f"wrote {metrics_path}")

    curve_path = os.path.join(args.out_dir, f"{args.tag}_pr_curve.csv")
    with open(curve_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tag", "threshold", "precision", "recall"])
        for t, p, r in zip(sweep["thresholds"], sweep["precision"], sweep["recall"]):
            w.writerow([args.tag, round(t, 6), round(p, 6), round(r, 6)])
    print(f"wrote {curve_path}")

    plot_pr(sweep, os.path.join(args.out_dir, f"{args.tag}_pr_curve.png"),
            f"{args.tag} ({summary['domain']})", marks)


if __name__ == "__main__":
    main()
