"""score_dcv_pr.py -- ONE scorer for our DCV detector and VesiclePy on the painted soma GT (ROADMAP §766).

Both models are scored by the functions below and nothing else, on the same cutouts, the
same scored region and the same ground-truth objects.

SCORED REGION (KMD's CV settings): voxels inside cell_seg, minus a 64 px xy border; the 6
painted sections only. GT = dcv_annot > 127 (a binary 0/255 mask).

1. VOXEL precision / recall: TP/FP/FN summed over scored voxels, pooled by summing counts
   over cutouts (micro). This is the definition of KMD's CV numbers (evaluate_model.py:
   prob >= threshold after rounding to uint8). For our detector the voxel mask is
   prob >= 0.8 (deployed); for VesiclePy it is its final instance mask.

2. PER-VESICLE precision / recall, two matching rules, both one-to-one:
   - IoU: a GT and a predicted object match when their 3D IoU >= 0.5 (greedy, highest IoU
     first; above 0.5 a match is unique anyway).
   - centroid: match when the 3D centroids lie within 50 nm (z in nm from the section
     thickness, xy at 8 nm; greedy, nearest first).
   GT objects = KMD's deployed 2D-watershed + 3D-stitch instancing of the binary mask
   (pipeline_instance_labels at 0.5, 8 nm grid), as in his CV scoring. Every predicted
   object set has the GT's own 50 nm floor applied (largest-section apparent diameter
   2*sqrt(area/pi) >= 6.25 px), as KMD applies it to ours. An object (GT or predicted)
   is scored when >= 50% of its voxels lie in the scored region, and is kept whole (the
   rule of KMD's --roi-mode whole; his CV run used the default 'clip', and his own instance
   metric is reported beside ours for our arm), so a vesicle on the cell border is not cut. Recall = matched scored
   GT / scored GT; precision = scored predictions matched to any GT object / scored
   predictions.

3. DETECTION RATE vs GT VESICLE SIZE: scored GT objects binned by largest-section apparent
   diameter in nm (SIZE_BINS_NM), with the fraction matched under each rule.

CLI: reproduce KMD's published CV voxel numbers from our saved held-out predictions
(the gate before anything else is scored):

    python score_dcv_pr.py --check-kmd --kmd-repo KD --cmp CMP --dataset fafb
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_common import (GT_FLOOR_PX, OUR_THRESHOLD, XY_NM, Z_NM,  # noqa: E402
                        cv_test_cutouts, load_cutout)

IOU_MATCH = 0.5
CENTROID_MATCH_NM = 50.0
ROI_MIN_FRACTION = 0.5
SIZE_BINS_NM = [50, 60, 70, 80, 90, 100, 120, 150, np.inf]


# ---------------------------------------------------------------- object utilities
def relabel_sequential(labels):
    """Map ids to 1..n (0 stays background) so bincount arrays stay small."""
    ids = np.unique(labels)
    ids = ids[ids > 0]
    lookup = np.zeros(int(labels.max()) + 1 if labels.size else 1, dtype=np.int32)
    lookup[ids] = np.arange(1, ids.size + 1, dtype=np.int32)
    return lookup[labels], int(ids.size)


def max_section_diameter_px(labels, n_objects):
    """Largest-section apparent diameter 2*sqrt(area/pi) per object id 0..n (KMD's rule)."""
    area = np.zeros(n_objects + 1, dtype=np.int64)
    for z in range(labels.shape[0]):
        section = labels[z][labels[z] > 0]
        if section.size:
            area = np.maximum(area, np.bincount(section, minlength=n_objects + 1))
    return 2.0 * np.sqrt(area / np.pi)


def apply_floor(labels, min_diameter_px=GT_FLOOR_PX):
    """Drop objects below the GT's 50 nm floor; returns sequential labels."""
    labels, n_objects = relabel_sequential(labels)
    if n_objects == 0:
        return labels, 0
    diameters = max_section_diameter_px(labels, n_objects)
    keep = diameters >= min_diameter_px
    keep[0] = False
    lookup = np.zeros(n_objects + 1, dtype=np.int32)
    lookup[keep] = np.arange(1, int(keep.sum()) + 1, dtype=np.int32)
    return lookup[labels], int(keep.sum())


def scored_objects(labels, n_objects, roi):
    """Boolean per id 0..n: >= ROI_MIN_FRACTION of the object's voxels lie in roi."""
    total = np.bincount(labels.ravel(), minlength=n_objects + 1)
    inside = np.bincount(labels[roi].ravel(), minlength=n_objects + 1)
    keep = inside >= ROI_MIN_FRACTION * np.maximum(total, 1)
    keep[0] = False
    keep &= total > 0
    return keep


def centroids_nm(labels, n_objects, z_nm):
    """(n+1, 3) centroid per id in nm (row 0 unused)."""
    zz, yy, xx = np.nonzero(labels)
    ids = labels[zz, yy, xx]
    counts = np.maximum(np.bincount(ids, minlength=n_objects + 1), 1)
    out = np.zeros((n_objects + 1, 3))
    out[:, 0] = np.bincount(ids, weights=zz, minlength=n_objects + 1) / counts * z_nm
    out[:, 1] = np.bincount(ids, weights=yy, minlength=n_objects + 1) / counts * XY_NM
    out[:, 2] = np.bincount(ids, weights=xx, minlength=n_objects + 1) / counts * XY_NM
    return out


# ---------------------------------------------------------------- matching
def match_iou(gt_labels, n_gt, pred_labels, n_pred):
    """One-to-one IoU >= 0.5 matches -> (gt_matched[n_gt+1], pred_matched[n_pred+1])."""
    gt_matched = np.zeros(n_gt + 1, dtype=bool)
    pred_matched = np.zeros(n_pred + 1, dtype=bool)
    both = (gt_labels > 0) & (pred_labels > 0)
    if not both.any():
        return gt_matched, pred_matched
    key = gt_labels[both].astype(np.int64) * (n_pred + 1) + pred_labels[both]
    pair_keys, intersection = np.unique(key, return_counts=True)
    gt_ids, pred_ids = pair_keys // (n_pred + 1), pair_keys % (n_pred + 1)
    gt_size = np.bincount(gt_labels.ravel(), minlength=n_gt + 1)
    pred_size = np.bincount(pred_labels.ravel(), minlength=n_pred + 1)
    iou = intersection / (gt_size[gt_ids] + pred_size[pred_ids] - intersection)
    for i in np.argsort(-iou):
        if iou[i] < IOU_MATCH:
            break
        g, p = gt_ids[i], pred_ids[i]
        if not gt_matched[g] and not pred_matched[p]:
            gt_matched[g] = pred_matched[p] = True
    return gt_matched, pred_matched


def match_centroid(gt_centroids, pred_centroids):
    """One-to-one centroid matches within CENTROID_MATCH_NM (rows 0 are ignored)."""
    n_gt, n_pred = len(gt_centroids) - 1, len(pred_centroids) - 1
    gt_matched = np.zeros(n_gt + 1, dtype=bool)
    pred_matched = np.zeros(n_pred + 1, dtype=bool)
    if n_gt == 0 or n_pred == 0:
        return gt_matched, pred_matched
    distances = cKDTree(gt_centroids[1:]).sparse_distance_matrix(
        cKDTree(pred_centroids[1:]), CENTROID_MATCH_NM, output_type="coo_matrix")
    order = np.argsort(distances.data)
    for g, p in zip(distances.row[order] + 1, distances.col[order] + 1):
        if not gt_matched[g] and not pred_matched[p]:
            gt_matched[g] = pred_matched[p] = True
    return gt_matched, pred_matched


# ---------------------------------------------------------------- one cutout
class GroundTruth:
    """GT objects of one cutout, computed once and reused for every arm."""

    def __init__(self, gt, roi, gt_labels, dataset):
        self.gt, self.roi, self.dataset = gt, roi, dataset
        self.z_nm = Z_NM[dataset]
        self.labels, self.n = relabel_sequential(gt_labels)
        self.scored = scored_objects(self.labels, self.n, roi)
        self.centroids = centroids_nm(self.labels, self.n, self.z_nm)
        self.diameter_nm = max_section_diameter_px(self.labels, self.n) * XY_NM
        self.gt_voxels_scored = int((gt & roi).sum())


def score_arm(truth, pred_voxel_mask, pred_labels):
    """Score one prediction against one cutout's GT.

    pred_voxel_mask : bool (Z,Y,X) for the voxel metric
    pred_labels     : int  (Z,Y,X) predicted objects, floor ALREADY applied
    Returns (row dict of counts, size-bin rows list).
    """
    roi, gt = truth.roi, truth.gt
    row = dict(
        vox_tp=int((pred_voxel_mask & gt & roi).sum()),
        vox_fp=int((pred_voxel_mask & ~gt & roi).sum()),
        vox_fn=int((~pred_voxel_mask & gt & roi).sum()),
    )
    pred_labels, n_pred = relabel_sequential(pred_labels)
    pred_scored = scored_objects(pred_labels, n_pred, roi)
    gt_iou, pred_iou = match_iou(truth.labels, truth.n, pred_labels, n_pred)
    gt_cen, pred_cen = match_centroid(truth.centroids, centroids_nm(pred_labels, n_pred, truth.z_nm))
    row.update(
        n_gt=int(truth.scored.sum()), n_pred=int(pred_scored.sum()),
        iou_tp_gt=int((gt_iou & truth.scored).sum()), iou_tp_pred=int((pred_iou & pred_scored).sum()),
        cen_tp_gt=int((gt_cen & truth.scored).sum()), cen_tp_pred=int((pred_cen & pred_scored).sum()),
    )
    bins = []
    diam = truth.diameter_nm
    for lo, hi in zip(SIZE_BINS_NM[:-1], SIZE_BINS_NM[1:]):
        in_bin = truth.scored & (diam >= lo) & (diam < hi)
        bins.append(dict(bin_lo_nm=lo, bin_hi_nm=hi, n_gt=int(in_bin.sum()),
                         det_iou=int((in_bin & gt_iou).sum()), det_cen=int((in_bin & gt_cen).sum())))
    below = truth.scored & (diam < SIZE_BINS_NM[0])
    if below.any():
        print(f"WARNING: {int(below.sum())} scored GT objects are below {SIZE_BINS_NM[0]} nm "
              "(the GT floor); they are left out of the size bins", file=sys.stderr)
    return row, bins


def prf(tp, fp, fn):
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else float("nan")
    return precision, recall, f1


def our_voxel_mask(prob_uint8, threshold):
    """KMD's quantised comparison: round(prob*255)/255 >= threshold, in float32."""
    return (prob_uint8.astype(np.float32) / 255.0) >= threshold


# ---------------------------------------------------------------- reproduction gate
def check_kmd(args):
    """Reproduce KMD's pooled CV voxel P/R (thresholds 0.5 and 0.8) from our saved maps."""
    cutouts = cv_test_cutouts(args.kmd_repo, args.dataset)
    pred_dir = os.path.join(args.cmp, "preds", "ours", args.dataset)
    thresholds = (0.5, OUR_THRESHOLD)
    ours = {t: dict(tp=0, fp=0, fn=0) for t in thresholds}
    published = {t: dict(tp=0, fp=0, fn=0) for t in thresholds}
    per_fold_rows = []
    for fold in range(5):
        summary_path = os.path.join(args.kmd_repo, "eval", "results", f"cv_{args.dataset}",
                                    f"{args.dataset}cvf{fold}_test_summary.json")
        with open(summary_path) as handle:
            summary = json.load(handle)
        fold_counts = {t: dict(tp=0, fp=0, fn=0) for t in thresholds}
        for f, name, zarr_path in cutouts:
            if f != fold:
                continue
            cutout = load_cutout(zarr_path)
            prob = np.load(os.path.join(pred_dir, f"{name}.npy"))
            for t in thresholds:
                mask = our_voxel_mask(prob, t)
                fold_counts[t]["tp"] += int((mask & cutout["gt"] & cutout["roi"]).sum())
                fold_counts[t]["fp"] += int((mask & ~cutout["gt"] & cutout["roi"]).sum())
                fold_counts[t]["fn"] += int((~mask & cutout["gt"] & cutout["roi"]).sum())
        for t in thresholds:
            kmd_counts = summary["voxel"][f"{t:g}"]
            for k in ("tp", "fp", "fn"):
                ours[t][k] += fold_counts[t][k]
                published[t][k] += kmd_counts[k]
            per_fold_rows.append(dict(dataset=args.dataset, fold=fold, threshold=t,
                                      **{f"ours_{k}": fold_counts[t][k] for k in ("tp", "fp", "fn")},
                                      **{f"kmd_{k}": kmd_counts[k] for k in ("tp", "fp", "fn")}))
            print(f"fold {fold} thr {t}: ours tp/fp/fn {fold_counts[t]['tp']}/{fold_counts[t]['fp']}/"
                  f"{fold_counts[t]['fn']}  KMD {kmd_counts['tp']}/{kmd_counts['fp']}/{kmd_counts['fn']}",
                  flush=True)
    ok = True
    for t in thresholds:
        p_o, r_o, _ = prf(ours[t]["tp"], ours[t]["fp"], ours[t]["fn"])
        p_k, r_k, _ = prf(published[t]["tp"], published[t]["fp"], published[t]["fn"])
        same = abs(p_o - p_k) < 5e-4 and abs(r_o - r_k) < 5e-4
        ok &= same
        print(f"POOLED {args.dataset} thr {t}: ours P {p_o:.4f} R {r_o:.4f} | KMD P {p_k:.4f} "
              f"R {r_k:.4f} -> {'REPRODUCED' if same else 'NOT REPRODUCED'}", flush=True)
    out_csv = os.path.join(args.cmp, "results", f"kmd_check_{args.dataset}.csv")
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    import csv
    with open(out_csv, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(per_fold_rows[0].keys()))
        writer.writeheader()
        writer.writerows(per_fold_rows)
    print(f"wrote {out_csv}")
    if not ok:
        raise SystemExit("KMD's CV voxel numbers were NOT reproduced: stop the 'ours' arm and find out why")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-kmd", action="store_true", required=True)
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    check_kmd(parser.parse_args())
