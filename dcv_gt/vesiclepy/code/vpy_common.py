"""vpy_common.py -- shared facts and loaders for the VesiclePy comparison (ROADMAP §766).

Decisions held for every record of this comparison (ASB's two open questions, decided
2026-11-19 by dcv-laptop2): (1) VesiclePy is run BOTH zero-shot and fine-tuned; (2) only the
painted SOMA cutouts are scored. KMD's whole-cell cutouts are partly training data in every
fold, so they are never presented as held out.

Ground truth = the union of KMD's five CV test lists per dataset (46 FAFB + 46 BANC soma
cutouts, each held out from exactly one fold model). Cutouts are zarr v2 at 8 nm in xy;
z is the section thickness (FAFB 40 nm, BANC 45 nm).
"""
import os
import re

import numpy as np
import zarr

DATASETS = ("fafb", "banc")
N_FOLDS = 5
XY_NM = 8.0
Z_NM = {"fafb": 40.0, "banc": 45.0}
SCORE_MARGIN_PX = 64          # KMD's --score-margin: border excluded from scoring
GT_FLOOR_PX = 6.25            # 50 nm at 8 nm: the GT floor, applied to every prediction too
OUR_THRESHOLD = 0.8           # deployed threshold of our detector

_LST_LINE = re.compile(r"^'(?P<path>[^']+)'")


def cv_test_cutouts(kmd_repo, dataset):
    """-> list of (fold, cutout_name, zarr_path) over the 5 CV test lists, in fold order."""
    rows = []
    for fold in range(N_FOLDS):
        lst = os.path.join(kmd_repo, "train", "dataset", "cv", f"{dataset}_f{fold}_test.lst")
        with open(lst) as handle:
            for line in handle:
                match = _LST_LINE.match(line.strip())
                if match:
                    path = match.group("path")
                    rows.append((fold, os.path.basename(path).replace(".zarr", ""), path))
    names = [r[1] for r in rows]
    if len(set(names)) != len(names):
        raise RuntimeError(f"{dataset}: a cutout appears in more than one CV test list")
    return rows


def load_cutout(zarr_path):
    """Read one painted soma cutout.

    Returns dict with
      em       (6, Y, X) uint8   -- the 6 GT sections
      em_zctx  (8, Y, X) uint8   -- one extra section each side (em_zctx[1:-1] == em)
      gt       (6, Y, X) bool    -- dcv_annot > 127 (the mask is 0/255)
      roi      (6, Y, X) bool    -- cell_seg AND a 64 px border excluded (KMD's scored region)
    """
    vols = zarr.open(zarr_path, mode="r")["volumes"]
    em = np.asarray(vols["em"][:])
    em_zctx = np.asarray(vols["em_zctx"][:])
    if em_zctx.shape[0] != em.shape[0] + 2 or not np.array_equal(em_zctx[1:-1], em):
        raise RuntimeError(f"{zarr_path}: em_zctx is not em plus one section each side")
    gt_raw = np.asarray(vols["dcv_annot"][:])
    gt = gt_raw > (127 if gt_raw.max() > 1 else 0)
    roi = np.asarray(vols["cell_seg"][:]).astype(bool)
    margin = SCORE_MARGIN_PX
    keep = np.zeros_like(roi)
    if min(gt.shape[1], gt.shape[2]) > 2 * margin + 16:
        keep[:, margin:gt.shape[1] - margin, margin:gt.shape[2] - margin] = True
    else:
        raise RuntimeError(f"{zarr_path}: too small for the {margin} px score margin")
    roi &= keep
    return dict(em=em, em_zctx=em_zctx, gt=gt, roi=roi)
