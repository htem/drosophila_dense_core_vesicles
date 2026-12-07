"""check_scratch.py -- sanity check of the from-scratch arm.

1. Per-cutout rows sum to the pooled rows (both summaries).
2. One cutout recomputed by hand, outside score_dcv_pr: voxel TP/FP/FN of the KMD-instancing arm
   from the raw .npy at the fold's tuned threshold, and its IoU >= 0.5 matches counted with plain
   numpy (unique pairs, so no assignment is needed) -- objects are not restricted to the ROI here,
   so the object counts are a near-check, the voxel counts an exact one.
3. Every held-out prediction came from its own fold model (split.json test fold vs the CV list).
"""
import glob, json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmd_code import load_kmd_namespace
from vpy_common import cv_test_cutouts, load_cutout

# Working directory and detector repository: set DCV_SSL_DATA1 and DCV_DETECTOR_ROOT.
CMP = os.path.join(os.environ.get("DCV_SSL_DATA1", "/path/to/dcv_ssl"), "vesiclepy_cmp")
KD = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
R = f"{CMP}/results"

# 1. sums
rows = pd.concat([pd.read_csv(f) for f in glob.glob(f"{R}/per_cutout_controls_kmdinst/vpyscratch/*/*.csv")
                  if not f.endswith("_sizebins.csv")])
tuned = pd.read_csv(f"{R}/summary_scratch_kmdinst/controls_tuned_settings.csv").query("target == 'tunedvox'")
pooled = pd.read_csv(f"{R}/summary_scratch_kmdinst/controls_pooled_metrics.csv").set_index(["dataset", "report_arm"])
for ds in ("fafb", "banc"):
    pick = []
    for _, t in tuned[tuned.dataset == ds].iterrows():
        pick.append(rows[(rows.dataset == ds) & (rows.fold == t.test_fold) & np.isclose(rows.kmd_threshold, t.kmd_threshold)])
    pick = pd.concat(pick)
    ref = pooled.loc[(ds, "vesiclepy_scratch_kmdinst_tunedvox")]
    for c in ("vox_tp", "vox_fp", "vox_fn", "n_gt", "n_pred", "iou_tp_gt"):
        print(ds, c, int(pick[c].sum()), int(ref[c]), "OK" if int(pick[c].sum()) == int(ref[c]) else "MISMATCH")
    print(ds, "cutouts", pick.cutout.nunique())

# 3. fold provenance
for ds in ("fafb", "banc"):
    for fold, name, _ in cv_test_cutouts(KD, ds):
        split = json.load(open(f"{CMP}/ft/scratch/{ds}/f{fold}/split.json"))
        assert split["test_fold"] == fold and name not in split["train"] + split["val"], (ds, fold, name)
print("fold provenance OK: every test cutout is outside its fold model's train/val")

# 2. one cutout by hand
kmd = load_kmd_namespace(KD)
fold, name, path = cv_test_cutouts(KD, "fafb")[0]
thr = float(tuned[(tuned.dataset == "fafb") & (tuned.test_fold == fold)].kmd_threshold.iloc[0])
cut = load_cutout(path)
net = np.load(f"{CMP}/preds/vpyscratch/fafb/{name}.npy")
fg = net[0][1:7].astype(np.float32) / 255.0
mask = fg >= thr
gt, roi = cut["gt"], cut["roi"]
print(name, "fold", fold, "thr", thr, "vox tp/fp/fn by hand", int((mask & gt & roi).sum()), int((mask & ~gt & roi).sum()), int((~mask & gt & roi).sum()))
print(rows[(rows.cutout == name) & np.isclose(rows.kmd_threshold, thr)][["vox_tp", "vox_fp", "vox_fn", "n_gt", "n_pred", "iou_tp_gt"]].to_string(index=False))
P = kmd["pipeline_instance_labels"](fg, thr, 8.0)
G = kmd["pipeline_instance_labels"](gt.astype(np.float32), 0.5, 8.0)
both = (P > 0) & (G > 0)
pairs, inter = np.unique(np.stack([G[both], P[both]]), axis=1, return_counts=True)
gs = np.bincount(G.ravel()); ps = np.bincount(P.ravel())
iou = inter / (gs[pairs[0]] + ps[pairs[1]] - inter)
print("IoU>=0.5 pairs by hand (all objects, no ROI/floor restriction):", int((iou >= 0.5).sum()),
      "GT objects", int(G.max()), "pred objects", int(P.max()))
