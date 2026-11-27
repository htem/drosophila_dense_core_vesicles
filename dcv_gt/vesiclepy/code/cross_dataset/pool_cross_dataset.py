"""Pool the cross-dataset transfer scores of the production v2 soma DCV models, next to the in-dataset CV.

Inputs (small tables brought back from O2 job xeval_dcv, see llm/records/cross_dataset_eval_2026-11-19.md):
  RESULTS/fafbmodel_on_banc_{metrics,per_zarr}.csv   FAFB production model on all 46 BANC soma cutouts
  RESULTS/bancmodel_on_fafb_{metrics,per_zarr}.csv   BANC production model on all 46 FAFB soma cutouts
  data/external/kmd_soma_cv/cv_{fafb,banc}/          KMD's in-dataset 5-fold CV (same scorer and settings)

Pooling is KMD's (eval/scripts/pool_cv_results.py): voxel TP/FP/FN summed; object precision =
detected / n_pred and recall = detected / n_gt, with counts summed. A transfer run is one run over the
46-cutout union, so its own counts are already pooled.

Usage: python3 o2/cross_dataset_eval/pool_cross_dataset.py RESULTS_DIR
Writes data/derived/cross_dataset_eval/{pooled,per_cutout}_cross_dataset.csv
"""
import glob
import os
import sys

import pandas as pd

results_dir = sys.argv[1]
repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
out_dir = os.path.join(repo, "data", "derived", "cross_dataset_eval")
os.makedirs(out_dir, exist_ok=True)


def pool(metrics, model, gt, kind):
    """One row per threshold from KMD-format metrics rows (any number of folds)."""
    rows = []
    for thr, g in metrics.groupby("threshold"):
        vox, ins = g[g.level == "voxel"], g[g.level == "instance"]
        tp, fp, fn = vox.tp.sum(), vox.fp.sum(), vox.fn.sum()
        det, ngt, npred = ins.detected.sum(), ins.n_gt.sum(), ins.n_pred.sum()
        rows.append(dict(model=model, ground_truth=gt, comparison=kind, threshold=thr,
                         n_cutouts=int(vox.n_zarrs.sum()), n_gt_dcvs=int(ngt), n_pred_dcvs=int(npred),
                         voxel_precision=tp / (tp + fp), voxel_recall=tp / (tp + fn),
                         object_precision=det / npred, object_recall=det / ngt,
                         voxel_tp=int(tp), voxel_fp=int(fp), voxel_fn=int(fn), objects_detected=int(det)))
    return rows


rows, per_cutout = [], []
for tag, model, gt in [("fafbmodel_on_banc", "FAFB", "BANC"), ("bancmodel_on_fafb", "BANC", "FAFB")]:
    m = pd.read_csv(os.path.join(results_dir, f"{tag}_metrics.csv"))
    rows += pool(m, model, gt, "cross-dataset (production model)")
    pz = pd.read_csv(os.path.join(results_dir, f"{tag}_per_zarr.csv"))
    pz.insert(0, "ground_truth", gt)
    pz.insert(0, "model", model)
    per_cutout.append(pz)

for ds in ["fafb", "banc"]:
    fs = sorted(glob.glob(os.path.join(repo, "data", "external", "kmd_soma_cv", f"cv_{ds}", f"{ds}cvf*_test_metrics.csv")))
    assert len(fs) == 5, fs
    rows += pool(pd.concat(pd.read_csv(f) for f in fs), ds.upper(), ds.upper(), "in-dataset 5-fold CV (KMD)")

pooled = pd.DataFrame(rows).sort_values(["threshold", "comparison", "model"])
# Rule 32 guard: the CV rows must equal KMD's own pooled instance table.
for ds in ["fafb", "banc"]:
    kmd = pd.read_csv(os.path.join(repo, "data", "external", "kmd_soma_cv", f"cv_{ds}", "pooled_instance.csv"))
    ours = pooled[(pooled.comparison.str.startswith("in-dataset")) & (pooled.model == ds.upper())]
    j = ours.merge(kmd, on="threshold")
    assert ((j.object_precision - j.micro_p).abs() < 1e-9).all() and ((j.object_recall - j.micro_r).abs() < 1e-9).all(), ds
pooled.to_csv(os.path.join(out_dir, "pooled_cross_dataset.csv"), index=False, float_format="%.4f")
pd.concat(per_cutout).to_csv(os.path.join(out_dir, "per_cutout_cross_dataset.csv"), index=False)
print(pooled[pooled.threshold.isin([0.5, 0.8])].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
