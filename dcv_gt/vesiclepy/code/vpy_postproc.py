"""vpy_postproc.py -- one cutout: VesiclePy watershed sweep + dense-core filter + scoring, and our arm (ROADMAP §766).

Per cutout (CPU job; one array element per cutout):
  GT objects  : KMD's pipeline instancing of the binary mask (score_dcv_pr.GroundTruth).
  ours        : saved held-out map (predict_ours.py); voxel mask prob >= 0.8; objects =
                KMD's deployed watershed at 0.8 on the 8 nm grid, then the 50 nm floor.
  VesiclePy   : network output (predict_vesiclepy.py, 3 x 8 sections) -> legacy PyTC
                bcd_watershed(thres3, thres4) over the 8 real sections with its other
                defaults (thres1 0.9, thres2 0.8, thres5 0, seed_thres 32); small-instance
                removal (remove_small_objects, VesiclePy default thres_small 128 voxels) is
                applied after the watershed so several sizes share one watershed (identical
                to passing thres_small, which runs the same function last). Each instance is
                classified by VesiclePy's ves_cls (vpy_classify.py) on the 8-section CLAHE
                input; then the 6 GT sections are cut out and the 50 nm floor applied.
                Two forms are scored: 'raw' (all instances: clear AND dense-core vesicles,
                not a fair comparison) and 'dc' (only DV/DVH: the primary zero-shot arm).
  Grid        : thres3 x thres4 x thres_small (GRID_*); the default (0.3, 0.35, 128) is in it.
                Thresholds are CHOSEN later (aggregate_vpy.py) on the training folds only.

Writes <cmp>/results/per_cutout/<dataset>/<cutout>.csv (one row per arm x setting) and
<cutout>_sizebins.csv.

    python vpy_postproc.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb --index 0
"""
import argparse
import csv
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmd_code import load_kmd_namespace  # noqa: E402
from score_dcv_pr import GroundTruth, apply_floor, our_voxel_mask, score_arm  # noqa: E402
from vpy_classify import DENSE_CORE_CLASSES, VesicleClassifier  # noqa: E402
from vpy_common import OUR_THRESHOLD, cv_test_cutouts, load_cutout  # noqa: E402

GRID_THRES3 = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6)     # foreground threshold (default 0.3)
GRID_THRES4 = (0.1, 0.2, 0.35, 0.5, 0.65)        # seed distance threshold (default 0.35)
GRID_THRES_SMALL = (128, 64, 32)                 # small-instance removal, voxels (default 128)
DEFAULT_SETTING = (0.3, 0.35, 128)
GT_SECTIONS = slice(1, 7)                        # em_zctx index of the 6 painted sections


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--vesiclepy", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--index", type=int, default=None, help="cutout index in CV order")
    parser.add_argument("--only", default=None, help="cutout name (pilot)")
    parser.add_argument("--default-only", action="store_true", help="score the default setting only")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    parser.add_argument("--pred-name", default="vpy",
                        help="network outputs in <cmp>/preds/<pred-name>/ (fine-tuned: vpyft)")
    parser.add_argument("--arm", default="vesiclepy", help="arm label in the output rows")
    parser.add_argument("--skip-ours", action="store_true",
                        help="do not re-score our arm (the zero-shot tables already hold it)")
    return parser.parse_args()


def remove_small(labels, thres_small):
    """skimage remove_small_objects on a label image = drop ids with < thres_small voxels."""
    sizes = np.bincount(labels.ravel())
    small = sizes < thres_small
    small[0] = False
    return np.where(small[labels], 0, labels)


def score_ours(args, kmd, cutout, truth, gt_labels, name, record, rows, start):
    """Our held-out map: voxel mask and objects at 0.8, plus KMD's own instance metric."""
    prob = np.load(os.path.join(args.cmp, "preds", "ours", args.dataset, f"{name}.npy"))
    if prob.shape != cutout["gt"].shape:
        raise RuntimeError(f"{name}: our map {prob.shape} != GT {cutout['gt'].shape}")
    prob_float = prob.astype(np.float32) / 255.0
    our_labels, _ = apply_floor(kmd["pipeline_instance_labels"](prob_float, OUR_THRESHOLD, 8.0))
    record("ours", "dcv", (OUR_THRESHOLD, np.nan, np.nan), our_voxel_mask(prob, OUR_THRESHOLD), our_labels)
    # KMD's own instance metric on the same objects, to cross-check his published CV table
    kmd_inst = kmd["instance_metrics"](cutout["gt"], prob_float >= OUR_THRESHOLD, cutout["roi"], 0.25, 0,
                                       6.25, pred_lab=kmd["pipeline_instance_labels"](prob_float, OUR_THRESHOLD, 8.0),
                                       gt_lab=gt_labels, roi_mode="clip")
    rows[-1].update(kmd_inst_tp=kmd_inst["inst_tp"], kmd_inst_fp=kmd_inst["inst_fp"],
                    kmd_n_gt=kmd_inst["n_gt"], kmd_n_pred=kmd_inst["n_pred"])
    print(f"  ours done ({time.time() - start:.0f}s)", flush=True)


def main():
    args = parse_args()
    from connectomics.utils.process import bcd_watershed   # legacy PyTC, as VesiclePy calls it
    import h5py

    kmd = load_kmd_namespace(args.kmd_repo)
    cutouts = cv_test_cutouts(args.kmd_repo, args.dataset)
    if args.only:
        cutouts = [c for c in cutouts if c[1] == args.only]
    else:
        cutouts = [cutouts[args.index]]
    fold, name, zarr_path = cutouts[0]
    out_dir = os.path.join(args.cmp, "results",
                           "per_cutout" if args.pred_name == "vpy" else f"per_cutout_{args.pred_name}", args.dataset)
    os.makedirs(out_dir, exist_ok=True)
    start = time.time()

    cutout = load_cutout(zarr_path)
    gt_labels = kmd["pipeline_instance_labels"](cutout["gt"].astype(np.float32), 0.5, 8.0)
    truth = GroundTruth(cutout["gt"], cutout["roi"], gt_labels, args.dataset)
    print(f"{name} fold {fold}: {truth.n} GT objects, {int(truth.scored.sum())} scored "
          f"({time.time() - start:.0f}s)", flush=True)

    rows, bin_rows = [], []

    def record(arm, form, setting, voxel_mask, labels, extra=None):
        row, bins = score_arm(truth, voxel_mask, labels)
        base = dict(dataset=args.dataset, cutout=name, fold=fold, arm=arm, form=form,
                    thres3=setting[0], thres4=setting[1], thres_small=setting[2])
        rows.append(dict(base, gt_vox_scored=truth.gt_voxels_scored, **row, **(extra or {})))
        bin_rows.extend(dict(base, **b) for b in bins)

    # ---- ours: saved held-out map
    if args.skip_ours:
        print("  our arm skipped (--skip-ours)", flush=True)
    else:
        score_ours(args, kmd, cutout, truth, gt_labels, name, record, rows, start)

    # ---- VesiclePy
    network = np.load(os.path.join(args.cmp, "preds", args.pred_name, args.dataset, f"{name}.npy"))
    with h5py.File(os.path.join(args.cmp, "inputs", args.dataset, f"{name}_clahe.h5"), "r") as handle:
        clahe_image = handle["main"][1:-1]                         # the 8 real sections
    if network.shape[1:] != clahe_image.shape or clahe_image.shape[0] != 8:
        raise RuntimeError(f"{name}: network {network.shape} vs CLAHE {clahe_image.shape}")
    classifier = VesicleClassifier(args.vesiclepy, n_threads=args.threads)
    if args.default_only:
        settings_t34 = [DEFAULT_SETTING[:2]]
        smalls = (DEFAULT_SETTING[2],)
    else:
        settings_t34 = [(t3, t4) for t3 in GRID_THRES3 for t4 in GRID_THRES4]
        smalls = GRID_THRES_SMALL
    for thres3, thres4 in settings_t34:
        segmentation = bcd_watershed(network, thres3=thres3, thres4=thres4, thres_small=0,
                                     remove_small_mode="background").astype(np.int64)
        for thres_small in smalls:
            labels8 = remove_small(segmentation, thres_small)
            classes = classifier.classify(clahe_image, labels8)
            lookup_dc = np.zeros(int(labels8.max()) + 1, dtype=bool)
            for label_id, cls in classes.items():
                lookup_dc[label_id] = cls in DENSE_CORE_CLASSES
            labels6 = labels8[GT_SECTIONS]
            raw_labels, n_raw = apply_floor(labels6)
            dc_labels, n_dc = apply_floor(np.where(lookup_dc[labels6], labels6, 0))
            n_classes = np.bincount(np.array(list(classes.values()) or [0], dtype=int), minlength=3)
            extra = dict(n_inst_8sec=len(classes), n_cv=int(n_classes[0]), n_dv=int(n_classes[1]),
                         n_dvh=int(n_classes[2]), n_raw_floor=n_raw, n_dc_floor=n_dc)
            setting = (thres3, thres4, thres_small)
            record(args.arm, "raw", setting, raw_labels > 0, raw_labels, extra)
            record(args.arm, "dc", setting, dc_labels > 0, dc_labels, extra)
        print(f"  thres3 {thres3} thres4 {thres4}: {int(segmentation.max())} instances "
              f"({time.time() - start:.0f}s)", flush=True)

    for path, table in ((os.path.join(out_dir, f"{name}.csv"), rows),
                        (os.path.join(out_dir, f"{name}_sizebins.csv"), bin_rows)):
        fields = list(dict.fromkeys(k for r in table for k in r))
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(table)
    print(f"wrote {out_dir}/{name}.csv ({len(rows)} rows, {time.time() - start:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
