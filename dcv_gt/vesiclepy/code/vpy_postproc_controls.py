"""vpy_postproc_controls.py -- review controls for the VesiclePy comparison, one cutout x one model (ROADMAP §766).

Decisions held for every record of this comparison: (1) VesiclePy is run BOTH zero-shot and
fine-tuned; (2) only the painted SOMA cutouts are scored. KMD's whole-cell cutouts are never
presented as held out.

Why (scientific review of 2026-11-19, findings 2-4):
  * Finding 2, instancing: GT objects and our objects come from KMD's pipeline_instance_labels,
    VesiclePy's from bcd_watershed. Control arm 'kmdinst': KMD's instancing run on VesiclePy's
    own foreground channel (network[0]) at a sweep of thresholds, then the same 50 nm floor and
    the same scorer. If VesiclePy's per-vesicle gap is a post-processing difference, this arm
    closes it.
  * Finding 3, size gates: the first grid never went below thres_small 32 voxels and never
    swept seed_thres (32) or thres1 (0.9), so VesiclePy's small-DCV misses could be a gate.
    Extended watershed grid: thres1 x thres3 x thres4 x seed_thres, each followed by
    thres_small in GRID_THRES_SMALL (0 = no removal). The zero-shot default (0.9, 0.3, 0.35,
    32, 128) is in the grid so the first tables can be reproduced (rule 32 check).
  * Finding 4: per-vesicle tuning is done downstream (aggregate_controls.py) from these rows.

Forms written: 'raw' (every watershed instance) for both models; 'dc' (VesiclePy's dense-core
classifier, DV/DVH only) for the zero-shot model only, because that is its primary arm and the
fine-tuned model's primary arm is raw; 'kmdinst' for both. The classifier labels each instance
from its bounding box only, so instances are classified once per watershed and the class is
reused for every thres_small.

Writes <cmp>/results/per_cutout_controls/<pred-name>/<dataset>/<cutout>.csv and _sizebins.csv.

    python vpy_postproc_controls.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb \
        --index 0 --pred-name vpyft --arm vesiclepy_ft
"""
import argparse
import csv
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmd_code import load_kmd_namespace  # noqa: E402
from score_dcv_pr import GroundTruth, apply_floor, score_arm  # noqa: E402
from vpy_classify import DENSE_CORE_CLASSES, VesicleClassifier  # noqa: E402
from vpy_common import cv_test_cutouts, load_cutout  # noqa: E402
from vpy_postproc import GT_SECTIONS, remove_small  # noqa: E402

GRID_THRES1 = (0.9, 0.7)                      # seed foreground threshold (default 0.9)
GRID_THRES3 = (0.1, 0.2, 0.3, 0.5)            # foreground threshold (default 0.3)
GRID_THRES4 = (-0.2, 0.0, 0.1, 0.2, 0.35)     # seed signed-distance threshold (default 0.35)
GRID_SEED_THRES = (32, 16, 8, 4)              # seed small-object removal, voxels (default 32)
GRID_THRES_SMALL = (128, 64, 32, 16, 8, 0)    # instance small-object removal, voxels (default 128)
GRID_KMD_THRESHOLD = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)   # 'kmdinst' foreground thresholds
SETTING_COLUMNS = ("thres1", "thres3", "thres4", "seed_thres", "thres_small", "kmd_threshold")


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--vesiclepy", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--index", type=int, default=None, help="cutout index in CV order")
    parser.add_argument("--only", default=None, help="cutout name (pilot)")
    parser.add_argument("--pred-name", required=True, choices=["vpy", "vpyft", "vpyscratch"])
    parser.add_argument("--arm", required=True, help="arm label in the output rows")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    parser.add_argument("--small-grid", action="store_true", help="pilot: two watersheds only")
    parser.add_argument("--kmdinst-only", action="store_true",
                        help="finding-2 control only (no watershed grid); writes per_cutout_controls_kmdinst/")
    parser.add_argument("--all", action="store_true", help="loop over every cutout of the dataset in one process")
    return parser.parse_args()


def main():
    args = parse_args()
    kmd = load_kmd_namespace(args.kmd_repo)
    cutouts = cv_test_cutouts(args.kmd_repo, args.dataset)
    if args.all:
        pass
    elif args.only:
        cutouts = [c for c in cutouts if c[1] == args.only]
    else:
        cutouts = [cutouts[args.index]]
    for cutout_row in cutouts:
        run_cutout(args, kmd, cutout_row)


def run_cutout(args, kmd, cutout_row):
    from connectomics.utils.process import bcd_watershed   # legacy PyTC, as VesiclePy calls it
    import h5py

    fold, name, zarr_path = cutout_row
    sub = "per_cutout_controls_kmdinst" if args.kmdinst_only else "per_cutout_controls"
    out_dir = os.path.join(args.cmp, "results", sub, args.pred_name, args.dataset)
    os.makedirs(out_dir, exist_ok=True)
    start = time.time()

    cutout = load_cutout(zarr_path)
    gt_labels = kmd["pipeline_instance_labels"](cutout["gt"].astype(np.float32), 0.5, 8.0)
    truth = GroundTruth(cutout["gt"], cutout["roi"], gt_labels, args.dataset)
    print(f"{name} fold {fold} ({args.pred_name}): {truth.n} GT objects, {int(truth.scored.sum())} scored",
          flush=True)

    network = np.load(os.path.join(args.cmp, "preds", args.pred_name, args.dataset, f"{name}.npy"))
    if network.shape[0] != 3 or network.shape[1] != 8 or network.shape[2:] != cutout["gt"].shape[1:]:
        raise RuntimeError(f"{name}: network {network.shape} does not match GT {cutout['gt'].shape}")
    rows, bin_rows = [], []

    def record(form, setting, voxel_mask, labels, extra=None):
        row, bins = score_arm(truth, voxel_mask, labels)
        base = dict(dataset=args.dataset, cutout=name, fold=fold, arm=args.arm, form=form,
                    **dict(zip(SETTING_COLUMNS, setting)))
        rows.append(dict(base, gt_vox_scored=truth.gt_voxels_scored, **row, **(extra or {})))
        bin_rows.extend(dict(base, **b) for b in bins)

    # ---- control for finding 2: KMD's instancing on VesiclePy's foreground channel
    foreground6 = network[0][GT_SECTIONS].astype(np.float32) / 255.0
    for threshold in GRID_KMD_THRESHOLD:
        labels, n_objects = apply_floor(kmd["pipeline_instance_labels"](foreground6, threshold, 8.0))
        record("kmdinst", (np.nan, np.nan, np.nan, np.nan, np.nan, threshold), foreground6 >= threshold, labels,
               dict(n_floor=n_objects))
    print(f"  kmdinst done ({time.time() - start:.0f}s)", flush=True)

    # ---- control for finding 3: extended watershed grid
    classifier = None
    if args.pred_name == "vpy" and not args.kmdinst_only:
        with h5py.File(os.path.join(args.cmp, "inputs", args.dataset, f"{name}_clahe.h5"), "r") as handle:
            clahe_image = handle["main"][1:-1]
        if clahe_image.shape != network.shape[1:]:
            raise RuntimeError(f"{name}: CLAHE {clahe_image.shape} vs network {network.shape}")
        classifier = VesicleClassifier(args.vesiclepy, n_threads=args.threads)
    grid = [(t1, t3, t4, s) for t1 in GRID_THRES1 for t3 in GRID_THRES3 for t4 in GRID_THRES4
            for s in GRID_SEED_THRES]
    if args.small_grid:
        grid = [(0.9, 0.3, 0.35, 32), (0.7, 0.1, -0.2, 4)]
    if args.kmdinst_only:
        grid, classifier = [], None
    for thres1, thres3, thres4, seed_thres in grid:
        segmentation = bcd_watershed(network, thres1=thres1, thres3=thres3, thres4=thres4, seed_thres=seed_thres,
                                     thres_small=0, remove_small_mode="background").astype(np.int64)
        lookup_dc = None
        if classifier is not None:
            classes = classifier.classify(clahe_image, segmentation)
            lookup_dc = np.zeros(int(segmentation.max()) + 1, dtype=bool)
            for label_id, cls in classes.items():
                lookup_dc[label_id] = cls in DENSE_CORE_CLASSES
        for thres_small in GRID_THRES_SMALL:
            labels6 = remove_small(segmentation, thres_small)[GT_SECTIONS]
            setting = (thres1, thres3, thres4, seed_thres, thres_small, np.nan)
            raw_labels, n_raw = apply_floor(labels6)
            record("raw", setting, raw_labels > 0, raw_labels, dict(n_floor=n_raw))
            if lookup_dc is not None:
                dc_labels, n_dc = apply_floor(np.where(lookup_dc[labels6], labels6, 0))
                record("dc", setting, dc_labels > 0, dc_labels, dict(n_floor=n_dc))
        print(f"  t1 {thres1} t3 {thres3} t4 {thres4} seed {seed_thres}: {int(segmentation.max())} instances "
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
