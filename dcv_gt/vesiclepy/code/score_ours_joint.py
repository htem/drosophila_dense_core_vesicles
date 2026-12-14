"""score_ours_joint.py -- score the joint detector's held-out maps with the comparison's scorer, and pool them.

Per cutout (one job per dataset), with the functions every other arm uses (score_dcv_pr.py):
  joint  : preds/ours_joint (prepare_joint_preds.py) at the production threshold of the dataset
           (FAFB 0.4, BANC 0.6). Voxel mask = prob >= threshold (uint8-quantised, as KMD scores);
           objects = KMD's deployed 2D watershed + 3D stitching at that threshold on the 8 nm grid
           (dcvdetect's postprocess parameters for this model are the same), then the 50 nm floor.
           KMD's own instance metric (overlap 0.25, roi 'clip') is computed on the same objects.
  per-dataset U-Nets : preds/ours at 0.8, re-scored here as a check that this run reproduces the
           per-dataset rows already in the tables exactly.
CV-record check: the joint voxel counts and KMD instance counts of every cutout are compared with the
score the cross-validation recorded for the same map (<benchmark>/joint_nnunet2d/<ds>/f<k>/<cutout>
.score.json), which dcvdetect's regression test also uses (dcvsoma51 at 0.4: 205848 / 54563 / 17388).

    python score_ours_joint.py --kmd-repo KD --cmp CMP --benchmark NEXT/benchmark --dataset fafb
    python score_ours_joint.py --cmp CMP --aggregate
"""
import argparse
import csv
import glob
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

JOINT_THRESHOLD = {"fafb": 0.4, "banc": 0.6}     # dcvdetect models.json, joint_fafb_banc_v1 per_dataset
V2_THRESHOLD = 0.8
CANDIDATE = "joint_nnunet2d"


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)


def score_dataset(args):
    import json

    from kmd_code import load_kmd_namespace
    from score_dcv_pr import GroundTruth, apply_floor, our_voxel_mask, score_arm
    from vpy_common import cv_test_cutouts, load_cutout

    kmd = load_kmd_namespace(args.kmd_repo)
    out_dir = os.path.join(args.cmp, "results", "per_cutout_ours_joint", args.dataset)
    os.makedirs(out_dir, exist_ok=True)
    threshold = JOINT_THRESHOLD[args.dataset]
    for fold, name, zarr_path in cv_test_cutouts(args.kmd_repo, args.dataset):
        out_csv = os.path.join(out_dir, f"{name}.csv")
        if os.path.exists(out_csv):                       # resumable
            print(f"{name}: done already", flush=True)
            continue
        start = time.time()
        cutout = load_cutout(zarr_path)
        gt_labels = kmd["pipeline_instance_labels"](cutout["gt"].astype(np.float32), 0.5, 8.0)
        truth = GroundTruth(cutout["gt"], cutout["roi"], gt_labels, args.dataset)
        rows, bin_rows = [], []
        for arm, pred_name, t in (("ours_joint", "ours_joint", threshold), ("ours", "ours", V2_THRESHOLD)):
            prob = np.load(os.path.join(args.cmp, "preds", pred_name, args.dataset, f"{name}.npy"))
            if prob.shape != cutout["gt"].shape:
                raise RuntimeError(f"{name}: {pred_name} map {prob.shape} != GT {cutout['gt'].shape}")
            prob_float = prob.astype(np.float32) / 255.0
            raw_labels = kmd["pipeline_instance_labels"](prob_float, t, 8.0)
            labels, _ = apply_floor(raw_labels)
            voxel_mask = our_voxel_mask(prob, t)
            row, bins = score_arm(truth, voxel_mask, labels)
            kmd_inst = kmd["instance_metrics"](cutout["gt"], prob_float >= t, cutout["roi"], 0.25, 0, 6.25,
                                               pred_lab=raw_labels, gt_lab=gt_labels, roi_mode="clip")
            base = dict(dataset=args.dataset, cutout=name, fold=fold, arm=arm, form="dcv",
                        thres3=t, thres4=np.nan, thres_small=np.nan)
            rows.append(dict(base, gt_vox_scored=truth.gt_voxels_scored, **row,
                             kmd_inst_tp=kmd_inst["inst_tp"], kmd_inst_fp=kmd_inst["inst_fp"],
                             kmd_n_gt=kmd_inst["n_gt"], kmd_n_pred=kmd_inst["n_pred"]))
            bin_rows.extend(dict(base, **b) for b in bins)
        # the score the cross-validation recorded for the same joint map
        with open(os.path.join(args.benchmark, CANDIDATE, args.dataset, f"f{fold}", f"{name}.score.json")) as h:
            record = json.load(h)
        i = [round(x, 4) for x in record["thresholds"]].index(threshold)
        rows[0].update(cv_vox_tp=record["voxel"]["tp"][i], cv_vox_fp=record["voxel"]["fp"][i],
                       cv_vox_fn=record["voxel"]["fn"][i], cv_n_gt=record["object"]["n_gt"][i],
                       cv_n_pred=record["object"]["n_pred"][i], cv_inst_tp=record["object"]["inst_tp"][i],
                       cv_inst_fp=record["object"]["inst_fp"][i])
        # the per-dataset row must equal the one already in the tables
        old = [r for r in csv.DictReader(open(os.path.join(args.cmp, "results", "per_cutout", args.dataset,
                                                           f"{name}.csv"))) if r["arm"] == "ours"]
        keys = ("vox_tp", "vox_fp", "vox_fn", "n_gt", "n_pred", "iou_tp_gt", "iou_tp_pred", "cen_tp_gt",
                "cen_tp_pred")
        same = len(old) == 1 and all(int(float(old[0][k])) == rows[1][k] for k in keys)
        rows[1]["reproduces_table_row"] = same
        if not same:
            print(f"WARNING: {name}: per-dataset re-score differs from the table row", flush=True)
        write_csv(os.path.join(out_dir, f"{name}_sizebins.csv"), bin_rows)
        write_csv(out_csv, rows)
        j = rows[0]
        print(f"{name} f{fold}: joint@{threshold} vox {j['vox_tp']}/{j['vox_fp']}/{j['vox_fn']} "
              f"(CV record {j['cv_vox_tp']}/{j['cv_vox_fp']}/{j['cv_vox_fn']}); per-dataset row "
              f"{'reproduced' if same else 'DIFFERS'} ({time.time() - start:.0f}s)", flush=True)


def aggregate(args):
    import pandas as pd

    from aggregate_vpy import add_rates, pooled, ratio

    out_dir = os.path.join(args.cmp, "results", "summary_joint")
    os.makedirs(out_dir, exist_ok=True)
    scores, bins = [], []
    for dataset in ("fafb", "banc"):
        files = sorted(glob.glob(os.path.join(args.cmp, "results", "per_cutout_ours_joint", dataset, "*.csv")))
        score_files = [f for f in files if not f.endswith("_sizebins.csv")]
        if len(score_files) != 46:
            raise SystemExit(f"{dataset}: {len(score_files)} per-cutout files, expected 46")
        scores += [pd.read_csv(f) for f in score_files]
        bins += [pd.read_csv(f) for f in files if f.endswith("_sizebins.csv")]
    scores = pd.concat(scores, ignore_index=True)
    sizebins = pd.concat(bins, ignore_index=True)
    scores = scores.rename(columns={"thres3": "threshold"})
    scores["report_arm"] = scores.arm.map({"ours_joint": "ours_joint", "ours": "ours_per_dataset"})

    pooled(scores, ["dataset", "report_arm", "threshold"]).to_csv(
        os.path.join(out_dir, "joint_pooled_metrics.csv"), index=False)
    pooled(scores, ["dataset", "report_arm", "fold"]).to_csv(
        os.path.join(out_dir, "joint_per_fold.csv"), index=False)
    add_rates(scores).to_csv(os.path.join(out_dir, "joint_per_cutout.csv"), index=False)

    sizebins["report_arm"] = sizebins.arm.map({"ours_joint": "ours_joint", "ours": "ours_per_dataset"})
    size_table = sizebins.groupby(["dataset", "report_arm", "bin_lo_nm", "bin_hi_nm"])[
        ["n_gt", "det_iou", "det_cen"]].sum().reset_index()
    size_table["rate_iou"] = ratio(size_table.det_iou, size_table.n_gt)
    size_table["rate_cen"] = ratio(size_table.det_cen, size_table.n_gt)
    size_table.to_csv(os.path.join(out_dir, "joint_size_bins.csv"), index=False)

    # checks: the joint counts against the cross-validation record; KMD's instance metric
    joint = scores[scores.arm == "ours_joint"]
    check = []
    for dataset, group in joint.groupby("dataset"):
        sums = group[["vox_tp", "vox_fp", "vox_fn", "cv_vox_tp", "cv_vox_fp", "cv_vox_fn", "kmd_inst_tp",
                      "kmd_inst_fp", "kmd_n_gt", "kmd_n_pred", "cv_inst_tp", "cv_inst_fp", "cv_n_gt",
                      "cv_n_pred"]].sum()
        n_cut_vox_equal = int(((group.vox_tp == group.cv_vox_tp) & (group.vox_fp == group.cv_vox_fp)
                               & (group.vox_fn == group.cv_vox_fn)).sum())
        check.append(dict(dataset=dataset, threshold=group.threshold.iloc[0], n_cutouts=len(group),
                          n_cutouts_voxel_counts_equal_cv_record=n_cut_vox_equal,
                          **{k: int(v) for k, v in sums.items()},
                          kmd_object_precision=sums.kmd_inst_tp / sums.kmd_n_pred,
                          kmd_object_recall=sums.kmd_inst_tp / sums.kmd_n_gt,
                          cv_object_precision=sums.cv_inst_tp / sums.cv_n_pred,
                          cv_object_recall=sums.cv_inst_tp / sums.cv_n_gt))
    pd.DataFrame(check).to_csv(os.path.join(out_dir, "joint_cv_record_check.csv"), index=False)
    per_dataset = scores[scores.arm == "ours"]
    print(f"per-dataset rows reproduced: {int(per_dataset.reproduces_table_row.sum())} of {len(per_dataset)}")
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        table = pd.read_csv(os.path.join(out_dir, "joint_pooled_metrics.csv"))
        print(table[["dataset", "report_arm", "threshold", "vox_precision", "vox_recall", "vox_f1",
                     "iou_precision", "iou_recall", "cen_precision", "cen_recall", "n_gt", "n_pred"]]
              .round(4).to_string(index=False))
        print(pd.DataFrame(check).round(4).T.to_string())
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo")
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--benchmark")
    parser.add_argument("--dataset", choices=["fafb", "banc"])
    parser.add_argument("--aggregate", action="store_true")
    cli = parser.parse_args()
    if cli.aggregate:
        aggregate(cli)
    else:
        score_dataset(cli)
