"""aggregate_controls.py -- pool the review-control scores of the VesiclePy comparison (ROADMAP §766).

Decisions held: (1) VesiclePy is run BOTH zero-shot and fine-tuned; (2) only the painted SOMA
cutouts are scored (46 FAFB + 46 BANC, each by the fold model blind to it). KMD's whole-cell
GT cutouts are never presented as held out.

Reads
  <cmp>/results/per_cutout_controls/{vpy,vpyft}/<ds>/*.csv  vpy_postproc_controls.py
  <cmp>/results/summary/per_cutout.csv                       aggregate_vpy.py (our arm)
  <cmp>/results/per_cutout/<ds>/*.csv, per_cutout_vpyft/...  first-grid rows (reproduction check)
Writes <cmp>/results/summary_controls/:
  controls_pooled_metrics.csv  dataset x report_arm, micro-pooled over the 46 cutouts
  controls_per_fold.csv        the same per CV fold
  controls_tuned_settings.csv  setting chosen for each held-out fold, per arm and tuning target
  controls_size_bins.csv       detection rate vs GT diameter for each reported arm
  controls_oracle.csv          best setting chosen ON ALL 46 cutouts (test-informed upper bound,
                               never a fair arm; shows whether ANY setting reaches our numbers)
  controls_repro_check.csv     rows shared with the first grid, compared count by count

report_arm = <arm>_<form>_<tuning>:
  arm     vesiclepy (zero-shot) | vesiclepy_ft (fine-tuned) | vesiclepy_scratch (trained from scratch)
  form    dc (dense-core filter; zero-shot only) | raw (all watershed instances) |
          kmdinst (KMD's pipeline instancing on VesiclePy's foreground channel; review finding 2)
  tuning  tunedvox (highest pooled voxel F1 on the other four folds, as the first grid) |
          tunedves (highest pooled per-vesicle IoU F1 on the other four folds; finding 4)
The watershed grid here is the extended one (finding 3): thres1, thres3, thres4, seed_thres,
thres_small down to 0.

    python aggregate_controls.py --cmp CMP
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from aggregate_vpy import add_rates, pooled, ratio  # noqa: E402

SETTING = ["thres1", "thres3", "thres4", "seed_thres", "thres_small", "kmd_threshold"]
COUNTS = ["vox_tp", "vox_fp", "vox_fn", "n_gt", "n_pred", "iou_tp_gt", "iou_tp_pred"]


def f1_vox(frame):
    tp, fp, fn = frame.vox_tp.sum(), frame.vox_fp.sum(), frame.vox_fn.sum()
    return 2 * tp / (2 * tp + fp + fn) if tp else 0.0


def f1_ves(frame):
    p = frame.iou_tp_pred.sum() / max(frame.n_pred.sum(), 1)
    r = frame.iou_tp_gt.sum() / max(frame.n_gt.sum(), 1)
    return 2 * p * r / (p + r) if p + r else 0.0


TARGETS = {"tunedvox": f1_vox, "tunedves": f1_ves}


def load_controls(cmp, sub="per_cutout_controls", preds=("vpy", "vpyft")):
    tables, bins = [], []
    for pred in preds:
        for dataset in ("fafb", "banc"):
            files = sorted(glob.glob(os.path.join(cmp, "results", sub, pred, dataset, "*.csv")))
            score_files = [f for f in files if not f.endswith("_sizebins.csv")]
            if len(score_files) != 46:
                print(f"WARNING: {pred} {dataset}: {len(score_files)} control files, expected 46 -- pooled "
                      "numbers cover only these", flush=True)
            tables += [pd.read_csv(f) for f in score_files]
            bins += [pd.read_csv(f) for f in files if f.endswith("_sizebins.csv")]
    scores = pd.concat(tables, ignore_index=True)
    sizebins = pd.concat(bins, ignore_index=True)
    # NaN settings (unused columns of a form) must group and merge: use a sentinel
    for frame in (scores, sizebins):
        frame[SETTING] = frame[SETTING].fillna(-9)
    return scores, sizebins


def setting_mask(frame, best):
    mask = np.ones(len(frame), dtype=bool)
    for column, value in zip(SETTING, best):
        mask &= np.isclose(frame[column].values, value)
    return mask


def select(scores):
    selected, tuned_rows, oracle_rows = [], [], []
    for (arm, form, dataset), rows in scores.groupby(["arm", "form", "dataset"]):
        for target, f1 in TARGETS.items():
            all_f1 = rows.groupby(SETTING).apply(f1, include_groups=False)
            best_all = all_f1.idxmax()
            oracle_rows.append(dict(dataset=dataset, arm=arm, form=form, target=target,
                                    **dict(zip(SETTING, best_all)), f1_all_46=all_f1.max(),
                                    n_settings=len(all_f1)))
            for fold in sorted(rows.fold.unique()):
                train = rows[rows.fold != fold]
                f1_by_setting = train.groupby(SETTING).apply(f1, include_groups=False)
                best = f1_by_setting.idxmax()
                tuned_rows.append(dict(dataset=dataset, arm=arm, form=form, target=target, test_fold=fold,
                                       **dict(zip(SETTING, best)), train_f1=f1_by_setting.max(),
                                       n_settings=len(f1_by_setting)))
                test = rows[(rows.fold == fold).values & setting_mask(rows, best)]
                selected.append(test.assign(report_arm=f"{arm}_{form}_{target}"))
            oracle = rows[setting_mask(rows, best_all)]
            selected.append(oracle.assign(report_arm=f"{arm}_{form}_{target}_ORACLE"))
    return pd.concat(selected, ignore_index=True), pd.DataFrame(tuned_rows), pd.DataFrame(oracle_rows)


def repro_check(cmp, scores):
    """Rows of the extended grid at a first-grid setting must equal the first grid's counts."""
    out = []
    first = []
    for sub, arm in (("per_cutout", "vesiclepy"), ("per_cutout_vpyft", "vesiclepy_ft")):
        for dataset in ("fafb", "banc"):
            for path in glob.glob(os.path.join(cmp, "results", sub, dataset, "*.csv")):
                if not path.endswith("_sizebins.csv"):
                    first.append(pd.read_csv(path).query("arm == @arm"))
    first = pd.concat(first, ignore_index=True)
    first = first.assign(thres1=0.9, seed_thres=32.0, kmd_threshold=-9.0)
    shared = scores[scores.form.isin(["raw", "dc"])].merge(
        first, on=["dataset", "cutout", "arm", "form"] + SETTING, suffixes=("", "_first"))
    for column in COUNTS:
        diff = (shared[column] != shared[f"{column}_first"])
        out.append(dict(column=column, n_rows_compared=len(shared), n_rows_differ=int(diff.sum())))
    return pd.DataFrame(out)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--sub", default="per_cutout_controls",
                        help="per_cutout_controls_kmdinst = the finding-2 fast path (no watershed grid)")
    parser.add_argument("--preds", default="vpy,vpyft",
                        help="comma list of prediction sets (from-scratch arm: vpyscratch)")
    parser.add_argument("--out-name", default=None, help="default summary_<sub minus per_cutout_>")
    args = parser.parse_args()
    out_dir = os.path.join(args.cmp, "results",
                           args.out_name or "summary_" + args.sub.replace("per_cutout_", ""))
    os.makedirs(out_dir, exist_ok=True)

    scores, sizebins = load_controls(args.cmp, args.sub, tuple(args.preds.split(",")))
    chosen, tuned, oracle = select(scores)

    ours = pd.read_csv(os.path.join(args.cmp, "results", "summary", "per_cutout.csv")).query("report_arm == 'ours'")
    both = pd.concat([ours[chosen.columns.intersection(ours.columns)], chosen], ignore_index=True)
    for (dataset, arm), group in both.groupby(["dataset", "report_arm"]):
        if group.cutout.duplicated().any():
            raise RuntimeError(f"{dataset} {arm}: a cutout appears twice -- selection bug")
        if group.cutout.nunique() != 46:
            print(f"WARNING: {dataset} {arm}: {group.cutout.nunique()} cutouts, expected 46", flush=True)
    pooled_table = pooled(both, ["dataset", "report_arm"])
    pooled_table.to_csv(os.path.join(out_dir, "controls_pooled_metrics.csv"), index=False)
    pooled(both, ["dataset", "report_arm", "fold"]).to_csv(os.path.join(out_dir, "controls_per_fold.csv"), index=False)
    tuned.to_csv(os.path.join(out_dir, "controls_tuned_settings.csv"), index=False)
    oracle.to_csv(os.path.join(out_dir, "controls_oracle.csv"), index=False)

    keys = ["dataset", "cutout", "arm", "form"] + SETTING
    bins_chosen = sizebins.merge(chosen[keys + ["report_arm"]].drop_duplicates(), on=keys)
    size_table = bins_chosen.groupby(["dataset", "report_arm", "bin_lo_nm", "bin_hi_nm"])[
        ["n_gt", "det_iou", "det_cen"]].sum().reset_index()
    size_table["rate_iou"] = ratio(size_table.det_iou, size_table.n_gt)
    size_table["rate_cen"] = ratio(size_table.det_cen, size_table.n_gt)
    size_table.to_csv(os.path.join(out_dir, "controls_size_bins.csv"), index=False)

    if not scores.form.isin(["raw", "dc"]).any():
        print("WARNING: no watershed rows (kmdinst fast path) -- reproduction check skipped", flush=True)
        repro = pd.DataFrame(dict(column=COUNTS, n_rows_compared=0, n_rows_differ=0))
    else:
        repro = repro_check(args.cmp, scores)
    repro.to_csv(os.path.join(out_dir, "controls_repro_check.csv"), index=False)
    if scores.form.isin(["raw", "dc"]).any() and (repro.n_rows_compared.min() == 0 or repro.n_rows_differ.max() > 0):
        print("WARNING: the extended grid does NOT reproduce the first grid's counts at shared settings -- "
              "treat the control tables as suspect until explained", flush=True)

    show = ["dataset", "report_arm", "n_cutouts", "vox_precision", "vox_recall", "vox_f1",
            "n_gt", "n_pred", "iou_precision", "iou_recall", "iou_f1"]
    with pd.option_context("display.width", 250, "display.max_columns", 40, "display.max_rows", 200):
        print(pooled_table[show].round(3).to_string(index=False))
        print(tuned.to_string(index=False))
        print(oracle.to_string(index=False))
        print(repro.to_string(index=False))
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    main()
