"""aggregate_vpy.py -- pool per-cutout scores into the zero-shot comparison tables (ROADMAP §766).

Reads <cmp>/results/per_cutout/<dataset>/*.csv (vpy_postproc.py) and writes small tables to
<cmp>/results/summary/:

  pooled_metrics.csv    dataset x arm: n cutouts, n GT voxels, voxel P/R/F1, n GT vesicles,
                        n predicted, per-vesicle P/R/F1 by IoU >= 0.5 and by centroid <= 50 nm
                        (micro: counts summed over cutouts, then the ratio)
  per_cutout.csv        the same per cutout, for the reported arms
  size_bins.csv         detection rate vs GT vesicle diameter, per dataset x arm
  tuned_settings.csv    the VesiclePy setting chosen for each held-out fold
  classifier_counts.csv instances VesiclePy's ves_cls called clear vs dense-core
  ours_kmd_instance_check.csv  KMD's own instance metric on our objects, vs his CV table

Arms: ours (held-out CV, 0.8); vesiclepy_raw / vesiclepy_dc at the DEFAULT setting
(thres3 0.3, thres4 0.35, thres_small 128) and TUNED. Tuning is per test fold k: the setting
with the highest pooled voxel F1 over the cutouts of the OTHER four folds (same dataset and
form), applied to fold k. vesiclepy_dc is the primary zero-shot arm; vesiclepy_raw counts
clear vesicles too and is not a fair comparison.

    python aggregate_vpy.py --cmp CMP
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

DEFAULT = (0.3, 0.35, 128)
SETTING = ["thres3", "thres4", "thres_small"]
# KMD's pooled CV instance table at threshold 0.8 (eval/results/cv_<ds>/pooled_instance.csv)
KMD_POOLED_INSTANCE_08 = {"fafb": (0.8338513704436281, 0.8761009401286491, 10105),
                          "banc": (0.7215518359932529, 0.8361148699443692, 13302)}


def ratio(a, b):
    return np.where(b > 0, a / np.maximum(b, 1), np.nan)


def add_rates(df):
    df = df.copy()
    df["vox_precision"] = ratio(df.vox_tp, df.vox_tp + df.vox_fp)
    df["vox_recall"] = ratio(df.vox_tp, df.vox_tp + df.vox_fn)
    df["iou_precision"] = ratio(df.iou_tp_pred, df.n_pred)
    df["iou_recall"] = ratio(df.iou_tp_gt, df.n_gt)
    df["cen_precision"] = ratio(df.cen_tp_pred, df.n_pred)
    df["cen_recall"] = ratio(df.cen_tp_gt, df.n_gt)
    for k in ("vox", "iou", "cen"):
        p, r = df[f"{k}_precision"], df[f"{k}_recall"]
        df[f"{k}_f1"] = ratio(2 * p * r, p + r)
    return df


def pooled(df, keys):
    counts = ["vox_tp", "vox_fp", "vox_fn", "gt_vox_scored", "n_gt", "n_pred",
              "iou_tp_gt", "iou_tp_pred", "cen_tp_gt", "cen_tp_pred"]
    out = df.groupby(keys)[counts].sum().reset_index()
    out.insert(len(keys), "n_cutouts", df.groupby(keys).size().values)
    return add_rates(out)


def voxel_f1(frame):
    tp, fp, fn = frame.vox_tp.sum(), frame.vox_fp.sum(), frame.vox_fn.sum()
    return 2 * tp / (2 * tp + fp + fn) if tp else 0.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cmp", required=True)
    args = parser.parse_args()
    out_dir = os.path.join(args.cmp, "results", "summary")
    os.makedirs(out_dir, exist_ok=True)

    tables, bins = [], []
    for dataset in ("fafb", "banc"):
        files = sorted(glob.glob(os.path.join(args.cmp, "results", "per_cutout", dataset, "*.csv")))
        score_files = [f for f in files if not f.endswith("_sizebins.csv")]
        if len(score_files) != 46:
            print(f"WARNING: {dataset}: {len(score_files)} per-cutout files, expected 46 -- "
                  "pooled numbers below cover only these", flush=True)
        tables += [pd.read_csv(f) for f in score_files]
        bins += [pd.read_csv(f) for f in files if f.endswith("_sizebins.csv")]
    scores = pd.concat(tables, ignore_index=True)
    sizebins = pd.concat(bins, ignore_index=True)

    selected, tuned_rows = [], []
    ours = scores[scores.arm == "ours"].assign(report_arm="ours")
    selected.append(ours)
    vpy = scores[scores.arm == "vesiclepy"]
    for form in ("raw", "dc"):
        f_rows = vpy[vpy.form == form]
        is_default = np.isclose(f_rows.thres3, DEFAULT[0]) & np.isclose(f_rows.thres4, DEFAULT[1]) \
            & (f_rows.thres_small == DEFAULT[2])
        selected.append(f_rows[is_default].assign(report_arm=f"vesiclepy_{form}_default"))
        for dataset in ("fafb", "banc"):
            d_rows = f_rows[f_rows.dataset == dataset]
            for fold in sorted(d_rows.fold.unique()):
                train = d_rows[d_rows.fold != fold]
                f1_by_setting = train.groupby(SETTING).apply(voxel_f1, include_groups=False)
                best = f1_by_setting.idxmax()
                tuned_rows.append(dict(dataset=dataset, form=form, test_fold=fold,
                                       n_train_cutouts=train.cutout.nunique(),
                                       thres3=best[0], thres4=best[1], thres_small=best[2],
                                       train_voxel_f1=f1_by_setting.max(),
                                       train_voxel_f1_default=f1_by_setting.loc[DEFAULT]))
                test = d_rows[(d_rows.fold == fold) & np.isclose(d_rows.thres3, best[0])
                              & np.isclose(d_rows.thres4, best[1]) & (d_rows.thres_small == best[2])]
                selected.append(test.assign(report_arm=f"vesiclepy_{form}_tuned"))
    chosen = pd.concat(selected, ignore_index=True)

    # each reported arm must cover every cutout exactly once
    for (dataset, arm), group in chosen.groupby(["dataset", "report_arm"]):
        if group.cutout.duplicated().any():
            raise RuntimeError(f"{dataset} {arm}: a cutout appears twice -- selection bug")

    pooled_table = pooled(chosen, ["dataset", "report_arm"])
    pooled_table.to_csv(os.path.join(out_dir, "pooled_metrics.csv"), index=False)
    add_rates(chosen).to_csv(os.path.join(out_dir, "per_cutout.csv"), index=False)
    pd.DataFrame(tuned_rows).to_csv(os.path.join(out_dir, "tuned_settings.csv"), index=False)

    keys = ["dataset", "cutout", "arm", "form"] + SETTING
    bins_chosen = sizebins.merge(chosen[keys + ["report_arm"]].drop_duplicates(), on=keys)
    size_table = bins_chosen.groupby(["dataset", "report_arm", "bin_lo_nm", "bin_hi_nm"])[
        ["n_gt", "det_iou", "det_cen"]].sum().reset_index()
    size_table["rate_iou"] = ratio(size_table.det_iou, size_table.n_gt)
    size_table["rate_cen"] = ratio(size_table.det_cen, size_table.n_gt)
    size_table.to_csv(os.path.join(out_dir, "size_bins.csv"), index=False)

    vdc = chosen[chosen.report_arm.isin(["vesiclepy_dc_default", "vesiclepy_dc_tuned"])]
    cls = vdc.groupby(["dataset", "report_arm"])[
        ["n_inst_8sec", "n_cv", "n_dv", "n_dvh", "n_raw_floor", "n_dc_floor"]].sum().reset_index()
    cls["removed_as_clear_on_gt_sections"] = cls.n_raw_floor - cls.n_dc_floor
    cls["fraction_removed"] = ratio(cls.removed_as_clear_on_gt_sections, cls.n_raw_floor)
    cls.to_csv(os.path.join(out_dir, "classifier_counts.csv"), index=False)

    ours_check = []
    for dataset, group in chosen[chosen.report_arm == "ours"].groupby("dataset"):
        tp, fp, n_gt = group.kmd_inst_tp.sum(), group.kmd_inst_fp.sum(), group.kmd_n_gt.sum()
        n_pred = group.kmd_n_pred.sum()
        recall = tp / n_gt
        # KMD's pool_cv_results.py pools MICRO as detected / n_pred (all floored predictions);
        # his per-zarr prf() uses inst_tp / (inst_tp + inst_fp). Both are written; the pooled
        # table he published uses the first.
        precision_pooled = tp / n_pred
        precision_prf = tp / (tp + fp)
        kp, kr, kn = KMD_POOLED_INSTANCE_08[dataset]
        ours_check.append(dict(dataset=dataset, n_gt=n_gt, kmd_n_gt=kn, n_pred=n_pred,
                               precision_detected_over_npred=precision_pooled,
                               precision_tp_over_tp_fp=precision_prf, kmd_precision=kp,
                               recall=recall, kmd_recall=kr))
    pd.DataFrame(ours_check).to_csv(os.path.join(out_dir, "ours_kmd_instance_check.csv"), index=False)

    show = ["dataset", "report_arm", "n_cutouts", "gt_vox_scored", "vox_precision", "vox_recall",
            "n_gt", "n_pred", "iou_precision", "iou_recall", "cen_precision", "cen_recall"]
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(pooled_table[show].round(3).to_string(index=False))
        print(pd.DataFrame(tuned_rows).to_string(index=False))
        print(cls.to_string(index=False))
        print(pd.DataFrame(ours_check).to_string(index=False))
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    main()
