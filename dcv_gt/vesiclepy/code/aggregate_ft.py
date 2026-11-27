"""aggregate_ft.py -- pool the fine-tuned VesiclePy scores beside zero-shot and ours (ROADMAP §766).

Decisions held: (1) VesiclePy is run BOTH zero-shot and fine-tuned; (2) only the painted SOMA
cutouts are scored (46 FAFB + 46 BANC; each scored by the fold model blind to it). KMD's
whole-cell GT cutouts are never presented as held out.

Reads
  <cmp>/results/per_cutout_vpyft/<ds>/*.csv   vpy_postproc.py --pred-name vpyft (fine-tuned)
  <cmp>/results/summary/per_cutout.csv         aggregate_vpy.py (ours + zero-shot arms)
  <cmp>/ft/ft/<ds>/f<k>/{split.json,chosen.txt,curves.csv,train_wall_seconds.txt}
Writes <cmp>/results/summary_ft/:
  ft_pooled_metrics.csv   dataset x arm, micro-pooled over cutouts: ours, zero-shot
                          (dense-core default = zero-shot primary, and tuned), fine-tuned
                          raw / dc at default and tuned settings
  ft_per_fold.csv         the same per CV fold, for the per-fold spread
  ft_tuned_settings.csv   the setting chosen for each held-out fold
  ft_size_bins.csv        detection rate vs GT diameter for the fine-tuned arms
  ft_classifier_counts.csv instances ves_cls called clear vs dense-core after fine-tuning
  ft_training.csv         per fold model: n train / validation cutouts, iterations, LR, batch,
                          wall time, chosen checkpoint and its validation loss, first and last
                          training loss

Fine-tuned forms: 'raw' = every instance of the fine-tuned ves_seg (it was trained on DCVs
only, so this is its DCV call: the PRIMARY fine-tuned arm); 'dc' = the same passed through
VesiclePy's released ves_cls dense-core filter (DV/DVH), to show whether the filter still helps.
Tuning rule (identical to aggregate_vpy.py): for held-out fold k, the watershed setting with the
highest pooled voxel F1 over the cutouts of the OTHER four folds -- each of which was predicted
by its own fold model, blind to it -- applied to fold k.

    python aggregate_ft.py --cmp CMP
    from-scratch arm (same tables, prefix scratch_):
    python aggregate_ft.py --cmp CMP --pred-name vpyscratch --arm vesiclepy_scratch --tag scratch \
        --out-name summary_scratch --prefix scratch
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from aggregate_vpy import DEFAULT, SETTING, add_rates, pooled, ratio, voxel_f1  # noqa: E402

FT_ARM = "vesiclepy_ft"
ZERO_SHOT_ARMS = ("ours", "vesiclepy_dc_default", "vesiclepy_dc_tuned", "vesiclepy_raw_default")


def select_ft(scores, FT_ARM=FT_ARM):
    """Default and tuned rows for each trained form; returns (chosen rows, tuned settings)."""
    selected, tuned_rows = [], []
    for form in ("raw", "dc"):
        f_rows = scores[scores.form == form]
        is_default = np.isclose(f_rows.thres3, DEFAULT[0]) & np.isclose(f_rows.thres4, DEFAULT[1]) \
            & (f_rows.thres_small == DEFAULT[2])
        selected.append(f_rows[is_default].assign(report_arm=f"{FT_ARM}_{form}_default"))
        for dataset in sorted(f_rows.dataset.unique()):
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
                selected.append(test.assign(report_arm=f"{FT_ARM}_{form}_tuned"))
    return pd.concat(selected, ignore_index=True), pd.DataFrame(tuned_rows)


def training_table(cmp, tag="ft"):
    rows = []
    for split_path in sorted(glob.glob(os.path.join(cmp, "ft", tag, "*", "f*", "split.json"))):
        run_dir = os.path.dirname(split_path)
        with open(split_path) as handle:
            split = json.load(handle)
        row = dict(dataset=split["dataset"], test_fold=split["test_fold"], n_train_cutouts=len(split["train"]),
                   n_val_cutouts=len(split["val"]), val_cutouts=";".join(split["val"]),
                   iterations=split["iterations"], lr=split["lr"], batch=split["batch"],
                   warmup=split.get("warmup"), init=split.get("init", "released"))
        gpu = os.path.join(run_dir, "gpu.txt")
        row["gpu"] = open(gpu).read().strip() if os.path.exists(gpu) else "Quadro RTX 6000 (from sacct; gpu.txt not written)"
        wall = os.path.join(run_dir, "train_wall_seconds.txt")
        row["train_wall_h"] = round(float(open(wall).read()) / 3600, 2) if os.path.exists(wall) else np.nan
        chosen = os.path.join(run_dir, "chosen.txt")
        row["chosen_checkpoint"] = open(chosen).read().strip() if os.path.exists(chosen) else ""
        curves_path = os.path.join(run_dir, "curves.csv")
        if os.path.exists(curves_path):
            curves = pd.read_csv(curves_path)
            val = curves[curves.tag == "Validation_Loss"].sort_values("step")
            if len(val):
                row["val_loss_first"] = val.value.iloc[0]
                row["val_loss_min"] = val.value.min()
                row["val_loss_last"] = val.value.iloc[-1]
                row["val_loss_min_step"] = int(val.step.iloc[int(np.argmin(val.value.values))]) + 1
            train_tags = [t for t in curves.tag.unique() if t.lower().startswith("loss")]
            if train_tags:
                tl = curves[curves.tag == train_tags[0]].sort_values("step")
                head, tail = tl.value.iloc[:50].mean(), tl.value.iloc[-50:].mean()
                row.update(train_loss_tag=train_tags[0], train_loss_first50=head, train_loss_last50=tail)
        else:
            print(f"WARNING: {run_dir}: no curves.csv -- validation curve missing from ft_training.csv",
                  flush=True)
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--pred-name", default="vpyft", help="preds/<pred-name>, results/per_cutout_<pred-name>")
    parser.add_argument("--arm", default=FT_ARM, help="arm label written by vpy_postproc.py --arm")
    parser.add_argument("--tag", default="ft", help="training runs in <cmp>/ft/<tag>/")
    parser.add_argument("--out-name", default="summary_ft")
    parser.add_argument("--prefix", default="ft", help="output file prefix")
    args = parser.parse_args()
    out_dir = os.path.join(args.cmp, "results", args.out_name)
    os.makedirs(out_dir, exist_ok=True)

    tables, bins = [], []
    for dataset in ("fafb", "banc"):
        files = sorted(glob.glob(os.path.join(args.cmp, "results", f"per_cutout_{args.pred_name}", dataset, "*.csv")))
        score_files = [f for f in files if not f.endswith("_sizebins.csv")]
        if len(score_files) != 46:
            print(f"WARNING: {dataset}: {len(score_files)} fine-tuned per-cutout files, expected 46 -- "
                  "pooled numbers below cover only these", flush=True)
        tables += [pd.read_csv(f) for f in score_files]
        bins += [pd.read_csv(f) for f in files if f.endswith("_sizebins.csv")]
    scores = pd.concat(tables, ignore_index=True)
    if set(scores.arm) != {args.arm}:
        raise RuntimeError(f"unexpected arms in the {args.pred_name} tables: {sorted(set(scores.arm))}")
    chosen, tuned = select_ft(scores, args.arm)

    zero_shot = pd.read_csv(os.path.join(args.cmp, "results", "summary", "per_cutout.csv"))
    zero_shot = zero_shot[zero_shot.report_arm.isin(ZERO_SHOT_ARMS)]
    both = pd.concat([zero_shot[chosen.columns.intersection(zero_shot.columns)], chosen], ignore_index=True)
    for (dataset, arm), group in both.groupby(["dataset", "report_arm"]):
        if group.cutout.duplicated().any():
            raise RuntimeError(f"{dataset} {arm}: a cutout appears twice -- selection bug")
        if group.cutout.nunique() != 46:
            print(f"WARNING: {dataset} {arm}: {group.cutout.nunique()} cutouts, expected 46", flush=True)

    pooled_table = pooled(both, ["dataset", "report_arm"])
    pooled_table.to_csv(os.path.join(out_dir, f"{args.prefix}_pooled_metrics.csv"), index=False)
    per_fold = pooled(both, ["dataset", "report_arm", "fold"])
    per_fold.to_csv(os.path.join(out_dir, f"{args.prefix}_per_fold.csv"), index=False)
    tuned.to_csv(os.path.join(out_dir, f"{args.prefix}_tuned_settings.csv"), index=False)

    sizebins = pd.concat(bins, ignore_index=True)
    keys = ["dataset", "cutout", "arm", "form"] + SETTING
    bins_chosen = sizebins.merge(chosen[keys + ["report_arm"]].drop_duplicates(), on=keys)
    size_table = bins_chosen.groupby(["dataset", "report_arm", "bin_lo_nm", "bin_hi_nm"])[
        ["n_gt", "det_iou", "det_cen"]].sum().reset_index()
    size_table["rate_iou"] = ratio(size_table.det_iou, size_table.n_gt)
    size_table["rate_cen"] = ratio(size_table.det_cen, size_table.n_gt)
    size_table.to_csv(os.path.join(out_dir, f"{args.prefix}_size_bins.csv"), index=False)

    cls = chosen[chosen.form == "dc"].groupby(["dataset", "report_arm"])[
        ["n_inst_8sec", "n_cv", "n_dv", "n_dvh", "n_raw_floor", "n_dc_floor"]].sum().reset_index()
    cls["removed_as_clear_on_gt_sections"] = cls.n_raw_floor - cls.n_dc_floor
    cls["fraction_removed"] = ratio(cls.removed_as_clear_on_gt_sections, cls.n_raw_floor)
    cls.to_csv(os.path.join(out_dir, f"{args.prefix}_classifier_counts.csv"), index=False)

    training = training_table(args.cmp, args.tag)
    training.to_csv(os.path.join(out_dir, f"{args.prefix}_training.csv"), index=False)

    show = ["dataset", "report_arm", "n_cutouts", "vox_precision", "vox_recall", "vox_f1",
            "n_gt", "n_pred", "iou_precision", "iou_recall", "cen_precision", "cen_recall"]
    spread = per_fold.groupby(["dataset", "report_arm"]).agg(
        vox_p_min=("vox_precision", "min"), vox_p_max=("vox_precision", "max"),
        vox_r_min=("vox_recall", "min"), vox_r_max=("vox_recall", "max"),
        iou_r_min=("iou_recall", "min"), iou_r_max=("iou_recall", "max")).reset_index()
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(pooled_table[show].round(3).to_string(index=False))
        print(spread.round(3).to_string(index=False))
        print(tuned.to_string(index=False))
        print(cls.to_string(index=False))
        print(training.round(4).to_string(index=False))
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    main()
