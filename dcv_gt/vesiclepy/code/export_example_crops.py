"""export_example_crops.py -- small EM / GT / ours / VesiclePy crops for the comparison page (ROADMAP §766).

For one painted soma cutout, picks the painted section with most ground-truth voxels inside the
scored region, and a WINDOW_PX square window centred on the densest ground-truth patch of that
section (same rule as render_overlay.py). Writes one row per pixel of that window:

  em          raw EM, uint8 (what our detector sees; VesiclePy was given the CLAHE version)
  gt          KMD's painted DCV mask (dcv_annot > 127)
  roi         scored region (cell mask, 64 px border excluded)
  ours        our held-out fold model, probability >= 0.8 (the deployed threshold)
  vpy_zs      VesiclePy zero-shot, default watershed (0.3, 0.35, 128), instances its own
              classifier calls dense-core (DV or DVH)  -- the zero-shot primary arm
  vpy_ft      VesiclePy fine-tuned on the held-out fold's training cutouts, all instances,
              watershed setting tuned on the training folds (ft_tuned_settings.csv, form raw)
              -- the fine-tuned arm with VesiclePy's own watershed
  vpy_ft_kmd  the same fine-tuned network, objects from KMD's instancing of its foreground
              channel at the threshold tuned on the training folds (summary_controls_kmdinst/
              controls_tuned_settings.csv, form kmdinst, target tunedvox), 50 nm floor
              -- the fine-tuned PRIMARY arm since the 2026-11-20 review

Decisions held for this comparison: VesiclePy is run BOTH zero-shot and fine-tuned; only the
painted SOMA cutouts are scored; KMD's whole-cell cutouts are never presented as held out.
The cutouts are 8 nm in xy (FAFB was cut from the 8 nm mip, whose 4 nm mip is empty; BANC is the
4 nm EM decimated 2x), so the crop is on the exact grid that was painted and scored.

    python export_example_crops.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb \
        --only dcvsoma51 --out CSV.gz
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_classify import DENSE_CORE_CLASSES, VesicleClassifier  # noqa: E402
from kmd_code import load_kmd_namespace  # noqa: E402
from score_dcv_pr import apply_floor  # noqa: E402
from vpy_common import OUR_THRESHOLD, cv_test_cutouts, load_cutout  # noqa: E402
from vpy_postproc import DEFAULT_SETTING, remove_small  # noqa: E402

WINDOW_PX = 200   # 1.6 um at 8 nm


def watershed_labels(network, setting):
    """VesiclePy's bcd_watershed + small-instance removal, as in vpy_postproc.py."""
    from connectomics.utils.process import bcd_watershed
    segmentation = bcd_watershed(network, thres3=setting[0], thres4=setting[1], thres_small=0)
    return remove_small(segmentation.astype(np.int64), int(setting[2]))


def main():
    parser = argparse.ArgumentParser()
    for name in ("--kmd-repo", "--vesiclepy", "--cmp", "--dataset", "--only", "--out"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()

    matches = [c for c in cv_test_cutouts(args.kmd_repo, args.dataset) if c[1] == args.only]
    if len(matches) != 1:
        raise RuntimeError(f"{args.only}: found {len(matches)} times in the {args.dataset} CV test lists")
    fold, name, zarr_path = matches[0]
    cutout = load_cutout(zarr_path)

    # the fine-tuned arm's watershed setting for this fold (tuned on that fold's training cutouts)
    tuned = pd.read_csv(os.path.join(args.cmp, "results", "summary_ft", "ft_tuned_settings.csv"))
    tuned = tuned[(tuned.dataset == args.dataset) & (tuned.form == "raw") & (tuned.test_fold == fold)]
    if len(tuned) != 1:
        raise RuntimeError(f"{args.dataset} fold {fold}: expected one tuned raw setting, found {len(tuned)}")
    ft_setting = tuple(tuned[["thres3", "thres4", "thres_small"]].iloc[0])
    kmd_tuned = pd.read_csv(os.path.join(args.cmp, "results", "summary_controls_kmdinst", "controls_tuned_settings.csv"))
    kmd_tuned = kmd_tuned[(kmd_tuned.dataset == args.dataset) & (kmd_tuned.arm == "vesiclepy_ft")
                          & (kmd_tuned.form == "kmdinst") & (kmd_tuned.target == "tunedvox")
                          & (kmd_tuned.test_fold == fold)]
    if len(kmd_tuned) != 1:
        raise RuntimeError(f"{args.dataset} fold {fold}: expected one tuned kmdinst threshold, found {len(kmd_tuned)}")
    kmd_threshold = float(kmd_tuned.kmd_threshold.iloc[0])

    prob = np.load(os.path.join(args.cmp, "preds", "ours", args.dataset, f"{name}.npy"))
    network_zs = np.load(os.path.join(args.cmp, "preds", "vpy", args.dataset, f"{name}.npy"))
    network_ft = np.load(os.path.join(args.cmp, "preds", "vpyft", args.dataset, f"{name}.npy"))
    import h5py
    with h5py.File(os.path.join(args.cmp, "inputs", args.dataset, f"{name}_clahe.h5"), "r") as handle:
        clahe = handle["main"][:]           # 8 sections: one context section each side

    # network outputs cover the 8 sections of em_zctx; ground-truth section z is index z + 1
    if network_zs.shape[-3] != cutout["gt"].shape[0] + 2 or network_ft.shape[-3] != cutout["gt"].shape[0] + 2:
        raise RuntimeError(f"{name}: network outputs are not 8 sections deep "
                           f"({network_zs.shape}, {network_ft.shape})")
    if prob.shape != cutout["gt"].shape:
        raise RuntimeError(f"{name}: our probability map {prob.shape} != ground truth {cutout['gt'].shape}")

    labels_zs = watershed_labels(network_zs, DEFAULT_SETTING)
    classes = VesicleClassifier(args.vesiclepy).classify(clahe, labels_zs)
    is_dense_core = np.zeros(int(labels_zs.max()) + 1, dtype=bool)
    for label_id, cls in classes.items():
        is_dense_core[label_id] = cls in DENSE_CORE_CLASSES
    labels_ft = watershed_labels(network_ft, ft_setting)
    kmd = load_kmd_namespace(args.kmd_repo)
    foreground6 = network_ft[0][1:-1].astype(np.float32) / 255.0      # the 6 painted sections
    labels_ft_kmd, _ = apply_floor(kmd["pipeline_instance_labels"](foreground6, kmd_threshold, 8.0))

    gt = cutout["gt"] & cutout["roi"]
    z = int(np.argmax(gt.sum(axis=(1, 2))))
    cumulative = np.cumsum(np.cumsum(gt[z].astype(np.int32), 0), 1)
    h = WINDOW_PX
    sums = cumulative[h:, h:] - cumulative[:-h, h:] - cumulative[h:, :-h] + cumulative[:-h, :-h]
    y0, x0 = np.unravel_index(np.argmax(sums), sums.shape)
    win = (slice(y0, y0 + h), slice(x0, x0 + h))

    # probability maps are saved as uint8 (0-255) or float (0-1): threshold accordingly
    prob_z = prob[z][win]
    our_cut = OUR_THRESHOLD * 255 if prob.dtype == np.uint8 else OUR_THRESHOLD
    lab_zs = labels_zs[z + 1][win]
    yy, xx = np.mgrid[0:h, 0:h]
    table = pd.DataFrame(dict(
        dataset=args.dataset, cutout=name, fold=fold, section=z, y0=int(y0), x0=int(x0),
        ft_thres3=ft_setting[0], ft_thres4=ft_setting[1], ft_thres_small=int(ft_setting[2]),
        ft_kmd_threshold=kmd_threshold,
        y=yy.ravel(), x=xx.ravel(),
        em=cutout["em"][z][win].ravel(),
        gt=cutout["gt"][z][win].ravel().astype(np.uint8),
        roi=cutout["roi"][z][win].ravel().astype(np.uint8),
        ours=(prob_z >= our_cut).ravel().astype(np.uint8),
        vpy_zs=((lab_zs > 0) & is_dense_core[lab_zs]).ravel().astype(np.uint8),
        vpy_ft=(labels_ft[z + 1][win] > 0).ravel().astype(np.uint8),
        vpy_ft_kmd=(labels_ft_kmd[z][win] > 0).ravel().astype(np.uint8),
    ))
    table.to_csv(args.out, index=False, compression="gzip")
    print(f"wrote {args.out}: {name} fold {fold} section {z} window y{y0} x{x0} ({h} px); "
          f"ft setting {ft_setting}; pixels gt {table['gt'].sum()} ours {table['ours'].sum()} "
          f"vpy_zs {table['vpy_zs'].sum()} vpy_ft {table['vpy_ft'].sum()} vpy_ft_kmd {table['vpy_ft_kmd'].sum()} "
          f"(kmd threshold {kmd_threshold}); roi share {table['roi'].mean():.2f}")


if __name__ == "__main__":
    main()
