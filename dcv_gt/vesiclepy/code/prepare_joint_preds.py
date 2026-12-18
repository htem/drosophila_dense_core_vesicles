"""prepare_joint_preds.py -- collect the joint detector's held-out maps for the comparison and check their folds.

The joint detector (dcvdetect model joint_fafb_banc_v1) is an nnU-Net 2D trained on the FAFB and the
BANC ground truth together. Its accuracy comes from five cross-validation fold models
(Dataset503_DCVjoint, fold_0..fold_4). Fold k predicted the fold-k test cutouts of both datasets with
nnU-Net's own predictor; the probabilities were rounded to uint8 per section and stacked per cutout
(v3/adapters/nnunet_v2.py `import`, in the lab's internal detection repository) under
  <benchmark>/joint_nnunet2d/<dataset>/f<k>/<cutout>.npz   (key 'prob', uint8 (6, Y, X)).

This script copies those maps to <cmp>/preds/ours_joint/<dataset>/<cutout>.npy, the layout and format
of the per-dataset arm (preds/ours), after checking for every cutout that:
  1. it is in KMD's fold-k test list, and the map came from fold k (predict_meta.json);
  2. none of its sections is a training or validation case of the joint fold-k model
     (splits_final.json of Dataset503_DCVjoint);
  3. the map has the shape of the cutout's 6 painted sections;
and, for one cutout (dcvsoma51), that the stacked map equals nnU-Net's saved per-section
probabilities rounded to uint8. It stops on any failure and writes <cmp>/results/joint_fold_check.csv.

    python prepare_joint_preds.py --kmd-repo KD --cmp CMP --benchmark NEXT/benchmark \
        --nnunet-root NEXT/nnunet
"""
import argparse
import csv
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_common import DATASETS, cv_test_cutouts, load_cutout  # noqa: E402

CANDIDATE = "joint_nnunet2d"
NNUNET_DATASET = "Dataset503_DCVjoint"
CASE_SECTION = re.compile(r"_z\d{3}$")


def atomic_save(path, array):
    tmp = path + ".tmp.npy"
    np.save(tmp, array)
    os.replace(tmp, path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--benchmark", required=True)
    parser.add_argument("--nnunet-root", required=True)
    args = parser.parse_args()

    with open(os.path.join(args.nnunet_root, "preprocessed", NNUNET_DATASET, "splits_final.json")) as handle:
        splits = json.load(handle)
    seen_by_fold = [{CASE_SECTION.sub("", case) for case in split["train"] + split["val"]}
                    for split in splits]

    rows = []
    for dataset in DATASETS:
        out_dir = os.path.join(args.cmp, "preds", "ours_joint", dataset)
        os.makedirs(out_dir, exist_ok=True)
        cutouts = cv_test_cutouts(args.kmd_repo, dataset)
        for fold, name, zarr_path in cutouts:
            fold_dir = os.path.join(args.benchmark, CANDIDATE, dataset, f"f{fold}")
            with open(os.path.join(fold_dir, "predict_meta.json")) as handle:
                meta = json.load(handle)
            if meta["fold"] != fold or meta["dataset"] != dataset \
                    or not meta["nnunet_pred"].rstrip("/").endswith(f"{dataset}/f{fold}"):
                raise SystemExit(f"{name}: map in {fold_dir} is not from fold {fold} ({meta})")
            if name in seen_by_fold[fold]:
                raise SystemExit(f"{name}: a section is a training or validation case of joint fold {fold}")
            seen_elsewhere = [k for k in range(len(seen_by_fold)) if k != fold and name in seen_by_fold[k]]
            prob = np.load(os.path.join(fold_dir, f"{name}.npz"))["prob"]
            cutout = load_cutout(zarr_path)
            if prob.dtype != np.uint8 or prob.shape != cutout["gt"].shape:
                raise SystemExit(f"{name}: map {prob.dtype} {prob.shape} vs GT {cutout['gt'].shape}")
            if name == "dcvsoma51":
                sections = [np.load(os.path.join(meta["nnunet_pred"], f"{name}_z{z:03d}.npz"))["probabilities"]
                            for z in range(prob.shape[0])]
                direct = np.round(np.stack([s[1].reshape(s.shape[-2:]) for s in sections]) * 255.0)
                if not np.array_equal(direct.astype(np.uint8), prob):
                    raise SystemExit(f"{name}: stacked map differs from nnU-Net's saved probabilities")
                print(f"{name}: stacked map equals nnU-Net's per-section probabilities", flush=True)
            atomic_save(os.path.join(out_dir, f"{name}.npy"), prob)
            rows.append(dict(dataset=dataset, cutout=name, kmd_test_fold=fold, map_fold=meta["fold"],
                             in_joint_fold_train_or_val=False,
                             training_case_in_folds=";".join(map(str, seen_elsewhere)),
                             n_sections=prob.shape[0], height=prob.shape[1], width=prob.shape[2]))
            print(f"{dataset} f{fold} {name}: ok, training data of folds {seen_elsewhere}", flush=True)
        if len([r for r in rows if r["dataset"] == dataset]) != 46:
            raise SystemExit(f"{dataset}: {len(rows)} cutouts, expected 46")

    out_csv = os.path.join(args.cmp, "results", "joint_fold_check.csv")
    with open(out_csv, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out_csv} ({len(rows)} cutouts)")


if __name__ == "__main__":
    main()
