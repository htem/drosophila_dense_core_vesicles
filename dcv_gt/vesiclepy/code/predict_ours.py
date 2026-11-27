"""predict_ours.py -- save OUR detector's held-out probability maps on the painted soma GT (ROADMAP §766).

KMD's CV scorer (eval/scripts/evaluate_model.py) infers and scores in one pass and keeps only
metrics, so no held-out prediction was ever saved. This re-infers each cutout with the fold
model that never saw it, using KMD's own load_model / predict_slice (lifted verbatim by
kmd_code.py) and exactly the settings of his run_cv_eval.sh: --mode tiled --margin 64
--inner 1024, 2.5D z-context read from the checkpoint with replicate padding at the stack
ends, probabilities rounded to uint8. The saved maps must reproduce his pooled CV voxel
precision/recall before anything else is scored (score_dcv_pr.py --check-kmd).

Output: <out_dir>/<dataset>/<cutout>.npy, uint8 (6, Y, X) = round(255 * probability).

    python predict_ours.py --kmd-repo KD --dataset fafb \
        --manifest KD/train/logs/cv_20261021_032415/manifest.tsv --out-dir CMP/preds/ours [--only NAME]
"""
import argparse
import csv
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmd_code import load_kmd_namespace  # noqa: E402
from vpy_common import cv_test_cutouts, load_cutout  # noqa: E402


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--manifest", required=True, help="KMD's CV manifest.tsv for this dataset")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--only", default=None, help="predict just this cutout (pilot)")
    return parser.parse_args()


def main():
    args = parse_args()
    kmd = load_kmd_namespace(args.kmd_repo)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    if device == "cpu":
        print("WARNING: NO GPU VISIBLE -- predicting on CPU (slow, but numerically the same model)",
              file=sys.stderr, flush=True)
    out_dir = os.path.join(args.out_dir, args.dataset)
    os.makedirs(out_dir, exist_ok=True)

    # fold -> checkpoint directory, from KMD's manifest
    fold_to_checkpoint = {}
    with open(args.manifest) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if not row["status"].startswith("ok"):
                raise RuntimeError(f"fold {row['fold']} has status {row['status']} in {args.manifest}")
            fold_to_checkpoint[int(row["fold"])] = os.path.join(
                args.kmd_repo, "train", row["checkpoint_dir"], "best_model.pt")

    cutouts = cv_test_cutouts(args.kmd_repo, args.dataset)
    if args.only:
        cutouts = [c for c in cutouts if c[1] == args.only]
        if not cutouts:
            raise RuntimeError(f"--only {args.only}: not in any {args.dataset} CV test list")

    loaded_fold, model = None, None
    for fold, name, zarr_path in cutouts:
        if fold != loaded_fold:
            # settings exactly as run_cv_eval.sh passes them to evaluate_model.py
            model_args = SimpleNamespace(
                checkpoint=fold_to_checkpoint[fold], z_context=None, depth=4,
                initial_features=16, device=device, mode="tiled", margin=64, inner=1024)
            model, meta = kmd["load_model"](model_args)
            loaded_fold = fold
            print(f"fold {fold}: {model_args.checkpoint} z_context={model_args.z_context} "
                  f"epoch={meta.get('epoch')}", flush=True)
        start = time.time()
        cutout = load_cutout(zarr_path)
        em = cutout["em"].astype(np.float32) / 255.0
        n_sections = em.shape[0]
        half = model_args.z_context // 2
        prob = np.empty(em.shape, dtype=np.float32)
        for z in range(n_sections):
            if model_args.z_context == 1:
                stack = em[z]
            else:  # replicate-pad at the stack ends, as KMD's evaluate_model.py does
                idx = [min(max(z + d, 0), n_sections - 1) for d in range(-half, half + 1)]
                stack = np.stack([em[i] for i in idx], axis=0)
            prob[z] = kmd["predict_slice"](model, stack, model_args)
        prob_uint8 = np.round(prob * 255.0).astype(np.uint8)
        np.save(os.path.join(out_dir, f"{name}.npy"), prob_uint8)
        print(f"  {name} fold {fold} {prob_uint8.shape} saved ({time.time() - start:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
