"""
score_shl55_patches.py

Per-class call rates of a DCV checkpoint on VesiclePy's human-labelled SHL55 vesicles
(2,768 patches of 5 x 31 x 31 voxels at 30 x 8 x 8 nm; CV 652, DV 2,156, DVH 34).

Each patch is predicted alone, section by section, exactly as evaluate_model.py predicts a
zarr (its load_model and predict_slice, --mode tiled --margin 64 --inner 1024, 3-section
z context with replicated edges, uint8 quantisation), so the only context is the 248 nm
patch plus reflection. A vesicle is CALLED a DCV when >= --inst-overlap (0.25, the
evaluate_model rule for a detected GT vesicle) of its mask voxels are >= threshold.
Reported per class: n, called, rate. Rate for CV = the clear-vesicle false-positive rate;
for DV and DVH = recall.

Adaptation: the patches have no room for a 64 px score margin or for instance segmentation,
so this is a per-vesicle coverage test, not evaluate_model's instance metric.
external/vesiclepy/README.md reports how much the missing context moves the calls (7-13
vesicles scored as patches vs in the full volume).

Usage (from eval/):
    python external/vesiclepy/score_shl55_patches.py --checkpoint ck.pt --tag fafb_v2
"""

import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "scripts"))
import evaluate_model as em_eval  # noqa: E402

CLASSES = {1: "CV", 2: "DV", 3: "DVH"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--data", default=os.path.join(HERE, "data", "shl55_patches.npz"))
    ap.add_argument("--out-dir", default="results/vesiclepy")
    ap.add_argument("--thresholds", type=float, nargs="+", default=[0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
    ap.add_argument("--inst-overlap", type=float, default=0.25)
    ap.add_argument("--device", default="cpu")
    a = ap.parse_args()

    args = argparse.Namespace(checkpoint=a.checkpoint, device=a.device, z_context=None, depth=4,
                              initial_features=16, mode="tiled", margin=64, inner=1024)
    model, meta = em_eval.load_model(args)
    d = np.load(a.data)
    im, mk, lab = d["im"], d["mask"] > 0, d["label"]
    r = args.z_context // 2
    cov = {t: np.zeros(len(im)) for t in a.thresholds}
    prob_mean = np.zeros(len(im))
    for i in range(len(im)):
        vol = im[i].astype(np.float32) / 255.0
        nz = vol.shape[0]
        prob = np.empty(vol.shape, np.float32)
        for z in range(nz):
            idx = [min(max(z + k, 0), nz - 1) for k in range(-r, r + 1)]
            prob[z] = em_eval.predict_slice(model, np.stack([vol[j] for j in idx]), args)
        prob = np.round(prob * 255.0) / 255.0  # --quantize-uint8
        m = mk[i]
        n = max(int(m.sum()), 1)
        prob_mean[i] = prob[m].mean() if m.any() else np.nan
        for t in a.thresholds:
            cov[t][i] = ((prob >= t) & m).sum() / n
    os.makedirs(a.out_dir, exist_ok=True)
    rows = []
    for t in a.thresholds:
        called = cov[t] >= a.inst_overlap
        for c, name in CLASSES.items():
            sel = lab == c
            rows.append(dict(tag=a.tag, threshold=t, cls=name, n=int(sel.sum()), called_dcv=int(called[sel].sum()),
                             rate=float(called[sel].mean())))
    path = os.path.join(a.out_dir, f"{a.tag}_vesiclepy_shl55_rates.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(os.path.join(a.out_dir, f"{a.tag}_vesiclepy_shl55_per_patch.npz"), label=lab,
                        prob_mean=prob_mean, **{f"cov_{t:g}": cov[t] for t in a.thresholds})
    for row in rows:
        if row["threshold"] == 0.8:
            print(row)
    print("wrote", path)


if __name__ == "__main__":
    main()
