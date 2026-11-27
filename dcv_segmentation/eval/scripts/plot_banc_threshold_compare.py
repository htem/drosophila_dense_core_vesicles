"""
plot_banc_threshold_compare.py

What 0.5 vs 0.8 actually does to BANC instance segmentation, shown on the densest cutouts
where merging and splitting are most visible.

The sweep said 0.8: syn size fidelity is exact (ratio 1.000) from 0.5 to 0.8 and breaks at
0.9, instance F1 peaks at 0.8 in both domains, and 0.8 matches what FAFB uses so a
cross-dataset count comparison is not confounded by different operating points. This
figure is the eyeball check on that -- in dense tissue a threshold that is too low merges
neighbouring vesicles into blobs and a threshold that is too high erodes them.

Instancing is the deployed pipeline: 16 nm grid (stride 2), nm-scaled watershed seeding,
3D IoU stitch. GT is instanced the SAME way, so a GT-vs-prediction difference is
detection, not post-processing.

  python plot_banc_threshold_compare.py
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import zarr
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate_model as em_mod

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures", "soma")
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"
STRIDE = 2
GRID_NM = 8.0 * STRIDE
CROP = 320           # 8 nm px shown, centred on the densest GT patch
THRS = (0.5, 0.8)

CUTOUTS = [
    ("bancdcvsoma000", f"{ROOT}/groundtruth/banc/soma_gt_zarr/bancsoma/bancdcvsoma000.zarr"),
    ("bancdcvsyn003", f"{ROOT}/groundtruth/banc/syn_gt_zarr/bancdcvsyn003.zarr"),
]


def colorize(lab, img):
    rgb = np.dstack([img] * 3).astype(np.float32)
    if rgb.max() > 1.5:
        rgb /= 255.0
    n = int(lab.max())
    if n:
        rng = np.random.default_rng(0)
        lut = rng.uniform(0.25, 1.0, size=(n + 1, 3))
        lut[0] = 0
        m = lab > 0
        rgb[m] = 0.4 * rgb[m] + 0.6 * lut[lab[m]]
    return np.clip(rgb, 0, 1)


def densest_crop(gt, z, c):
    from scipy.ndimage import uniform_filter
    g = gt[z].astype(np.float32)
    if g.any():
        dens = uniform_filter(g, size=min(c, min(g.shape)), mode="constant")
        cy, cx = np.unravel_index(int(np.argmax(dens)), dens.shape)
    else:
        cy, cx = g.shape[0] // 2, g.shape[1] // 2
    y0 = int(np.clip(cy - c // 2, 0, max(0, gt.shape[1] - c)))
    x0 = int(np.clip(cx - c // 2, 0, max(0, gt.shape[2] - c)))
    return y0, x0


def main():
    ck = None
    import yaml
    cfg = yaml.safe_load(open(f"{ROOT}/inference/configs/banc_cns_v6.yaml"))
    ck = cfg["model"]["checkpoint"].lstrip(":")
    margs = SimpleNamespace(checkpoint=ck, device="cuda" if torch.cuda.is_available() else "cpu",
                            z_context=None, depth=4, initial_features=16,
                            mode="tiled", inner=1024, margin=64)
    model, meta = em_mod.load_model(margs)
    print(f"model epoch {meta.get('epoch')}  z_context {margs.z_context}")

    ncol = 2 + len(THRS)
    fig, axes = plt.subplots(len(CUTOUTS), ncol, figsize=(3.1 * ncol, 3.75 * len(CUTOUTS)),
                             squeeze=False)
    summary = []
    for r, (name, path) in enumerate(CUTOUTS):
        v = zarr.open(path, mode="r")["volumes"]
        em = np.asarray(v["em"][:], dtype=np.float32) / 255.0
        gt = np.asarray(v["dcv_annot"][:])
        gt = gt > (127 if gt.max() > 1 else 0)
        z = em.shape[0] // 2
        # mode="tiled" with margin=64 reflect-pads the cutout before inference, so the
        # UNet has context at the volume border instead of a hard edge. Without it the
        # boundary lights up and gets instanced as large spurious objects -- visible as
        # coloured strips along the edges, and counted in the totals.
        # PREDICT ON THE FULL CUTOUT, CROP ONLY FOR DISPLAY. Cropping first makes the crop
        # edge look like an image boundary to the UNet, which has no valid context there
        # and lights up the border -- those blobs then get instanced as huge spurious
        # objects and counted. The deployed pipeline predicts with a 64 px margin and
        # throws it away; this reproduces that.
        prob = np.empty(em.shape, np.float32)
        rad = margs.z_context // 2
        for zi in range(em.shape[0]):
            idx = [min(max(zi + d, 0), em.shape[0] - 1) for d in range(-rad, rad + 1)]
            stack = em[zi] if margs.z_context == 1 else np.stack([em[i] for i in idx])
            prob[zi] = em_mod.predict_slice(model, stack, margs)

        y0, x0 = densest_crop(gt, z, CROP)
        sl = (slice(None), slice(y0, y0 + CROP), slice(x0, x0 + CROP))
        em, gt, prob = em[sl], gt[sl], prob[sl]

        g2 = gt[:, ::STRIDE, ::STRIDE]
        gl = em_mod.gt_instance_labels(g2, "pipeline", GRID_NM)
        bg = em[z, ::STRIDE, ::STRIDE]

        axes[r][0].imshow(em[z], cmap="gray")
        axes[r][0].set_title(f"{name}  z={z}\nEM (8 nm)", fontsize=9)
        axes[r][1].imshow(colorize(gl[z], bg), interpolation="nearest")
        axes[r][1].set_title(f"ground truth\n{int(gl[z].max() and len(np.unique(gl[z]))-1)} here, "
                             f"{int(gl.max())} total", fontsize=9)
        for k, t in enumerate(THRS):
            pl = em_mod.pipeline_instance_labels(prob[:, ::STRIDE, ::STRIDE], t, GRID_NM)
            nh = len(np.unique(pl[z])) - 1
            nt = int(pl.max())
            axes[r][2 + k].imshow(colorize(pl[z], bg), interpolation="nearest")
            axes[r][2 + k].set_title(f"prediction  thr {t}\n{nh} here, {nt} total", fontsize=9)
            summary.append(dict(cutout=name, thr=t, n_pred=nt, n_gt=int(gl.max())))
        for a in axes[r]:
            a.axis("off")

    fig.suptitle("BANC instance segmentation at threshold 0.5 vs 0.8 — densest crop, "
                 "16 nm grid, random colour per instance", fontsize=11.5, color=INK,
                 x=0.012, ha="left", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.945], h_pad=2.6)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "banc_threshold_0p5_vs_0p8.png")
    fig.savefig(p, dpi=160, bbox_inches="tight", facecolor="white")
    print(pd.DataFrame(summary).to_string(index=False))
    print(f"\nwrote {p}")


if __name__ == "__main__":
    main()
