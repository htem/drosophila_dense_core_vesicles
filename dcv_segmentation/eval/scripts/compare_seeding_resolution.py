"""
compare_seeding_resolution.py
-----------------------------
Does the watershed seeding still work at the resolution we DEPLOY at?

SEED_MIN_DISTANCE=4 and SEED_SMOOTH_SIGMA=1 were chosen at 8 nm (every WS/FINAL run in
eval/results is instance_xy_stride=1). The cell-level pipeline runs instancing at 16 nm,
where the same constants mean something physically different:

    min_distance 4   ->  32 nm at 8 nm,   64 nm at 16 nm
    sigma        1   ->   8 nm at 8 nm,   16 nm at 16 nm

Both suppress seeds harder at 16 nm, so the deployed pass should UNDER-split touching
DCVs relative to anything that was validated. This renders the same slices as
bancv6_instance_seeding_4way.png under three settings:

    8 nm  md4 s1.0   the configuration the parameters were tuned at
    16 nm md4 s1.0   what the cell-level job currently deploys
    16 nm md2 s0.5   16 nm with the PHYSICAL scale preserved

and counts objects, for GT and for predictions alike. GT is instanced by the same
watershed, so if 16 nm merges real objects it shows up in the GT counts too -- that is
the part that cannot be blamed on the model.

Usage
-----
python compare_seeding_resolution.py --checkpoint <ckpt.pt> \
    --zarr <a.zarr> <b.zarr> --z 3 --out figures/seeding_resolution.png
"""

import argparse
import os
import sys
from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
import zarr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate_model as em_mod

# (pred_stride, seed_min_distance_nm, seed_sigma_nm, label)
# The seeding scale is now specified in NM (utils.SEED_MIN_DISTANCE_NM), so 32/8 gives
# md 4 at 8 nm and md 2 at 16 nm automatically. The middle row reproduces the old
# pixel-constant behaviour at 16 nm by doubling the nm, to keep the comparison honest.
CONFIGS = [
    (1, 32, 8, "8 nm  md4 $\\sigma$1\n(as tuned)"),
    (2, 64, 16, "16 nm  md4 $\\sigma$1\n(old px-constant)"),
    (2, 32, 8, "16 nm  md2 $\\sigma$0.5\n(nm-scaled, now default)"),
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--checkpoint", required=True)
    p.add_argument("--zarr", nargs="+", required=True)
    p.add_argument("--z", type=int, default=3, help="slice to display")
    p.add_argument("--threshold", type=float, default=0.8)
    p.add_argument("--min-gt-diameter-px", type=float, default=6.25,
                   help="GT size filter, applied at 8 nm BEFORE any striding")
    p.add_argument("--crop", type=int, default=0,
                   help="square crop (8 nm px). Centred on the DENSEST patch of GT in the "
                        "displayed slice, not on the slice centre -- a soma cutout is "
                        "mostly nucleus, so a centred crop shows cytoplasm-free space and "
                        "no vesicles.")
    p.add_argument("--out", default="figures/seeding_resolution.png")
    p.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    return p.parse_args()


def colorize(lab, img):
    """Random colour per instance over a greyscale EM background."""
    rgb = np.dstack([img] * 3).astype(np.float32)
    if rgb.max() > 1.5:
        rgb /= 255.0
    n = int(lab.max())
    if n:
        rng = np.random.default_rng(0)
        lut = rng.uniform(0.25, 1.0, size=(n + 1, 3))
        lut[0] = 0
        m = lab > 0
        rgb[m] = 0.45 * rgb[m] + 0.55 * lut[lab[m]]
    return np.clip(rgb, 0, 1)


def main():
    args = parse_args()
    margs = SimpleNamespace(checkpoint=args.checkpoint, device=args.device,
                            z_context=None, depth=4, initial_features=16,
                            mode="full", inner=1024, margin=64)
    model, meta = em_mod.load_model(margs)
    print(f"model: z_context={margs.z_context}  {meta}")

    n_rows = len(args.zarr)
    n_cols = 1 + 2 * len(CONFIGS)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.1 * n_cols, 3.3 * n_rows),
                             squeeze=False)
    summary = []

    for r, path in enumerate(args.zarr):
        name = os.path.basename(path).replace(".zarr", "")
        vols = zarr.open(path, mode="r")["volumes"]
        em = np.asarray(vols["em"][:], dtype=np.float32) / 255.0
        gt = np.asarray(vols["dcv_annot"][:])
        gt = gt > (127 if gt.max() > 1 else 0)
        if args.min_gt_diameter_px > 0:
            gt, kept, dropped = em_mod.filter_gt_by_size(gt, args.min_gt_diameter_px)
            print(f"{name}: GT filter >={args.min_gt_diameter_px:g}px -> "
                  f"kept {kept}, dropped {dropped}")

        if args.crop:
            c = args.crop
            # centre on the densest GT in the displayed slice: box-filter the annotation
            # and take the argmax, so the panel shows packed vesicles like the 4-way figure
            g = gt[args.z].astype(np.float32)
            if g.any():
                from scipy.ndimage import uniform_filter
                dens = uniform_filter(g, size=min(c, min(g.shape)), mode="constant")
                cy, cx = np.unravel_index(int(np.argmax(dens)), dens.shape)
            else:
                cy, cx = em.shape[1] // 2, em.shape[2] // 2
            y0 = int(np.clip(cy - c // 2, 0, max(0, em.shape[1] - c)))
            x0 = int(np.clip(cx - c // 2, 0, max(0, em.shape[2] - c)))
            print(f"  crop {c}px at y{y0} x{x0} "
                  f"({int(gt[args.z, y0:y0+c, x0:x0+c].sum())} GT voxels in view)")
            em, gt = em[:, y0:y0 + c, x0:x0 + c], gt[:, y0:y0 + c, x0:x0 + c]

        # predictions over the whole stack (z-context needs the neighbours)
        prob = np.empty(em.shape, dtype=np.float32)
        nz = em.shape[0]
        rad = margs.z_context // 2
        for z in range(nz):
            if margs.z_context == 1:
                stack = em[z]
            else:
                idx = [min(max(z + d, 0), nz - 1) for d in range(-rad, rad + 1)]
                stack = np.stack([em[i] for i in idx], axis=0)
            prob[z] = em_mod.predict_slice(model, stack, margs)

        axes[r][0].imshow(em[args.z], cmap="gray")
        axes[r][0].set_title(f"{name}  z={args.z}\nEM (8 nm)", fontsize=9)
        axes[r][0].axis("off")

        for c, (k, md_nm, sig_nm, label) in enumerate(CONFIGS):
            # seeding scale lives in the pipeline utils module, in nm
            em_mod._pu.SEED_MIN_DISTANCE_NM = float(md_nm)
            em_mod._pu.SEED_SMOOTH_SIGMA_NM = float(sig_nm)
            grid_nm = 8.0 * k

            i_prob, i_gt = prob[:, ::k, ::k], gt[:, ::k, ::k]
            gt_lab = em_mod.gt_instance_labels(i_gt, "pipeline", grid_nm)
            pr_lab = em_mod.pipeline_instance_labels(i_prob, args.threshold, grid_nm)

            n_gt_here = len(np.unique(gt_lab[args.z])) - 1
            n_pr_here = len(np.unique(pr_lab[args.z])) - 1
            n_gt_tot = int(gt_lab.max()); n_pr_tot = int(pr_lab.max())
            summary.append((name, label.replace("\n", " "), k, md_nm, sig_nm,
                            n_gt_here, n_gt_tot, n_pr_here, n_pr_tot))

            bg = em[args.z, ::k, ::k]
            for j, (lab, tag, nh, nt) in enumerate(
                    [(gt_lab[args.z], "GT", n_gt_here, n_gt_tot),
                     (pr_lab[args.z], "PRED", n_pr_here, n_pr_tot)]):
                ax = axes[r][1 + c + j * len(CONFIGS)]
                ax.imshow(colorize(lab, bg), interpolation="nearest")
                ax.set_title(f"{tag}  {label}\n{nh} here, {nt} total", fontsize=8)
                ax.axis("off")

    fig.suptitle("Watershed seeding vs INSTANCING RESOLUTION.  md=4 was tuned at 8 nm "
                 "(= 32 nm); at 16 nm it means 64 nm.  Random colour per instance.",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=130, bbox_inches="tight")
    print(f"\nwrote {args.out}\n")

    print(f"{'volume':<18}{'config':<34}{'GT@z':>6}{'GT tot':>8}"
          f"{'PR@z':>7}{'PR tot':>8}")
    for nm, lb, k, md, sig, gh, gt_, ph, pt in summary:
        print(f"{nm:<18}{lb:<34}{gh:>6}{gt_:>8}{ph:>7}{pt:>8}")

    # the number that matters: how much does GT itself lose at 16 nm?
    print("\nGT objects relative to the 8 nm reference (same annotations, "
          "same watershed, only the grid differs):")
    by_vol = {}
    for nm, lb, k, md, sig, gh, gt_, ph, pt in summary:
        by_vol.setdefault(nm, []).append((lb, gt_, pt))
    for nm, rows in by_vol.items():
        base_gt, base_pr = rows[0][1], rows[0][2]
        for lb, g, p in rows:
            print(f"  {nm:<18}{lb:<34}GT {g:>6} ({100*g/max(base_gt,1):5.1f}%)   "
                  f"PRED {p:>6} ({100*p/max(base_pr,1):5.1f}%)")


if __name__ == "__main__":
    main()
