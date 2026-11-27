"""prep_ft_data.py -- training labels and valid masks for fine-tuning VesiclePy on our painted DCVs (ROADMAP §766).

Decisions held for every record of this comparison: (1) VesiclePy is run BOTH zero-shot and
fine-tuned (this script feeds the fine-tuned arm); (2) only the painted SOMA cutouts are used.
KMD's whole-cell GT cutouts are partly training data of our detector, are never presented as
held out, and are NOT used to fine-tune VesiclePy.

VesiclePy's ves_seg learns three targets from an INSTANCE label volume (bcd_config.yaml:
'0' binary, '4-0-1' instance contour, '5-3d-1-0-1.0' 3D instance distance), built by
PyTorch Connectomics' own seg_to_targets during training. Our GT is a binary DCV mask, so
the instance volume is KMD's pipeline instancing of that mask (pipeline_instance_labels at
0.5 on the 8 nm grid) -- the same GT objects the scorer matches against. The target is
therefore DCVs only: the fine-tuned network detects DCVs directly (VesiclePy's own labels
also include clear vesicles).

Geometry. The inference input is the zero-shot input already on disk,
<cmp>/inputs/<ds>/<cutout>_clahe.h5: CLAHE of em_zctx (8 sections) with one reflected section
each end = 10 sections. PyTC's training sampler needs the augmentor's sample size in z (11
sections for VesiclePy's [9, 65, 65] input with its default augmentations) and finds no
sample position in a 10-section volume, so the TRAINING image gets TRAIN_Z_PAD more reflected
sections each end (14 sections). em_zctx index i is training index i + 3, so the 6 painted
sections are training indices 4..9. Per cutout this writes, on that 14-section grid:
  <cmp>/ft_data/<ds>/<cutout>_im.h5    uint8 training image (the inference input, reflect-padded)
  <cmp>/ft_data/<ds>/<cutout>_lab.h5   uint16 instance ids on sections 4..9 inside cell_seg, 0 elsewhere
  <cmp>/ft_data/<ds>/<cutout>_mask.h5  uint8 valid mask: cell_seg on sections 4..9, 0 on the
                                       8 unpainted or padded sections (so they add no loss)
The valid mask is cell_seg because the painters annotated inside the cell; DCVs in
neighbouring profiles are not painted. The fraction of painted voxels outside cell_seg is
printed per cutout and summarised, and a warning is raised if it is above 1%.

Also renders one target check PNG per dataset (the cutout with most GT voxels): CLAHE input,
instance label, and the binary / contour / distance targets PyTC builds from it, one section,
to check by eye that labels sit on the image (rule 32).

    python prep_ft_data.py --kmd-repo KD --cmp CMP --dataset fafb
"""
import argparse
import csv
import os
import sys
import warnings

import h5py
import numpy as np
import zarr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kmd_code import load_kmd_namespace  # noqa: E402
from vpy_common import cv_test_cutouts, load_cutout  # noqa: E402

GT_INPUT_SECTIONS = slice(2, 8)   # painted sections in the 10-section inference input
N_INPUT_SECTIONS = 10
TRAIN_Z_PAD = 2                   # extra reflected sections each end of the training image
GT_TRAIN_SECTIONS = slice(2 + TRAIN_Z_PAD, 8 + TRAIN_Z_PAD)
OUTSIDE_CELL_WARN = 0.01
VESICLEPY_TARGETS = ["0", "4-0-1", "5-3d-1-0-1.0-0"]   # bcd_config.yaml, erosion 0 appended (legacy parser)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--check-only", default=None,
                        help="cutout name: only re-render the target check from the files on disk")
    return parser.parse_args()


def render_target_check(image, label, mask, out_png, title):
    """One section: input, label, PyTC's three targets, valid mask."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from connectomics.data.utils import seg_to_targets
    from scipy.ndimage import uniform_filter
    per_section = (label > 0).sum(axis=(1, 2))
    z = int(np.argmax(per_section))
    half = 128
    # centre the window on the densest painted patch of that section
    density = uniform_filter((label[z] > 0).astype(np.float32), size=2 * half, mode="constant")
    cy, cx = np.unravel_index(int(np.argmax(density)), density.shape)
    y0, x0 = max(0, cy - half), max(0, cx - half)
    # PyTC builds targets per 9 x 65 x 65 training sample; on a whole cutout its per-instance
    # distance transform is too slow, so the check builds them on a 9-section crop around the window
    z0 = min(max(0, z - 4), label.shape[0] - 9)
    crop = (slice(z0, z0 + 9), slice(y0, y0 + 2 * half), slice(x0, x0 + 2 * half))
    image, label, mask = image[crop], label[crop], mask[crop]
    z -= z0
    targets = seg_to_targets(label, VESICLEPY_TARGETS)
    window = (slice(None), slice(None))
    fg = label[z] > 0
    print(f"target check {title}: window section {z + z0}, valid-mask fraction {mask[z].mean():.3f}, "
          f"painted fraction {fg.mean():.3f}, painted voxels inside the valid mask "
          f"{(fg & (mask[z] > 0)).sum() / max(fg.sum(), 1):.3f}, mask values {np.unique(mask)}", flush=True)
    panels = [("CLAHE input", image[z][window], "gray"),
              ("instance label", np.where(label[z][window] > 0, label[z][window] % 23 + 1, 0), "tab20"),
              ("target: binary", targets[0][0, z][window], "gray"),
              ("target: contour", targets[1][0, z][window], "gray"),
              ("target: distance", targets[2][0, z][window], "magma"),
              ("valid mask", mask[z][window], "gray")]
    fig, axes = plt.subplots(1, len(panels), figsize=(3 * len(panels), 3.3))
    for ax, (name, data, cmap) in zip(axes, panels):
        ax.imshow(data, cmap=cmap, interpolation="nearest")
        ax.set_title(name, fontsize=9)
        ax.axis("off")
    # outline the label on the EM panel so misalignment is visible
    axes[0].contour(label[z][window] > 0, levels=[0.5], colors="red", linewidths=0.5)
    fig.suptitle(f"{title}, input section {z + z0}", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    print(f"wrote {out_png} (section {z + z0}; targets "
          + ", ".join(f"{t}: range {targets[i].min():.2f}..{targets[i].max():.2f}"
                      for i, t in enumerate(VESICLEPY_TARGETS)) + ")", flush=True)


def main():
    args = parse_args()
    kmd = load_kmd_namespace(args.kmd_repo)
    out_dir = os.path.join(args.cmp, "ft_data", args.dataset)
    os.makedirs(out_dir, exist_ok=True)
    if args.check_only:
        volumes = []
        for suffix in ("im", "lab", "mask"):
            with h5py.File(os.path.join(out_dir, f"{args.check_only}_{suffix}.h5"), "r") as handle:
                volumes.append(handle["main"][:])
        render_target_check(*volumes, os.path.join(args.cmp, "figures", f"ft_targets_{args.dataset}_{args.check_only}.png"),
                            f"{args.dataset} {args.check_only}: fine-tune targets")
        return
    rows = []
    best = None
    for fold, name, zarr_path in cv_test_cutouts(args.kmd_repo, args.dataset):
        cutout = load_cutout(zarr_path)
        cell = np.asarray(zarr.open(zarr_path, mode="r")["volumes"]["cell_seg"][:]).astype(bool)
        gt = cutout["gt"]
        if cell.shape != gt.shape:
            raise RuntimeError(f"{name}: cell_seg {cell.shape} != GT {gt.shape}")
        with h5py.File(os.path.join(args.cmp, "inputs", args.dataset, f"{name}_clahe.h5"), "r") as handle:
            image = handle["main"][:]
        if image.shape != (N_INPUT_SECTIONS,) + gt.shape[1:]:
            raise RuntimeError(f"{name}: input {image.shape} does not match GT {gt.shape}")
        # the input's painted sections must be the CLAHE of em: check by correlation per section
        em = cutout["em"].astype(np.float32)
        corr = [np.corrcoef(em[k].ravel(), image[GT_INPUT_SECTIONS][k].astype(np.float32).ravel())[0, 1]
                for k in range(gt.shape[0])]
        if np.any(np.isnan(corr)):
            warnings.warn(f"{name}: em/input correlation undefined on {int(np.sum(np.isnan(corr)))} "
                          "section(s) (a constant section); those sections are not checked")
        if np.nanmin(corr) < 0.5:
            raise RuntimeError(f"{name}: input sections 2..7 do not match em (r = {np.round(corr, 2)})")

        instances = kmd["pipeline_instance_labels"](gt.astype(np.float32), 0.5, 8.0)
        if instances.max() >= 2 ** 16:
            raise RuntimeError(f"{name}: {instances.max()} instances do not fit uint16")
        image = np.pad(image, ((TRAIN_Z_PAD, TRAIN_Z_PAD), (0, 0), (0, 0)), mode="reflect")
        label = np.zeros(image.shape, dtype=np.uint16)
        # Painted voxels outside cell_seg carry no loss (valid mask 0), but PyTC's
        # weight_binary_ratio divides by the valid-mask sum whenever a sample holds any label:
        # a validation sample with painted voxels and no valid voxels gives 0/0 = NaN, and one
        # NaN makes the whole validation loss NaN (first BANC run, 2026-11-20: every BANC
        # validation loss was NaN). Labels outside the valid mask are therefore set to 0.
        label[GT_TRAIN_SECTIONS] = np.where(cell, instances, 0)
        mask = np.zeros(image.shape, dtype=np.uint8)
        mask[GT_TRAIN_SECTIONS] = cell
        for suffix, data in (("im", image), ("lab", label), ("mask", mask)):
            with h5py.File(os.path.join(out_dir, f"{name}_{suffix}.h5"), "w") as handle:
                handle.create_dataset("main", data=data, compression="gzip")

        n_gt = int(gt.sum())
        outside = float((gt & ~cell).sum()) / max(n_gt, 1)
        unlabelled_fg = float((gt & (instances == 0)).sum()) / max(n_gt, 1)
        n_cut = int(len(np.unique(instances)) - len(np.unique(label[GT_TRAIN_SECTIONS])))
        rows.append(dict(dataset=args.dataset, cutout=name, fold=fold, gt_voxels=n_gt,
                         n_instances_wholly_outside_cell=n_cut,
                         n_instances=int(len(np.unique(instances)) - 1),
                         frac_gt_outside_cell=round(outside, 5),
                         frac_gt_not_instanced=round(unlabelled_fg, 5),
                         min_em_corr=round(float(np.nanmin(corr)), 3)))
        print(f"{name} fold {fold}: {n_gt} GT voxels, {rows[-1]['n_instances']} instances, "
              f"{outside:.4f} outside cell_seg, {unlabelled_fg:.4f} GT voxels with no instance id", flush=True)
        if outside > OUTSIDE_CELL_WARN:
            warnings.warn(f"{name}: {outside:.3f} of painted voxels lie outside cell_seg; the valid mask "
                          "(cell_seg) drops them from the loss")
        if best is None or n_gt > best[0]:
            best = (n_gt, name, image, label, mask)

    with open(os.path.join(out_dir, "prep_summary.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    total = sum(r["gt_voxels"] for r in rows)
    outside_total = sum(r["gt_voxels"] * r["frac_gt_outside_cell"] for r in rows) / total
    print(f"{args.dataset}: {len(rows)} cutouts, {total} GT voxels, {outside_total:.4f} outside cell_seg", flush=True)
    os.makedirs(os.path.join(args.cmp, "figures"), exist_ok=True)
    render_target_check(best[2], best[3], best[4],
                        os.path.join(args.cmp, "figures", f"ft_targets_{args.dataset}_{best[1]}.png"),
                        f"{args.dataset} {best[1]}: fine-tune targets")


if __name__ == "__main__":
    main()
