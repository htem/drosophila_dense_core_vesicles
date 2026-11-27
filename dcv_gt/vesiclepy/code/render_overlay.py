"""render_overlay.py -- by-eye check of one cutout: EM / GT / ours / VesiclePy, one section (ROADMAP §766).

Four panels on one painted section (default: the section with most GT voxels), cropped to a
window around the densest GT patch so vesicles are visible:
  EM (CLAHE input) | GT (KMD's painted DCVs) | ours (prob >= 0.8) | VesiclePy instances at the
  default setting, outlined by its classifier's call: dense-core (DV/DVH) vs clear (CV).
The eye check this is for: does what VesiclePy calls dense-core sit on the painted DCVs?

    python render_overlay.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb --only NAME --out PNG
"""
import argparse
import os
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from skimage.segmentation import find_boundaries  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_classify import DENSE_CORE_CLASSES, VesicleClassifier  # noqa: E402
from vpy_common import cv_test_cutouts, load_cutout  # noqa: E402
from vpy_postproc import DEFAULT_SETTING, remove_small  # noqa: E402

WINDOW_PX = 320   # 2.56 um at 8 nm


def main():
    parser = argparse.ArgumentParser()
    for name in ("--kmd-repo", "--vesiclepy", "--cmp", "--dataset", "--only", "--out"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    from connectomics.utils.process import bcd_watershed

    fold, name, zarr_path = [c for c in cv_test_cutouts(args.kmd_repo, args.dataset) if c[1] == args.only][0]
    cutout = load_cutout(zarr_path)
    prob = np.load(os.path.join(args.cmp, "preds", "ours", args.dataset, f"{name}.npy"))
    network = np.load(os.path.join(args.cmp, "preds", "vpy", args.dataset, f"{name}.npy"))
    with h5py.File(os.path.join(args.cmp, "inputs", args.dataset, f"{name}_clahe.h5"), "r") as handle:
        clahe = handle["main"][1:-1]
    labels8 = remove_small(bcd_watershed(network, thres3=DEFAULT_SETTING[0], thres4=DEFAULT_SETTING[1],
                                         thres_small=0).astype(np.int64), DEFAULT_SETTING[2])
    classes = VesicleClassifier(args.vesiclepy).classify(clahe, labels8)
    is_dc = np.zeros(int(labels8.max()) + 1, dtype=bool)
    for label_id, cls in classes.items():
        is_dc[label_id] = cls in DENSE_CORE_CLASSES

    gt = cutout["gt"] & cutout["roi"]
    z = int(np.argmax(gt.sum(axis=(1, 2))))
    # window centred on the densest GT patch of that section
    density = np.cumsum(np.cumsum(gt[z].astype(np.int32), 0), 1)
    h = WINDOW_PX
    sums = density[h:, h:] - density[:-h, h:] - density[h:, :-h] + density[:-h, :-h]
    y0, x0 = np.unravel_index(np.argmax(sums), sums.shape)
    win = (slice(y0, y0 + h), slice(x0, x0 + h))

    em_z = clahe[z + 1][win]                          # clahe index z+1 = painted section z
    lab_z = labels8[z + 1][win]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.4))
    titles = ["EM (CLAHE)", "GT (painted DCVs)", "ours (prob >= 0.8)",
              "VesiclePy default: dense-core (red) / clear (cyan)"]
    for ax, title in zip(axes, titles):
        ax.imshow(em_z, cmap="gray")
        ax.set_title(title, fontsize=10)
        ax.axis("off")
    axes[1].contour(gt[z][win], levels=[0.5], colors="yellow", linewidths=0.8)
    axes[2].contour(prob[z][win] >= 204, levels=[0.5], colors="magenta", linewidths=0.8)
    for mask, colour in ((is_dc[lab_z] & (lab_z > 0), "red"), (~is_dc[lab_z] & (lab_z > 0), "cyan")):
        boundary = find_boundaries(np.where(mask, lab_z, 0), mode="inner")
        overlay = np.zeros(boundary.shape + (4,))
        overlay[boundary] = matplotlib.colors.to_rgba(colour)
        axes[3].imshow(overlay)
    axes[3].contour(gt[z][win], levels=[0.5], colors="yellow", linewidths=0.5, alpha=0.6)
    fig.suptitle(f"{args.dataset} {name} (CV fold {fold}), painted section {z}, window y{y0} x{x0}, "
                 f"{h * 8 / 1000:.2f} um; yellow = GT outline", fontsize=10)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"wrote {args.out}; DC instances {int(is_dc.sum())} of {len(classes)}")


if __name__ == "__main__":
    main()
