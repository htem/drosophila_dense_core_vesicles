"""
gt_dcv_density.py
-----------------
DCV density measured from GROUND TRUTH, per dataset. Model-independent.

The cross-dataset DCV count gap (FAFB ~1.4 vs BANC ~11.4 DCVs/um3 under the old pipeline,
~2.4x under v6) cannot be attributed to biology while both numbers come from a detector.
Human annotations settle it: if GT density differs between the connectomes, the residual
gap is real; if it does not, the gap is detection sensitivity.

NORMALISED BY ANNOTATED CYTOPLASM, not by cutout volume. BANC cutouts contain a whole soma
in xy; FAFB ones are often cropped. Dividing by cell_seg voxels makes that irrelevant --
both numerator and denominator scale with how much cell is in frame.

    density = (3D GT instances) / (cell_seg voxels * voxel_nm3 / 1e9)   [per um3]

Z RESOLUTION DIFFERS: FAFB 40 nm, BANC 45 nm, both 8 nm in xy. A single voxel volume for
both would bias the denominator by 12.5%, so it is per dataset.

Instances are formed exactly as the deployed pipeline forms them -- 16 nm grid
(--stride 2), nm-scaled watershed seeding -- so a GT object here means the same thing as a
predicted object in the density tables. The GT size filter (>= 6.25 px apparent diameter
at 8 nm = 50 nm) is applied first, matching training and every eval number.

Usage
-----
python gt_dcv_density.py \
    --fafb ../train/dataset/fafbtrain_v2.lst ../train/dataset/fafbval_v2.lst \
    --banc ../train/dataset/banctrain_v2.lst ../train/dataset/bancval_v2.lst
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
import zarr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate_model as em

# xy is 8 nm in both; z is not
Z_NM = {"fafb": 40, "banc": 45}
XY_NM = 8


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fafb", nargs="+", required=True, help=".lst files")
    p.add_argument("--banc", nargs="+", required=True)
    p.add_argument("--stride", type=int, default=2,
                   help="xy stride for instancing; 2 = the deployed 16 nm grid")
    p.add_argument("--min-gt-diameter-px", type=float, default=6.25,
                   help="GT size filter at 8 nm, as used in training and eval")
    p.add_argument("--out", default="figures/gt_dcv_density.csv")
    return p.parse_args()


def read_lst(paths):
    out = []
    for p in paths:
        for line in open(p):
            s = line.strip().strip("'").strip()
            if s:
                out.append(s)
    return out


def main():
    args = parse_args()
    k = args.stride
    grid_nm = XY_NM * k
    rows = []

    for ds, lsts in (("fafb", args.fafb), ("banc", args.banc)):
        vox_nm3 = XY_NM * XY_NM * Z_NM[ds]
        paths = read_lst(lsts)
        print(f"\n=== {ds.upper()}  {len(paths)} cutouts   "
              f"voxel {XY_NM}x{XY_NM}x{Z_NM[ds]} = {vox_nm3} nm3 ===")
        for p in paths:
            name = os.path.basename(p).replace(".zarr", "")
            try:
                v = zarr.open(p, mode="r")["volumes"]
            except Exception as e:
                print(f"  {name}: SKIP ({type(e).__name__})")
                continue
            if "cell_seg" not in v:
                print(f"  {name}: SKIP (no cell_seg)")
                continue
            gt = np.asarray(v["dcv_annot"][:])
            gt = gt > (127 if gt.max() > 1 else 0)
            roi = np.asarray(v["cell_seg"][:]).astype(bool)

            if args.min_gt_diameter_px > 0:
                gt, kept, dropped = em.filter_gt_by_size(gt, args.min_gt_diameter_px)

            # instances on the deployed grid, same seeding as production
            g = gt[:, ::k, ::k]
            r = roi[:, ::k, ::k]
            lab = em.gt_instance_labels(g, "pipeline", grid_nm)
            lab = np.where(g & r, lab, 0)          # only objects inside the cell
            n_dcv = int(len(np.unique(lab)) - (1 if (lab == 0).any() else 0))

            # cytoplasm volume at FULL resolution (the stride is only for instancing)
            cyto_vox = int(roi.sum())
            cyto_um3 = cyto_vox * vox_nm3 / 1e9
            dens = n_dcv / cyto_um3 if cyto_um3 else np.nan
            rows.append(dict(dataset=ds, cutout=name, n_dcv=n_dcv,
                             cyto_voxels=cyto_vox, cyto_um3=round(cyto_um3, 3),
                             dcv_per_um3=round(dens, 3),
                             gt_voxels=int(gt.sum()),
                             dcv_vol_frac=round(gt.sum() / max(cyto_vox, 1), 5)))
            print(f"  {name:<22} DCVs {n_dcv:>5}   cyto {cyto_um3:8.2f} um3   "
                  f"{dens:7.2f} /um3")

    d = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    d.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")

    print(f"\n{'='*74}\nGROUND-TRUTH DCV DENSITY  (annotations only -- no model)\n{'='*74}")
    g = d.groupby("dataset")
    summ = g.agg(cutouts=("cutout", "size"), dcvs=("n_dcv", "sum"),
                 cyto_um3=("cyto_um3", "sum"),
                 median_per_um3=("dcv_per_um3", "median"),
                 mean_per_um3=("dcv_per_um3", "mean"))
    summ["pooled_per_um3"] = (summ.dcvs / summ.cyto_um3).round(2)
    summ["median_vol_frac"] = g.dcv_vol_frac.median()
    print(summ.round(3).to_string())

    if {"fafb", "banc"} <= set(d.dataset):
        f, b = summ.loc["fafb"], summ.loc["banc"]
        print(f"\nBANC / FAFB   pooled {b.pooled_per_um3 / f.pooled_per_um3:.2f}x   "
              f"median {b.median_per_um3 / f.median_per_um3:.2f}x   "
              f"volume-fraction {b.median_vol_frac / f.median_vol_frac:.2f}x")
        from scipy.stats import mannwhitneyu
        fv = d[d.dataset == "fafb"].dcv_per_um3.dropna()
        bv = d[d.dataset == "banc"].dcv_per_um3.dropna()
        u, pv = mannwhitneyu(fv, bv, alternative="two-sided")
        print(f"Mann-Whitney U on per-cutout density: p = {pv:.4g}  "
              f"(n = {len(fv)} FAFB, {len(bv)} BANC)")
        print("\nIf this ratio is ~1, the residual pipeline gap is DETECTION SENSITIVITY.\n"
              "If it tracks the measured gap, the difference is BIOLOGICAL.")


if __name__ == "__main__":
    main()
