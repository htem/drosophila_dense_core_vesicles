"""
compare_gt_conventions.py

Do the FAFB and BANC soma ground truths mark the SAME thing?

The paper reports 23.5M DCVs in FAFB brain somata and 42.3M in BANC brain somata. Those
are the same structure in the same species, and the per-soma medians differ 2.8-9x
(eval/figures/soma/soma_dcv_fafb_vs_banc_by_region.png). A detector reproduces the rule
it was trained on, so if the two ground truths disagree about what counts as a DCV, the
models inherit that and the totals are not comparable.

This measures the two GT sets directly, per cutout, two ways:

  RAW    annot_vox_per_um3 -- annotated voxels per um3 of cell_seg, straight off the
         binary mask. No watershed, no instancing, no size filter, so it cannot inherit
         a post-processing choice. annot_frac is the same number as a dimensionless
         volume fraction, which also removes the 40-vs-45 nm z difference.
  DERIVED obj_per_um3 and object diameter -- after instancing, the quantity the paper
         actually counts.

  groundtruth/fafb/soma_gt_zarr/fafbsoma/*.zarr    (415 with dcv_annot)
  groundtruth/banc/soma_gt_zarr/bancsoma/*.zarr    (42 with dcv_annot)

TWO THINGS ARE ASSUMED, because neither set records them. Voxel size: FAFB soma cutouts
came from ImageryClient mip 1 on bossdb fafbv14 = 8/8/40 nm; BANC EM is 8/8/45 nm. Only
the z term differs and only the per-um3 densities depend on it, by 12%, which is small
against the effects here. Instances: both annotations are binary with no per-object ids,
so objects are formed with the SAME deployed watershed the eval uses for --gt-instances
pipeline -- identical treatment on both sides, which is what matters for a comparison.

  python compare_gt_conventions.py
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import zarr
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import evaluate_model as E                                   # noqa: E402

# FAFB soma GT exists in two annotation rounds. fafbsoma/ is the ORIGINAL (v1, 415
# cutouts); fafbsoma_relabel/ is the RE-ANNOTATED v2 (49 cutouts). The original is what
# the published 6.2x median rate difference against BANC was measured on, so the v2
# comparison is the test of whether that gap was an annotation-convention artefact.
# --fafb selects which; the BANC side never changes.
FAFB_SETS = {
    "v1": f"{ROOT}/groundtruth/fafb/soma_gt_zarr/fafbsoma/*.zarr",
    "v2": f"{ROOT}/groundtruth/fafb/soma_gt_zarr/fafbsoma_relabel/*.zarr",
}
BANC_GLOB = f"{ROOT}/groundtruth/banc/soma_gt_zarr/bancsoma/*.zarr"
SETS = {"FAFB": (FAFB_SETS["v1"], 8.0, 40.0), "BANC": (BANC_GLOB, 8.0, 45.0)}
STRIDE = 2            # instancing at 16 nm, as deployed


def measure(path, nm_xy, nm_z):
    r = zarr.open(path, mode="r")
    v = r["volumes"]
    if "dcv_annot" not in v:
        return None
    gt = np.asarray(v["dcv_annot"])
    gt = gt > (127 if gt.max() > 1 else 0)
    cell = np.asarray(v["cell_seg"]) > 0 if "cell_seg" in v else None
    cell_um3 = (cell.sum() * nm_xy * nm_xy * nm_z / 1e9) if cell is not None else np.nan

    # RAW measure, no instancing: how much of the soma did the annotator paint? This is
    # upstream of the watershed, so it cannot inherit a post-processing difference -- the
    # only inputs are the mask and the cell mask.
    annot_vox = int(gt.sum())
    annot_um3 = annot_vox * nm_xy * nm_xy * nm_z / 1e9
    base = dict(stack=os.path.basename(path)[:-5], cell_um3=cell_um3,
                annot_vox=annot_vox,
                annot_vox_per_um3=(annot_vox / cell_um3) if cell_um3 == cell_um3 else np.nan,
                annot_frac=(annot_um3 / cell_um3) if cell_um3 == cell_um3 else np.nan)

    # NEGATIVE cutouts -- an annotator marked the soma as having no DCVs -- are zero rows,
    # not dropped rows. 69 of FAFB's 415 are like this and excluding them understates the gap.
    if not gt.any():
        return dict(base, n_obj=0, med_diam_nm=np.nan, p90_diam_nm=np.nan,
                    frac_under_50nm=np.nan, med_vox=np.nan, obj_per_um3=0.0,
                    diams=np.array([]))
    g16 = gt[:, ::STRIDE, ::STRIDE]
    lab = E.pipeline_instance_labels(g16.astype(np.float32), 0.5)
    lab = np.where(g16, lab, 0)
    ids = np.unique(lab); ids = ids[ids > 0]
    if not len(ids):
        return dict(base, n_obj=0, med_diam_nm=np.nan, p90_diam_nm=np.nan,
                    frac_under_50nm=np.nan, med_vox=np.nan, obj_per_um3=0.0,
                    diams=np.array([]))
    # apparent diameter from the object's LARGEST section, the best-plane measure
    objs = ndi.find_objects(lab)
    diam, nvox = [], []
    for i in ids:
        sl = objs[i - 1]
        if sl is None:
            continue
        sub = lab[sl] == i
        per_z = sub.sum(axis=(1, 2))
        area = int(per_z.max())                      # px at the 16 nm instancing grid
        diam.append(2 * np.sqrt(area / np.pi) * nm_xy * STRIDE)
        nvox.append(int(sub.sum()))
    return dict(base, n_obj=len(diam),
                med_diam_nm=float(np.median(diam)), p90_diam_nm=float(np.percentile(diam, 90)),
                frac_under_50nm=float(np.mean(np.array(diam) < 50)),
                med_vox=float(np.median(nvox)),
                obj_per_um3=(len(diam) / cell_um3) if cell_um3 and cell_um3 == cell_um3 else np.nan,
                diams=np.array(diam))


def main():
    import argparse
    ap = argparse.ArgumentParser(description="FAFB-vs-BANC GT convention comparison")
    ap.add_argument("--fafb", choices=sorted(FAFB_SETS), default="v1",
                    help="which FAFB annotation round to compare (default v1, the "
                         "original; v2 is the re-annotated subset)")
    ap.add_argument("--match-v1", action="store_true",
                    help="with --fafb v2, also restrict v1 to the SAME cutouts, so the "
                         "two rounds are compared on identical tissue")
    ap.add_argument("--suffix", default="",
                    help="appended to the output csv name, e.g. _v2")
    args, _ = ap.parse_known_args()
    global SETS
    SETS = {"FAFB": (FAFB_SETS[args.fafb], 8.0, 40.0), "BANC": (BANC_GLOB, 8.0, 45.0)}
    print(f"FAFB set: {args.fafb}  ({SETS['FAFB'][0]})")
    rows, pooled = [], {}
    for lbl, (pat, nm_xy, nm_z) in SETS.items():
        ds = []
        paths = sorted(glob.glob(pat))
        for k, p in enumerate(paths):
            try:
                m = measure(p, nm_xy, nm_z)
            except Exception as e:
                print(f"  {os.path.basename(p)}: {type(e).__name__}", flush=True)
                continue
            if m is None:
                continue                                  # no dcv_annot array at all
            if len(m["diams"]):
                ds.append(m["diams"])
            m.pop("diams")
            m["dataset"] = lbl
            rows.append(m)
            if (k + 1) % 50 == 0:
                print(f"  {lbl} {k+1}/{len(paths)}", flush=True)
        pooled[lbl] = np.concatenate(ds) if ds else np.array([])
        n = sum(1 for r in rows if r["dataset"] == lbl)
        print(f"{lbl}: {n} cutouts with a dcv_annot array "
              f"({n - len(ds)} of them empty), "
              f"{len(pooled[lbl]):,} annotated objects", flush=True)
    t = pd.DataFrame(rows)
    out = os.path.join(HERE, "figures", "soma")
    os.makedirs(out, exist_ok=True)
    t.to_csv(os.path.join(out, f"gt_convention_per_cutout{args.suffix}.csv"), index=False)
    np.savez(os.path.join(out, "gt_convention_diams.npz"), **pooled)
    print(f"\nwrote {out}/gt_convention_per_cutout.csv  and  gt_convention_diams.npz\n")
    print("POOLED OBJECT DIAMETER (apparent, best section)")
    for lbl, d in pooled.items():
        if not len(d):
            continue
        print(f"  {lbl}: n={len(d):,}  median {np.median(d):.1f} nm  "
              f"p10 {np.percentile(d,10):.1f}  p90 {np.percentile(d,90):.1f}  "
              f"<50 nm {100*np.mean(d<50):.1f}%  <40 nm {100*np.mean(d<40):.1f}%")
    print("\nPER-CUTOUT SUMMARY (median across cutouts)")
    print(t.groupby("dataset")[["n_obj", "med_diam_nm", "frac_under_50nm",
                                "med_vox", "cell_um3", "obj_per_um3",
                                "annot_vox_per_um3", "annot_frac"]]
           .median().round(3).to_string())


if __name__ == "__main__":
    main()
