"""
make_sg_gt_zarr.py

Build an eval-ready Zarr for one of Stephan Gerhard's original FAFB whole-cell GT stacks,
straight from the source files, so nothing depends on an intermediate rebuild.

  GT : raw_sg_fafb_wholecell_gt/labels00N.h5  ['exported_data'], classes {1: filled,
       2: halo} per raw_sg_fafb_wholecell_gt/README.md. Both are DCVs, so --classes
       defaults to 1 2.
  EM : raw_sg_fafb_wholecell_gt/stacked_00N_<x>_<y>_<z>.tiff

Writes volumes/em and volumes/dcv_annot ({0,255}) matching the layout evaluate_model.py
expects. No cell_seg: this GT covers the full field of view.

Usage
-----
python make_sg_gt_zarr.py --stack 5
python make_sg_gt_zarr.py --stack 5 --classes 1        # 'filled' only
"""

import argparse
import glob
import os

import h5py
import numpy as np
import tifffile
import zarr
from numcodecs import Blosc

# Detector tree (code, ground truth, checkpoints): set DCV_DETECTOR_ROOT.
ROOT = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
RAW = f"{ROOT}/groundtruth/fafb/raw_sg_fafb_wholecell_gt"
OUT_DIR = f"{ROOT}/groundtruth/fafb/syn_gt_zarr"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stack", type=int, required=True, help="Stack number, 1-5")
    p.add_argument("--classes", type=int, nargs="+", default=[1, 2],
                   help="Label values to treat as DCV (default: 1 2)")
    p.add_argument("--out", default=None)
    args = p.parse_args()

    n = f"{args.stack:03d}"
    h5_path = f"{RAW}/labels{n}.h5"
    tif_matches = glob.glob(f"{RAW}/stacked_{n}_*.tiff")
    if len(tif_matches) != 1:
        raise FileNotFoundError(f"expected one stacked_{n}_*.tiff, found {tif_matches}")
    tif_path = tif_matches[0]

    with h5py.File(h5_path) as h:
        raw = h["exported_data"][:]
    raw = raw[..., 0] if raw.ndim == 4 else raw
    em = tifffile.imread(tif_path)
    if raw.shape != em.shape:
        raise ValueError(f"shape mismatch: labels {raw.shape} vs em {em.shape}")

    present = dict(zip(*[x.tolist() for x in np.unique(raw, return_counts=True)]))
    gt = (np.isin(raw, args.classes).astype(np.uint8) * 255)

    out = args.out or f"{OUT_DIR}/fafbsyn{n}_sg_h5.zarr"
    comp = Blosc(cname="zstd", clevel=5, shuffle=Blosc.BITSHUFFLE)
    root = zarr.open(out, mode="w")
    g = root.require_group("volumes")
    g.create_dataset("em", data=em, compressor=comp, chunks=(1, 256, 256))
    g.create_dataset("dcv_annot", data=gt, compressor=comp, chunks=(1, 256, 256))

    per_z = (gt > 0).sum(axis=(1, 2))
    print(f"labels : {h5_path}")
    print(f"em     : {tif_path}")
    print(f"label values present (voxels): {present}")
    print(f"classes taken as DCV: {args.classes}")
    print(f"GT voxels: {int((gt > 0).sum()):,}  ({100 * (gt > 0).mean():.3f}% of volume)")
    print(f"slices with GT: {int((per_z > 0).sum())}/{gt.shape[0]}")
    print(f"wrote {out}")

    # per-stack list file: a fixed name would clobber whatever list already points elsewhere
    lst = f"{ROOT}/train/dataset/fafbsg{n}.lst"
    with open(lst, "w") as f:
        f.write(f"'{out}'\n")
    print(f"wrote {lst}")


if __name__ == "__main__":
    main()
