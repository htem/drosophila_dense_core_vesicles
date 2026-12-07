"""
measure_fafb_vs_banc_gt.py

Measure the re-annotated FAFB soma ground truth against BANC's, on the same
footing: annotated voxels per um^3 of soma, object counts, and the per-cutout
change from the original FAFB annotation.

Only the cutouts that were actually re-annotated are scanned (whatever is in
soma_gt_zarr/fafbsoma_relabel/), together with their originals and all of BANC.

Usage
-----
python measure_fafb_vs_banc_gt.py
python measure_fafb_vs_banc_gt.py --out gt_cmp.csv
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
import zarr

# Detector tree (code, ground truth, checkpoints): set DCV_DETECTOR_ROOT.
ROOT = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
sys.path.insert(0, f"{ROOT}/train")
from models import pipeline_instance_labels  # noqa: E402

NEW = f"{ROOT}/groundtruth/fafb/soma_gt_zarr/fafbsoma_relabel"
OLD = f"{ROOT}/groundtruth/fafb/soma_gt_zarr/fafbsoma"
BANC = f"{ROOT}/groundtruth/banc/soma_gt_zarr/bancsoma"
ROUND2 = ["dcvsoma34", "dcvsoma71", "dcvsoma394", "dcvsoma335",
          "dcvsoma323", "dcvsoma44"]


def scan(paths, nm_z, tag):
    rows = []
    for p in paths:
        try:
            v = zarr.open(p, mode="r")["volumes"]
        except Exception:
            continue
        ks = list(v.array_keys())
        if "dcv_annot" not in ks or "cell_seg" not in ks:
            continue
        a = np.asarray(v["dcv_annot"][:]) > 0
        c = np.asarray(v["cell_seg"][:]) > 0
        vol = c.sum() * 8 * 8 * nm_z / 1e9          # um^3 of cytoplasm
        if vol <= 0:
            continue
        rows.append(dict(set=tag, name=os.path.basename(p).replace(".zarr", ""),
                         nobj=int(pipeline_instance_labels(a).max()),
                         annot=int(a.sum()), um3=vol, per_um3=a.sum() / vol))
        print(f"  .. {rows[-1]['name']}", flush=True)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="gt_cmp.csv")
    a = ap.parse_args()

    newp = sorted(glob.glob(f"{NEW}/*.zarr"))
    names = [os.path.basename(p).replace(".zarr", "") for p in newp]
    print(f"scanning {len(newp)} re-annotated FAFB cutouts ...", flush=True)
    N = scan(newp, 40, "FAFB_new")
    print("scanning their originals ...", flush=True)
    O = scan([f"{OLD}/{n}.zarr" for n in names], 40, "FAFB_old")
    print("scanning BANC ...", flush=True)
    B = scan(sorted(glob.glob(f"{BANC}/*.zarr")), 45, "BANC")
    pd.concat([N, O, B]).to_csv(a.out, index=False)

    print(f'\n{"":<22}{"n":>4}{"voxels":>12}{"objects":>9}{"um3":>8}'
          f'{"med vox/um3":>13}{"BANC/x":>8}')
    for lab, d in [("BANC (Meet)", B), ("FAFB old (same set)", O),
                   ("FAFB NEW", N)]:
        print(f'{lab:<22}{len(d):>4}{int(d.annot.sum()):>12,}{int(d.nobj.sum()):>9,}'
              f'{d.um3.sum():>8.0f}{d.per_um3.median():>13.0f}'
              f'{B.per_um3.median() / d.per_um3.median():>8.2f}')

    o, n = O.set_index("name"), N.set_index("name")
    have = [w for w in ROUND2 if w in o.index and w in n.index]
    if have:
        print("\nround-2 cutouts, measured (old -> new):")
        g = []
        for w in have:
            r = n.loc[w, "annot"] / max(o.loc[w, "annot"], 1)
            g.append(r)
            print(f'   {w:<12}{int(o.loc[w,"annot"]):>8,} -> {int(n.loc[w,"annot"]):>8,}'
                  f' vox ({r:.2f}x)   {o.loc[w,"per_um3"]:>7.0f} ->'
                  f' {n.loc[w,"per_um3"]:>7.0f} /um3   {int(n.loc[w,"nobj"]):>6,} objs')
        print(f"   median gain {np.median(g):.2f}x")


if __name__ == "__main__":
    main()
