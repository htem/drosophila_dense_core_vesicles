#!/usr/bin/env python3
"""FAFB EM of s-LNv processes leaving the soma, with the NP-DCVs inside them (figure S11, beside the BANC mesh zoom).

Meet Zandawala chose the sites and sent the FlyWire views (2026-11-09; cytoneme and omega locations), one per hemisphere:
  right  https://ngl.flywire.ai/?json_url=https://globalv1.flywire-daf.com/nglstate/6362173345890304
  left   https://ngl.flywire.ai/?json_url=https://globalv1.flywire-daf.com/nglstate/5328779182866432
Both states show the 8 FAFB s-LNv (FlyWire v783 root ids below).

For each view this writes, into data/cache/slnv_em/ (gitignored; rerun to rebuild):
  <side>_em.png    one EM section, 8 nm/px (the public FlyWire-aligned FAFB image; its 4 nm level is missing here),
                   WINDOW px square, centred on the view
  <side>_mask.png  the s-LNv segmentation on that section (v783 flat segmentation, 16 nm/px, upsampled to 8 nm)
  <side>_det.csv   our FAFB whole-cell detections on these neurons on that section (|z - section| <= 60 nm), in crop px
FAFB detections are in FlyWire space, the same space as this image, so no transform is needed.

Run (from the repo root): python3 python/em_panels/fetch_slnv_process_em.py
"""
import os

import numpy as np
import pyarrow.parquet as pq
from cloudvolume import CloudVolume
from PIL import Image

EM = "precomputed://https://bossdb-open-data.s3.amazonaws.com/flywire/fafbv14"
SEG = "precomputed://gs://flywire_v141_m783"
DET = "data/fafb/fafb_783_cell_dcv_v2_detections.parquet"
OUT = "data/cache/slnv_em"
SLNV = ["720575940606868828", "720575940609174392", "720575940610478531", "720575940613413791",
        "720575940619067259", "720575940628527095", "720575940631973089", "720575940642237344"]
VIEWS = {"right": (177724, 64678, 2608), "left": (82391, 60023, 3451)}   # FlyWire voxels (4, 4, 40 nm)
HALF = 100   # half-window at 8 nm/px: 1.6 um square


def main():
    os.makedirs(OUT, exist_ok=True)
    em = CloudVolume(EM, use_https=True, progress=False, mip=1, fill_missing=True)
    sg = CloudVolume(SEG, use_https=True, progress=False, mip=0, fill_missing=True)
    det = pq.read_table(DET, columns=["group_id", "root_783", "x", "y", "z", "equiv_diam_px8"],
                        filters=[("root_783", "in", SLNV)]).to_pandas()
    if det.empty:
        raise SystemExit(f"no detections for the s-LNv in {DET}")
    for side, (vx, vy, vz) in VIEWS.items():
        cx, cy = vx // 2, vy // 2                                     # 8 nm voxels
        img = np.squeeze(em[cx - HALF:cx + HALF, cy - HALF:cy + HALF, vz:vz + 1]).T
        if img.std() == 0:
            raise SystemExit(f"{side}: EM window is blank (missing chunk)")
        s = np.squeeze(sg[(cx - HALF) // 2:(cx + HALF) // 2, (cy - HALF) // 2:(cy + HALF) // 2, vz:vz + 1]).T
        mask = np.kron(np.isin(s, np.array(SLNV, dtype=np.uint64)), np.ones((2, 2), bool))[:2 * HALF, :2 * HALF]
        Image.fromarray(img.astype(np.uint8)).save(f"{OUT}/{side}_em.png")
        Image.fromarray((mask * 255).astype(np.uint8)).save(f"{OUT}/{side}_mask.png")
        sel = det[(abs(det.z - vz * 40) <= 60) & (abs(det.x / 8 - cx) < HALF) & (abs(det.y / 8 - cy) < HALF)].copy()
        sel["px"] = sel.x / 8 - (cx - HALF)
        sel["py"] = sel.y / 8 - (cy - HALF)
        sel["diam_nm"] = sel.equiv_diam_px8 * 8
        sel[["group_id", "root_783", "px", "py", "diam_nm"]].to_csv(f"{OUT}/{side}_det.csv", index=False)
        print(f"{side}: window {2 * HALF} px at 8 nm, s-LNv px {int(mask.sum())}, detections on the section {len(sel)}")


if __name__ == "__main__":
    main()
