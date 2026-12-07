#!/usr/bin/env python3
"""Tiles of the neurohemal EM panel: crops of the windows fetched by O2 script neurohemal_em_fields.py.

    python3 python/em_panels/neurohemal_em_tiles.py <dir of fetched fields>
Writes data/derived/neurohemal/em_fields/<site>_{em,host}.png (EM at 8 nm, contrast stretched to the 1st-99th percentile of tissue; host = the outline
of the neuron's segment, vesicle holes closed), em_fields_shown.csv, and copies em_fields_sites.csv and em_fields_marks.csv.gz.
The fields shown and their crops were chosen by eye from all the fetched fields.
"""
import os, shutil, sys
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi

OUT = "data/derived/neurohemal"
FIELD_UM = 5.0
# site, crop origin in the 8 um window (um), title, position of the "outside" label (fractions, NA = none)
SHOWN = [("DNg28_L1", 1.3, 1.2, "DNg28 (left)", 0.2, 0.84), ("DNg28_R2", 1.2, 2.4, "DNg28 (right)", 0.14, 0.92),
         ("CAPA_1", 0.8, 1.6, "CAPA (left)", 0.22, 0.86), ("CAPA_2", 0.5, 2.0, "CAPA (right)", 0.22, 0.86),
         ("FMRFa_2", 1.5, 2.0, "FMRFa (left)", np.nan, np.nan), ("FMRFa_1", 1.2, 1.8, "FMRFa (right)", np.nan, np.nan)]
src = sys.argv[1]
os.makedirs(f"{OUT}/em_fields", exist_ok=True)
for site, x, y, *_ in SHOWN:
    z = np.load(os.path.join(src, f"{site}.npz"))
    em = z["em"][int(y * 250):int((y + FIELD_UM) * 250), int(x * 250):int((x + FIELD_UM) * 250)].astype(float)
    em = em[: em.shape[0] // 2 * 2, : em.shape[1] // 2 * 2].reshape(em.shape[0] // 2, 2, em.shape[1] // 2, 2).mean((1, 3))
    lo, hi = np.percentile(em[em > 0], [1, 99])
    Image.fromarray((np.clip((em - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)).save(f"{OUT}/em_fields/{site}_em.png")
    h = ndi.binary_fill_holes(ndi.binary_closing(np.pad(z["host"], 8), iterations=6))[8:-8, 8:-8]
    lab, n = ndi.label(h)
    keep = np.isin(lab, 1 + np.flatnonzero(ndi.sum(h, lab, range(1, n + 1)) >= 200))      # profiles under 0.05 um2 not outlined
    k = np.kron(keep, np.ones((2, 2), bool))                                                 # 16 nm -> 8 nm
    k = k[int(y * 125):int((y + FIELD_UM) * 125), int(x * 125):int((x + FIELD_UM) * 125)]
    k = ndi.gaussian_filter(k.astype(float), 2) > 0.5
    ring = k & ~ndi.binary_erosion(k, iterations=4, border_value=1)
    Image.fromarray((ring * 255).astype(np.uint8)).save(f"{OUT}/em_fields/{site}_host.png")
info = pd.read_csv(os.path.join(src, "em_fields_sites.csv"), dtype={"root_id": str}).set_index("site")
t = pd.DataFrame(SHOWN, columns=["site", "crop_x0_um", "crop_y0_um", "title", "lab_x", "lab_y"])
t.insert(1, "root_id", t.site.map(info.root_id)); t["field_um"] = FIELD_UM
t.to_csv(f"{OUT}/em_fields_shown.csv", index=False)
for f in ("em_fields_sites.csv", "em_fields_marks.csv.gz"):
    shutil.copy(os.path.join(src, f), OUT)
