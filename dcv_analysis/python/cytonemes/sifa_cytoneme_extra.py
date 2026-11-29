"""SIFa omega site: v783 masks of the selected SIFa roots and of the crosshair fragment on sections z0-1..z0+1 (same 2 um
field as f3r_main_omega_asb.py, FlyWire frame, 16 nm), plus mesh crops within RAD_UM of the site for each root. Producer of data/derived/sifa_cytoneme_omega/extra.json, read by
R/figures/panels_s11_sifa_cytoneme_omega.R (O2 job 807eaa1d).

Usage: python python/cytonemes/sifa_cytoneme_extra.py data/derived/sifa_cytoneme_omega/state_6577461467283456/info.json <out_dir>
Writes seg_<root>_dz<k>.png, mesh_<root>_{v,f}.csv.gz and extra.json into <out_dir>; the masks and meshes belong in
data/cache/sifa_cytoneme_omega/ (gitignored) and extra.json in data/derived/sifa_cytoneme_omega/."""
import json, os, sys
import numpy as np, pandas as pd
from PIL import Image
from cloudvolume import CloudVolume
info = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
roots = [int(r) for l in info["segmentation_layers"] for r in l.get("segments", [])] + [int(info["root_783_at_crosshair"])]
p = np.array(info["position_nm"]); z0 = info["section"]; RAD_UM = 25.0
seg = CloudVolume("precomputed://gs://flywire_v141_m783", mip=0, use_https=True, fill_missing=True, progress=False, bounded=False)
res = np.array(seg.resolution, float); hs = int(round(2.0 * 1000 / res[0] / 2)); sx, sy = int(round(p[0] / res[0])), int(round(p[1] / res[1]))
for k in (-1, 0, 1):
    sg = np.squeeze(np.asarray(seg[sx - hs: sx + hs, sy - hs: sy + hs, z0 + k: z0 + k + 1])).T
    for r in roots:
        Image.fromarray(((sg == r) * 255).astype(np.uint8)).save(f"{out}/seg_{r}_dz{k:+d}.png")
    ids, n = np.unique(sg, return_counts=True); print("dz", k, "top ids", list(zip(ids[np.argsort(-n)][:6].tolist(), np.sort(-n)[:6].tolist())), flush=True)
for r in roots:
    try:
        m = seg.mesh.get(r); m = m[r] if isinstance(m, dict) else m
        v = np.asarray(m.vertices, float); f = np.asarray(m.faces, np.int64).reshape(-1, 3)
        keep = np.all(np.linalg.norm(v[f] - p, axis=2) <= RAD_UM * 1000, axis=1)
        u = np.unique(f[keep]); rm = -np.ones(len(v), np.int64); rm[u] = np.arange(len(u))
        pd.DataFrame(v[u], columns=["x", "y", "z"]).to_csv(f"{out}/mesh_{r}_v.csv.gz", index=False)
        pd.DataFrame(rm[f[keep]] + 1, columns=["a", "b", "c"]).to_csv(f"{out}/mesh_{r}_f.csv.gz", index=False)
        print(r, "mesh", len(v), "crop", len(u), "nearest vertex to site um", round(float(np.min(np.linalg.norm(v - p, axis=1))) / 1000, 3), flush=True)
    except Exception as e:
        print(r, "mesh failed", e, flush=True)
json.dump(dict(roots=[str(r) for r in roots], seg_crop_origin_vx16=[sx - hs, sy - hs], section=z0), open(f"{out}/extra.json", "w"))
