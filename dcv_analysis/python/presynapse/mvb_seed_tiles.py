#!/usr/bin/env python3
"""Tiles for cell_dcv_s11_mvb_candidate_banc (R/figures/panels_mvb_candidate.R): candidate multivesicular bodies (MVBs) in BANC
neurosecretory cells that the mitochondria model labels as mitochondria (claude-science, ASB 2026-11-12).

Inputs (O2, O2 script mvb_mito_pool.py, job 125d0d2c): seed_crop.npz (EM 4 nm, flat v888 segmentation 16 nm, mitochondria
segmentation 16 nm, 3.2 um x 27 sections around ASB's seed), positives_crops.npz (1.2 um x 13 sections around each of ASB's
candidates), positives_features.csv.
Row 1: the seed, six consecutive sections (SEED_Z). Row 2: one section (the clicked one) of six of ASB's other candidates
(ROW2, chosen for clarity by eye before any blind scoring; 4 IPC-hosted examples have visible intraluminal vesicles).
EM is mean-pooled 2 x 2 to 8 nm, 800 nm field (100 px), contrast 0.5-99.5th percentile of each crop. Edges are 1 px at 8 nm.
Host = the segment covering most of a 1-4 px (16 nm) ring around the body's own segment (each body is its own segment); its
outline is drawn with enclosed segments filled, so only the cell boundary shows.

  python python/presynapse/mvb_seed_tiles.py --o2 <dir with the O2 outputs> --out data/derived/mvb_candidate/seed_tiles
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from PIL import Image

SEED_BODY = 720575941473426967
SEED_Z = list(range(3837, 3843))
SEED_MITO_NEIGHBOUR = 25949237      # the lamellar mitochondrion below-left of the seed body (model-labelled)
ROW2 = ["5569812411973632", "4572415980470272", "4524746406887424", "6154914263203840", "5746093774602240", "5521946209419264"]
NPX = 100                            # 8 nm px -> 800 nm


def ring_host(s2, body):
    b = s2 == body
    ring = ndi.binary_dilation(b, iterations=4) & ~ndi.binary_dilation(b, iterations=1)
    v = s2[ring]; v = v[(v > 0) & (v != body)]
    if not len(v):
        raise RuntimeError(f"no host ring around {body}")
    u, c = np.unique(v, return_counts=True)
    return u[np.argmax(c)], float(c.max() / c.sum())


def edge(m):
    return m & ~ndi.binary_erosion(m)


def to8(e4):
    n = e4.shape[0] // 2
    return e4.reshape(n, 2, n, 2, *e4.shape[2:]).mean(axis=(1, 3))


def up2(a):
    return np.kron(a, np.ones((2, 2) + (1,) * (a.ndim - 2), a.dtype))


def save(a, f):                      # a is [x, y]; the PNG is rows = y
    Image.fromarray(np.ascontiguousarray(a.T)).save(f)


def tile(e8, s8, m8, k, body, host, mito_body, out, stem, lo, hi, mito_neigh=None):
    c = e8.shape[0] // 2; h = NPX // 2; sl = (slice(c - h, c + h), slice(c - h, c + h), k)
    em = np.clip((e8[sl] - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
    save(em, os.path.join(out, f"{stem}_em.png"))
    hm = ndi.binary_fill_holes(s8[sl] == host)          # the cell outline only: enclosed segments (the body, organelles) filled
    save(edge(hm).astype(np.uint8) * 255, os.path.join(out, f"{stem}_host.png"))
    mm = (m8[sl] == mito_body) if mito_body else np.zeros_like(em, bool)
    save(edge(mm).astype(np.uint8) * 255, os.path.join(out, f"{stem}_mito.png"))
    b = s8[sl] == body
    row = dict(em=f"{stem}_em.png", host=f"{stem}_host.png", mito=f"{stem}_mito.png", mito_any=bool(mm.any()),
               body_x=np.nan, body_y=np.nan, body_r=np.nan, mito_x=np.nan, mito_y=np.nan, mito_r=np.nan, body_px8=int(b.sum()))
    if b.any():
        xy = np.argwhere(b).mean(0)
        row.update(body_x=xy[0] / NPX, body_y=xy[1] / NPX, body_r=np.sqrt(b.sum() / np.pi) / NPX)
    if mito_neigh is not None:
        q = m8[sl] == mito_neigh
        if q.any():
            xy = np.argwhere(q).mean(0)
            row.update(mito_x=xy[0] / NPX, mito_y=xy[1] / NPX, mito_r=np.sqrt(q.sum() / np.pi) / NPX)
    return row


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--o2", required=True); ap.add_argument("--out", required=True)
    A = ap.parse_args(); os.makedirs(A.out, exist_ok=True)
    S = np.load(os.path.join(A.o2, "seed_crop.npz"))
    z0 = int(S["origin_vox4"][2])
    e8 = to8(S["em4"].astype(np.float32)); s8 = up2(S["seg16"]); m8 = up2(S["mito16"])
    lo, hi = np.percentile(e8, [0.5, 99.5])
    host, hf = ring_host(S["seg16"][:, :, SEED_Z[2] - z0], np.uint64(SEED_BODY))
    assert int(host) == 720575941470714891, host
    rows = []
    for j, z in enumerate(SEED_Z):
        r = tile(e8, s8, m8, z - z0, np.uint64(SEED_BODY), host, 25938780, A.out, f"seed_z{z}", lo, hi, SEED_MITO_NEIGHBOUR)
        rows.append(dict(row=1, col=j + 1, z=z, state="5089650457182208", label=f"z {z}", **r))
    P = pd.read_csv(os.path.join(A.o2, "positives_features.csv"), dtype={"state": str, "seg_at_point": str})
    C = np.load(os.path.join(A.o2, "positives_crops.npz"))
    for j, st in enumerate(ROW2):
        p = P[P.state == st].iloc[0]
        e8p = to8(C[f"em4_{st}"].astype(np.float32)); s16 = C[f"seg16_{st}"]; s8p = up2(s16); m8p = up2(C[f"mito16_{st}"])
        lo2, hi2 = np.percentile(e8p, [0.5, 99.5])
        k = s16.shape[2] // 2
        body = np.uint64(int(p.seg_at_point)); hst, _ = ring_host(s16[:, :, k], body)
        mid = int(p.mito_id) if int(p.mito_id) > 0 else None
        r = tile(e8p, s8p, m8p, k, body, hst, mid, A.out, f"pos_{st}", lo2, hi2)
        rows.append(dict(row=2, col=j + 1, z=int(p.z), state=st, label=chr(ord("i") + j), host_root_id=str(hst), **r))
    T = pd.DataFrame(rows); T["field_nm"] = NPX * 8
    T.to_csv(os.path.join(A.out, "seed_tiles.csv"), index=False)
    with open(os.path.join(A.out, "seed_summary.txt"), "w") as f:
        f.write(f"Seed host (ring around the body's own segment, z {SEED_Z[2]}): {host} (share of ring {hf:.2f}).\n")
        f.write(f"Seed body sections with its segment: {', '.join(str(z0 + k) for k in np.nonzero((S['seg16'] == np.uint64(SEED_BODY)).any(axis=(0, 1)))[0])}; "
                f"mitochondria-model object 25938780 sections: {', '.join(str(z0 + k) for k in np.nonzero((S['mito16'] == 25938780).any(axis=(0, 1)))[0])}.\n")
        for _, r in T[T.row == 2].iterrows():
            p = P[P.state == r.state].iloc[0]
            f.write(f"Row 2 {r.col}: ASB state {r.state}, voxel ({p.x4}, {p.y4}, {p.z}) at 4 x 4 x 45 nm; host {r.host_root_id}; "
                    f"body segment {p.seg_at_point}; model object {int(p.mito_id) if int(p.mito_id) else 'none within 256 nm'}.\n")
    print(T[["row", "col", "z", "state", "mito_any", "body_px8", "body_r", "mito_x"]].to_string())


if __name__ == "__main__":
    main()
