"""
plot_soma_em_gallery.py

Ten somata per dataset, EM with the cytoplasm mask overlaid, drawn at one physical scale.
The visual companion to the unexplained finding that BANC somata measure ~0.6x FAFB's
cytoplasm volume (median 10.05 vs 16.22 um3) -- a gap that is NOT composition (both
datasets are ~70% optic lobe) and holds inside every region.

EM IS THE POINT. The mask-only gallery could not distinguish a genuinely smaller cell
from a mask that stops early, because there was nothing to compare the mask against.
Here the membrane is visible, so a mask that undershoots real cytoplasm is obvious.

MATCHED ON CELL CLASS, 5 optic_lobe_intrinsic + 5 central_brain_intrinsic per dataset,
each the cutouts nearest THAT dataset's median volume for THAT class. Matching matters:
sampling by overall median would compare BANC's class mix against FAFB's, which is the
confound the figure exists to rule out.

Masks are 64x64x40 nm (FAFB) and 64x64x45 nm (BANC) and EXCLUDE THE NUCLEUS, so the
central hole is expected and is not the mask failing. Both are drawn in the same WINDOW_UM
box around the mask centroid, EM read at the 64 nm mip so one display pixel is one mask
voxel in both datasets.

  python plot_soma_em_gallery.py
"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd, tensorstore as ts, yaml, zarr

# Detector tree (code, ground truth, checkpoints): set DCV_DETECTOR_ROOT.
ROOT = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
# EM volumes: set DCV_FAFB_VOLUMES and DCV_BANC_VOLUMES.
FAFB_VOLUMES = os.environ.get("DCV_FAFB_VOLUMES", "/path/to/fafb_volumes")
BANC_VOLUMES = os.environ.get("DCV_BANC_VOLUMES", "/path/to/banc_volumes")
sys.path.insert(0, f"{ROOT}/inference/pipeline")
from utils import open_tensorstore_vol

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"
WINDOW_UM = 10.0
N_PER_CLASS = 5
CLASSES = ["optic_lobe_intrinsic", "central_brain_intrinsic"]
EM_MIP_XY = 64

DS = {
 "FAFB": dict(
    colour=FAFB, res_z=40,
    em=f"precomputed://{FAFB_VOLUMES}/fafbv14-em-8nm",
    # offsets are PER SCALE: [8192,0,4] at 8 nm -> [1024,0,4] at 64 nm (the info's own
    # 512 nm offset of [128,0,0] confirms the 8192*8/res rule).
    em_off=[1024, 0, 4],
    cache=f"{ROOT}/outputs/metadata/fafb/soma_bbox_cache.parquet",
    somadir=f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_metadata",
    meta=f"{ROOT}/groundtruth/fafb/data_files/fafb_783_meta_with_nucleusmeta.parquet",
    idcol="nucleus_id"),
 "BANC": dict(
    colour=BANC, res_z=45,
    em=f"precomputed://{BANC_VOLUMES}/EM-sharded-8nm-jpegq75/v0",
    em_off=None,
    cache=f"{ROOT}/outputs/metadata/banc/soma_bbox_cache.parquet",
    somadir=f"{ROOT}/outputs/metadata/banc/banc_888_soma_metadata",
    meta=f"{ROOT}/groundtruth/banc/data_files/banc_888_meta_with_nucleusmeta.parquet",
    idcol="nucleus_id"),
}


def pick(cfg):
    """Rows nearest each class's median volume, with extras to skip unreadable masks."""
    c = pd.read_parquet(cfg["cache"])
    c = c[c.soma_voxels > 0].copy()
    c["vol_um3"] = c.soma_vol_nm3 / 1e9
    m = pd.read_parquet(cfg["meta"], columns=[cfg["idcol"], "super_class"])
    m[cfg["idcol"]] = m[cfg["idcol"]].astype("uint64")
    c["nucleus_id"] = c.nucleus_id.astype("uint64")
    d = c.merge(m.drop_duplicates(cfg["idcol"]), on="nucleus_id", how="inner")
    out = []
    for cls in CLASSES:
        g = d[d.super_class == cls]
        if not len(g):
            continue
        med = g.vol_um3.median()
        out.append(g.iloc[(g.vol_um3 - med).abs().argsort()[:N_PER_CLASS * 6]]
                   .assign(cls=cls, class_median=med))
    return pd.concat(out) if out else d.head(0)


def mask_slice(soma_dir):
    """(mask xy slice, z index) at the densest section, or None."""
    p = os.path.join(soma_dir, "masks_v1.zarr")
    if not os.path.isdir(p):
        return None
    z = zarr.open(p, mode="r")
    k = [a for a in z.array_keys() if "soma_mask" in a]
    if not k:
        return None
    m = np.asarray(z[k[0]][:]) > 0
    if not m.any():
        return None
    zc = int(np.argmax(m.sum(axis=(0, 1))))
    return m[:, :, zc], zc


def window(sl, c0, c1, half):
    """Crop sl (axis 0 = X, axis 1 = Y) to a 2*half box centred on (c0, c1)."""
    out = np.zeros((2 * half, 2 * half), sl.dtype)
    a0, a1 = max(c0 - half, 0), min(c0 + half, sl.shape[0])
    b0, b1 = max(c1 - half, 0), min(c1 + half, sl.shape[1])
    out[half - (c0 - a0):half + (a1 - c0), half - (c1 - b0):half + (b1 - c1)] = sl[a0:a1, b0:b1]
    return out


def main():
    ctx = ts.Context({"cache_pool": {"total_bytes_limit": 2_000_000_000}})
    half = int(WINDOW_UM * 1000 / EM_MIP_XY / 2)
    n = 2 * N_PER_CLASS
    fig, ax = plt.subplots(2, n, figsize=(1.55 * n, 3.9))
    rows = []
    for r, (name, cfg) in enumerate(DS.items()):
        em = open_tensorstore_vol(cfg["em"], [EM_MIP_XY, EM_MIP_XY, cfg["res_z"]], ctx,
                                  coord_offset=cfg["em_off"])
        cand = pick(cfg)
        got = 0
        for cls in CLASSES:
            taken = 0
            for _, s in cand[cand.cls == cls].iterrows():
                if taken >= N_PER_CLASS or got >= n:
                    break
                sd = os.path.join(cfg["somadir"], s.soma_dir)
                ms = mask_slice(sd)
                if ms is None:
                    continue
                sl, zi = ms
                # masks_v1.zarr is (X, Y, Z), so axis 0 of this slice is X. Naming these
                # y,x and feeding the x-centroid into the y coordinate read the EM from a
                # TRANSPOSED location -- the overlay then sits on unrelated tissue, which
                # looks merely "ragged" rather than obviously broken.
                mx, my = np.nonzero(sl)
                cx, cy = int(mx.mean()), int(my.mean())
                mw = window(sl, cx, cy, half)
                # mask index -> global nm -> EM voxel at this mip
                gx = int(s.origin_x_nm + (cx - half) * s.res_x_nm) // EM_MIP_XY
                gy = int(s.origin_y_nm + (cy - half) * s.res_y_nm) // EM_MIP_XY
                gz = int(s.origin_z_nm + zi * s.res_z_nm) // cfg["res_z"]
                try:
                    e = np.squeeze(np.asarray(em[gx:gx + 2 * half, gy:gy + 2 * half,
                                                 gz:gz + 1])).astype(np.float32)
                except Exception:
                    e = np.zeros((2 * half, 2 * half), np.float32)
                if e.shape != mw.shape:
                    pad = np.zeros(mw.shape, np.float32)
                    pad[:e.shape[0], :e.shape[1]] = e[:mw.shape[0], :mw.shape[1]]
                    e = pad
                lo, hi = np.percentile(e[e > 0], [1, 99]) if (e > 0).any() else (0, 1)
                rgb = np.dstack([np.clip((e - lo) / max(hi - lo, 1e-6), 0, 1)] * 3)
                col = np.array(matplotlib.colors.to_rgb(cfg["colour"]))
                rgb[mw] = 0.55 * rgb[mw] + 0.45 * col          # mask tint, EM still visible
                a = ax[r, got]
                a.imshow(np.transpose(rgb, (1, 0, 2)), interpolation="nearest")
                a.set_xticks([]); a.set_yticks([])
                for sp in a.spines.values():
                    sp.set_color(GRID)
                a.text(.04, .96, f"{s.vol_um3:.1f} µm³", transform=a.transAxes,
                       fontsize=8, color="white", va="top",
                       bbox=dict(boxstyle="round,pad=0.2", fc="#000000aa", ec="none"))
                if r == 0:
                    a.set_title(cls.replace("_intrinsic", "").replace("_", " "),
                                fontsize=7.5, color=MUTED, pad=4)
                rows.append(dict(dataset=name, cls=cls, nucleus_id=int(s.nucleus_id),
                                 vol_um3=float(s.vol_um3)))
                got += 1; taken += 1
        ax[r, 0].set_ylabel(name, fontsize=11, color=cfg["colour"])
        for j in range(got, n):
            ax[r, j].axis("off")

    px = 5000 / EM_MIP_XY                      # 5 um scale bar
    a = ax[1, n - 1]
    a.plot([2 * half * .5, 2 * half * .5 + px], [2 * half * .92] * 2, color="white", lw=2.5)
    a.text(2 * half * .5 + px / 2, 2 * half * .88, "5 µm", ha="center", va="bottom",
           fontsize=7.5, color="white")
    d = pd.DataFrame(rows)
    med = d.groupby("dataset").vol_um3.median()
    fig.suptitle(f"Soma cytoplasm masks on EM, same {WINDOW_UM:.0f} µm window "
                 f"(nucleus excluded) — shown median "
                 f"FAFB {med.get('FAFB', float('nan')):.1f} vs "
                 f"BANC {med.get('BANC', float('nan')):.1f} µm³",
                 fontsize=11, color=INK, x=0.012, ha="left", y=1.0)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "soma_em_gallery_fafb_vs_banc.png")
    fig.savefig(p, dpi=185, bbox_inches="tight", facecolor="white")
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    d.to_csv(p.replace(".png", ".csv"), index=False)
    print(d.groupby(["dataset", "cls"]).vol_um3.agg(["size", "median"]).to_string())
    print(f"\nwrote {p}")


if __name__ == "__main__":
    main()
