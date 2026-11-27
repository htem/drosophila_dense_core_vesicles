"""
plot_soma_mask_gallery.py

Centre-z slice of one soma mask per super_class, FAFB above BANC, drawn at a COMMON
physical scale. A quick eyeball on why BANC somata measure 0.57x FAFB's volume -- a
difference that is NOT composition (both datasets are ~70% optic lobe) and is consistent
within every region (0.68x central brain, 0.56x optic lobe).

Masks are 64x64x40 nm (FAFB) and 64x64x45 nm (BANC) and exclude the nucleus, so the
central hole is expected. Every panel is cropped to the same WINDOW_UM box around the
mask centroid, so apparent size on the page is real size.

  python plot_soma_mask_gallery.py
"""
import os, glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import zarr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED = "#0b0b0b", "#52514e"
WINDOW_UM = 24.0            # the box every panel shows, in micrometres


def pick(df, idcol, regcol, n_cand=25):
    """Candidates per super_class, nearest that class's median volume first.

    Several, not one: not every soma directory has a masks_v1.zarr, and checking all
    112k/153k directories to find out costs more than just trying the next candidate.
    """
    out = []
    for cls, g in df.groupby(regcol):
        if len(g) < 5 or not isinstance(cls, str):
            continue
        med = g.soma_vol_um3.median()
        out.append(g.iloc[(g.soma_vol_um3 - med).abs().argsort()[:n_cand]])
    return pd.concat(out) if out else df.head(0)


def first_with_mask(df, cls, d_dir):
    """The first candidate of this class whose mask is actually on disk."""
    if cls not in df.index:
        return None, None
    g = df.loc[[cls]]
    for _, r in g.iterrows():
        p = os.path.join(d_dir, f"soma_{int(r.nucleus_id)}")
        if os.path.isdir(os.path.join(p, "masks_v1.zarr")):
            return r, p
    return None, None


def centre_slice(soma_dir, res_xy):
    z = zarr.open(os.path.join(soma_dir, "masks_v1.zarr"), mode="r")
    key = [k for k in z.array_keys() if "soma_mask" in k][0]
    m = np.asarray(z[key][:]) > 0
    if not m.any():
        return None
    zc = int(np.argmax(m.sum(axis=(0, 1))))        # the densest slice, not just the middle
    sl = m[:, :, zc]
    ys, xs = np.nonzero(sl)
    cy, cx = int(ys.mean()), int(xs.mean())
    half = int(WINDOW_UM * 1000 / res_xy / 2)
    out = np.zeros((2 * half, 2 * half), bool)
    y0, y1 = max(cy - half, 0), min(cy + half, sl.shape[0])
    x0, x1 = max(cx - half, 0), min(cx + half, sl.shape[1])
    out[half - (cy - y0):half + (y1 - cy), half - (cx - x0):half + (x1 - cx)] = sl[y0:y1, x0:x1]
    return out


def main():
    fm = pd.read_feather(f"{ROOT}/groundtruth/fafb/data_files/fafb_783_meta.feather")
    fm["rid"] = fm.fafb_783_id.astype("uint64")
    f = pd.read_parquet(f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet")
    f = f[f.soma_vol_um3 > 0].merge(
        fm.drop_duplicates("rid")[["rid", "super_class"]], left_on="fafb_783_id",
        right_on="rid", how="left")
    b = pd.read_parquet(f"{ROOT}/outputs/metadata/banc/banc_888_soma_dcv_density_scores.parquet")
    bm = pd.read_parquet(f"{ROOT}/groundtruth/banc/data_files/banc_888_meta_with_nucleusmeta.parquet",
                         columns=["banc_888_id", "super_class"]).drop_duplicates("banc_888_id")
    b = b[b.soma_vol_um3 > 0].merge(bm, on="banc_888_id", how="left")

    classes = ["central_brain_intrinsic", "optic_lobe_intrinsic", "descending",
               "visual_projection", "sensory", "motor"]
    f = f[f.super_class.isin(classes)]
    b = b[b.super_class.isin(classes)]
    fs = pick(f, "fafb_783_id", "super_class").set_index("super_class")
    bs = pick(b, "banc_888_id", "super_class").set_index("super_class")
    classes = [c for c in classes if c in fs.index or c in bs.index]

    fig, ax = plt.subplots(2, len(classes), figsize=(2.3 * len(classes), 5.4))
    if len(classes) == 1:
        ax = ax.reshape(2, 1)
    for j, cls in enumerate(classes):
        for i, (df, d_dir, res, col, lab) in enumerate((
                (fs, f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_metadata", 64, FAFB, "FAFB"),
                (bs, f"{ROOT}/outputs/metadata/banc/banc_888_soma_metadata", 64, BANC, "BANC"))):
            a = ax[i, j]
            a.set_xticks([]); a.set_yticks([])
            for s in a.spines.values():
                s.set_color("#dcdbd6")
            r, p = first_with_mask(df, cls, d_dir)
            if r is None:
                a.text(.5, .5, "no mask", ha="center", va="center", color=MUTED,
                       fontsize=9, transform=a.transAxes)
                continue
            sl = centre_slice(p, res)
            if sl is None:
                a.text(.5, .5, "no mask", ha="center", va="center", color=MUTED,
                       fontsize=9, transform=a.transAxes); continue
            rgb = np.ones(sl.shape + (3,))
            rgb[sl] = matplotlib.colors.to_rgb(col)
            a.imshow(rgb, interpolation="nearest")
            a.text(.03, .97, f"{r.soma_vol_um3:.1f} µm³", transform=a.transAxes,
                   fontsize=8.5, color=INK, va="top")
            if j == 0:
                a.set_ylabel(lab, fontsize=11, color=INK)
        ax[0, j].set_title(cls.replace("_", "\n"), fontsize=8.5, color=INK, pad=6)
    # scale bar, 5 um, on the last panel
    px = 5000 / 64
    a = ax[1, -1]
    n = int(WINDOW_UM * 1000 / 64)
    a.plot([n * .62, n * .62 + px], [n * .93, n * .93], color=INK, lw=2.5)
    a.text(n * .62 + px / 2, n * .90, "5 µm", ha="center", va="bottom", fontsize=8, color=INK)
    fig.suptitle(f"Soma masks, centre slice, same {WINDOW_UM:.0f} µm window "
                 f"(nucleus excluded)", fontsize=12, color=INK, x=0.012, ha="left", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "soma_mask_gallery_fafb_vs_banc.png")
    fig.savefig(p, dpi=170, bbox_inches="tight", facecolor="white")
    print(f"wrote {p}")
    for cls in classes:
        rf, _ = first_with_mask(fs, cls, f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_metadata")
        rb, _ = first_with_mask(bs, cls, f"{ROOT}/outputs/metadata/banc/banc_888_soma_metadata")
        fv = rf.soma_vol_um3 if rf is not None else np.nan
        bv = rb.soma_vol_um3 if rb is not None else np.nan
        print(f"  {cls:<26} FAFB {fv:7.2f}  BANC {bv:7.2f}  um3")


if __name__ == "__main__":
    main()
