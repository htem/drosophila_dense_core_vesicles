"""Overview EM of DCV clusters: whole cell bodies with a boxed high-power view, and terminal fields (Figure S1).

Shows how DCVs cluster in a cell body or a terminal, which low-power views and small crops cannot.

Raw EM only (no detection overlay), so the reader sees the tissue as it is. One section per field:
  - row 1: a whole cell body, field CELL_FIELD_UM across at 16 nm/px, nucleus in view, with a white box;
  - row 2: the boxed region at 8 nm/px (ZOOM_UM across);
  - row 3 (TERMINALS, if set): a TERM_W_UM x TERM_H_UM field at 8 nm/px on a DCV-packed varicosity. Sites are DGI's
    densest off-cell-body clusters of whole-cell detections (3 um bins, > 20 um from the cell body), found on O2 by
    O2 script s1_term_clusters.py (output dcv_ssl/s1_overview_em/term_clusters.csv); the centres below are those clusters' means in FlyWire nm, shifted by eye
    onto the varicosity in the FAFB14 EM. The same search found no clean varicosity for the other three types
    (IPC and DMS clusters lie in axon tracts; BANC EN27X010 sites in nerve-cord neuropil without packed terminals).
Centres are cell-body positions: FAFB from data/derived/dcv_appearance/fafb_exemplar_em_coords.csv (FAFB14 nm) or, for m_NSC_DILP,
data/derived/dcv_appearance/ssl_soma_positions_fafb.csv (FlyWire nm; the ~0.7 um FlyWire-to-FAFB14 offset only shifts the frame); BANC
from data/derived/dcv_appearance/banc_exemplar_em_coords.csv. Sections were chosen by eye for a visible nucleus (contact sheets at
-3..+3 um). EM read over HTTPS with cloudvolume, so this runs locally.

    python3 python/em_panels/build_overview_em_panel.py
Output: figures/figure_1/links/soma_dcv_em_overview_combined{,_main}.{png,pdf} + .labs.tsv
"""
import os, shutil, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/
from common.plot_style import use_house_style  # noqa: E402
use_house_style()   # python/matplotlibrc, the house font
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
from cloudvolume import CloudVolume

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from em_panels.em_card import draw_card, strip_fig_w, TEXT_FONTSIZE, PAGE_W

SRC = {"fafb": "precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe",
       "banc": "precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0"}
CELL_FIELD_UM = 18.0     # whole cell body field
ZOOM_UM = 2.4            # boxed high-power view
TERM_W_UM, TERM_H_UM = 4.0, 2.0   # terminal field, 2:1 so the row costs half a row of height
OUT = "figures/figure_1/links/soma_dcv_em_overview_combined"

# label, dataset, cell type, x, y, z (nm, EM space), zoom centre as fractions of the cell field (x right, y down)
CELLS = [
    ("insulin-producing cell",  "fafb", "m_NSC_DILP", 526766, 99200, 67980, (0.63, 0.38)),
    ("DGI",                     "fafb", "DGI",        711095, 193240, 85360, (0.55, 0.70)),
    # DH44 neurosecretory cell in BANC (ASB 2026-12-08): v888 root 720575941575210761 (m_NSC_DH44, left), the section of
    # ASB's example field (BANC voxel 122105, 20384, 5437 at 4 x 4 x 45 nm). Its cell body holds large pale
    # membrane-bound compartments read as dilated endoplasmic reticulum; the box takes some with DCVs beside them. The
    # FAFB DH44 cell shown until then (720575940635861146; 543260, 96668, 68680) has none over +-3 um.
    ("DH44 neurosecretory cell", "banc", "m_NSC_DH44", 488420, 81536, 244665, (0.554, 0.394)),
    ("EN27X010",                "banc", "EN27X010",   502245, 707260, 120885, (0.48, 0.64)),
]
# label, dataset, cell type, x, y, z of the terminal field centre (filled from term_clusters.csv; empty = no row 3)
TERMINALS = [
    ("DGI, 60 µm from cell body",  "fafb", "DGI", 658672 - 960, 163783 - 160, 80566),
    ("DGI, 250 µm",                "fafb", "DGI", 475215 - 640, 152454 + 400, 158318),
    ("DGI, 165 µm",                "fafb", "DGI", 565730 - 300, 142146 - 300, 145673),
    ("DGI, 216 µm",                "fafb", "DGI", 512377,       136558 + 600, 147960),
]

_ink = [pe.withStroke(linewidth=1.6, foreground="black")]


def em(ds, cx, cy, z, field_um, mip, field_h_um=None):
    cv = CloudVolume(SRC[ds], mip=mip, use_https=True, progress=False, fill_missing=True, bounded=False)
    r = cv.mip_resolution(mip)
    h = int(round(field_um * 1000 / r[0] / 2))
    hy = int(round((field_h_um or field_um) * 1000 / r[1] / 2))
    x0, y0, zz = int(cx / r[0]), int(cy / r[1]), int(z / r[2])
    img = np.asarray(cv[x0 - h:x0 + h, y0 - hy:y0 + hy, zz:zz + 1])[..., 0, 0].T.astype(float)
    lo, hi = np.percentile(img[img > 0], [0.5, 99.5]) if (img > 0).any() else (0, 255)
    return np.clip((img - lo) / max(hi - lo, 1), 0, 1)


def bar(ax, field_um, bar_um, label, y=0.94):
    w = bar_um / field_um
    ax.plot([0.95 - w, 0.95], [y] * 2, "-", c="w", lw=1.6, path_effects=_ink, transform=ax.transAxes, zorder=5)
    ax.text(0.95 - w / 2, y - 0.025 * (2 if y < 0.9 else 1), label, color="w", ha="center", va="top", fontsize=TEXT_FONTSIZE,
            path_effects=_ink, transform=ax.transAxes, zorder=5)


def main():
    n = len(CELLS)
    rows = 2 + (1 if TERMINALS else 0)
    fig_w = strip_fig_w(PAGE_W)
    gap = 0.03
    ax_w = fig_w / (n + (n - 1) * gap)
    hr = [1, 1] + ([TERM_H_UM / TERM_W_UM] if TERMINALS else [])
    fig_h = ax_w * (sum(hr) + (rows - 1) * gap)
    fig, axes = plt.subplots(rows, n, figsize=(fig_w, fig_h), dpi=300, squeeze=False,
                             gridspec_kw=dict(height_ratios=hr))
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0, wspace=gap, hspace=gap / (sum(hr) / rows))
    for j, (label, ds, ct, x, y, z, (fx, fy)) in enumerate(CELLS):
        print("cell", ct, flush=True)
        a, b = axes[0, j], axes[1, j]
        a.imshow(em(ds, x, y, z, CELL_FIELD_UM, 1), cmap="gray", vmin=0, vmax=1, extent=(0, 1, 1, 0))
        zf = ZOOM_UM / CELL_FIELD_UM
        a.add_patch(Rectangle((fx - zf / 2, fy - zf / 2), zf, zf, fill=False, ec="w", lw=1.2,
                              path_effects=_ink, zorder=4))
        draw_card(a, f"{label} ({ds.upper()})")
        bar(a, CELL_FIELD_UM, 2, "2 µm")
        zx = x + (fx - 0.5) * CELL_FIELD_UM * 1000
        zy = y + (fy - 0.5) * CELL_FIELD_UM * 1000
        b.imshow(em(ds, zx, zy, z, ZOOM_UM, 0), cmap="gray", vmin=0, vmax=1, extent=(0, 1, 1, 0))
        bar(b, ZOOM_UM, 0.5, "500 nm")
        if j == 0:
            for ax_, txt in ((a, "cell body"), (b, "boxed region")):
                ax_.text(0.02, 0.98, txt, transform=ax_.transAxes, color="w", ha="left", va="top",
                         fontsize=TEXT_FONTSIZE, path_effects=_ink, zorder=6)
    for j in range(n):
        if rows == 3:
            c = axes[2, j]
            if j < len(TERMINALS):
                label, ds, ct, x, y, z = TERMINALS[j]
                print("terminal", ct, flush=True)
                c.imshow(em(ds, x, y, z, TERM_W_UM, 0, TERM_H_UM), cmap="gray", vmin=0, vmax=1, extent=(0, 1, 1, 0),
                         aspect="auto")
                draw_card(c, f"{label} ({ds.upper()})")
                bar(c, TERM_W_UM, 0.5, "500 nm", y=0.88)
                if j == 0:
                    c.text(0.02, 0.96, "varicosities", transform=c.transAxes, color="w", ha="left", va="top",
                           fontsize=TEXT_FONTSIZE, path_effects=_ink, zorder=6)
    for ax_ in axes.ravel():
        ax_.set_xticks([]); ax_.set_yticks([])
        for s in ax_.spines.values():
            s.set_visible(False)
        if not ax_.images:
            ax_.set_visible(False)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=300, facecolor="white")
        shutil.copyfile(f"{OUT}.{ext}", f"{OUT}_main.{ext}")
    cells = "; ".join(f"{l} ({ct}, {ds.upper()})" for l, ds, ct, *_ in CELLS)
    terms = "; ".join(f"{l} ({ct}, {ds.upper()})" for l, ds, ct, *_ in TERMINALS)
    with open(f"{OUT}.labs.tsv", "w") as fh:
        fh.write("field\ttext\n")
        fh.write("title\tDense core vesicles in whole cell bodies and terminals, at low and high power\n")
        fh.write("subtitle\tRaw EM, one section per field, no detection overlay. Top: a whole cell body, "
                 f"{CELL_FIELD_UM:g} um across (16 nm per pixel); white box, the region shown below at 8 nm per pixel "
                 f"({ZOOM_UM:g} um across). Cells: {cells}."
                 + (f" Bottom: DCV-packed varicosities of DGI in the neuropil ({TERM_W_UM:g} x {TERM_H_UM:g} um, 8 nm per pixel), "
                    f"at its densest clusters of detections away from its cell body; cards give the distance: {terms}."
                    if TERMINALS else "")
                 + " Scale bars 2 um and 500 nm.\n")
    print(f"wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
