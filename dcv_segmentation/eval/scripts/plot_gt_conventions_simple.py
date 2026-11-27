"""
plot_gt_conventions_simple.py

The three-panel version of gt_conventions_fafb_vs_banc.png: how densely each ground truth
marks, and the fact that each model reproduces its own.

The size-rule panel is dropped. It is real -- 17.9% of BANC's annotated objects are under
70 nm against 8.8% of FAFB's -- but median diameters differ by 6% while densities differ
4.2x, so size explains only a sliver of the gap and the panel invited it to be read as
the mechanism. It stays in the three-panel figure for anyone who wants it.

PANEL A IS THE RAW MEASURE and the one to trust first: annotated voxels per um3 of
cell_seg, taken straight off the binary mask with no watershed, no instancing and no
size filter. It cannot inherit a post-processing choice -- the only inputs are the two
masks. It gives 6.2x, against 6.4x for the instanced count in panel B, so the gap is in
what the annotators painted, not in how it was turned into objects.

A voxel is 8x8x40 nm in FAFB and 8x8x45 nm in BANC, so BANC voxels are 12.5% larger and
panel A understates the gap slightly in volume terms. The CSV carries annot_frac, the
same quantity as a dimensionless volume fraction, which removes that: 0.00076 vs 0.00530,
7.0x = 6.2 x 1.125 exactly.

WHAT THE FIGURE DOES NOT SAY, now that the caption is gone. Both GT masks include the
nucleus (hole-filling gains 1.1% of area on BANC, 2.4% on FAFB), so the FAFB-vs-BANC
comparison on the left is like for like. The model bars on the right divide by
soma_mask_64nm instead, which is nucleus-punched, so their denominator is smaller and the
GT bars sit low against them -- read that panel as "close", not as a 5% match.

EVERY ANNOTATED CUTOUT IS COUNTED, including the 69 FAFB ones with zero DCVs. Those are
NEGATIVE EXAMPLES -- somata an annotator marked as having none -- not unfinished work:
each carries a computed dist_transform whose max is 0, which is what the pipeline writes
when there is nothing to transform. Dropping them would have silently restricted FAFB to
its DCV-bearing somata and understated the gap (4.2x instead of 6.4x). Only the 5 cutouts
with no dcv_annot array at all are excluded. BANC has no zero cutouts.

    python plot_gt_conventions_simple.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"
MODEL = {"FAFB": 3.014, "BANC": 13.456}      # central brain, from the density-score tables


def tidy(ax):
    ax.grid(True, color=GRID, lw=0.6, alpha=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=10)


def ecdf(ax, t, col, xlabel, title, badge_xy=(0.04, 0.95)):
    meds = {}
    # The 69 DCV-free FAFB somata are real zeros and a log axis has no place for them, so
    # they are drawn on a floor just left of the smallest non-zero value -- close enough to
    # read as "zero" without giving up six empty decades of axis.
    allv = t[col].dropna().values
    nz = allv[allv > 0]
    floor = nz.min() / 2.5
    has_zero = (allv <= 0).any()
    for lbl, c in (("FAFB", FAFB), ("BANC", BANC)):
        v = t[t.dataset == lbl][col].dropna().values
        x = np.sort(np.maximum(v, floor))
        y = np.arange(1, len(x) + 1) / len(x)
        ax.plot(x, y, color=c, lw=2, label=f"{lbl}   {len(x)} somata",
                solid_capstyle="round")
        meds[lbl] = float(np.median(v))
        ax.axvline(max(meds[lbl], 1e-6), color=c, lw=1, ls=":", alpha=0.9)
    ax.set_xscale("log")
    ax.set_xlim(floor / 1.6, nz.max() * 1.4)
    tidy(ax)
    if has_zero:
        ax.text(floor, -0.055, "0", transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=10, color=MUTED)
    ax.set_xlabel(xlabel, fontsize=10.5, color=MUTED)
    ax.set_title(title, fontsize=12, color=INK, pad=10)
    r = meds["BANC"] / meds["FAFB"]
    fmt = (lambda v: f"{v:,.0f}") if meds["BANC"] > 100 else (lambda v: f"{v:.1f}")
    ax.text(*badge_xy, f"×{r:.1f}", transform=ax.transAxes,
            fontsize=22, color=INK, va="top", fontweight="bold")
    ax.text(badge_xy[0], badge_xy[1] - 0.16,
            f"median {fmt(meds['FAFB'])} vs {fmt(meds['BANC'])}",
            transform=ax.transAxes, fontsize=10, color=MUTED, va="top")
    ax.legend(frameon=False, fontsize=9.5, loc="lower right")
    return meds


def main():
    t = pd.read_csv(os.path.join(OUT, "gt_convention_per_cutout.csv"))
    fig, axes = plt.subplots(1, 3, figsize=(16.4, 4.8), facecolor="white")

    ecdf(axes[0], t, "annot_vox_per_um3",
         "annotated voxels per µm³ of soma",
         "a.  raw annotation, straight off the mask")
    axes[0].set_ylabel("cumulative fraction of somata", fontsize=10.5, color=INK)

    ecdf(axes[1], t, "obj_per_um3",
         "annotated DCVs per µm³ of soma",
         "b.  after instancing, the counted quantity")

    ax = axes[2]
    xs = np.array([0, 1]); w = 0.34
    for k, (lbl, c) in enumerate((("FAFB", FAFB), ("BANC", BANC))):
        gt = t[t.dataset == lbl].obj_per_um3.median()
        ax.bar(xs[k] - w/2 - 0.012, gt, w, color=c, edgecolor="white", linewidth=2)
        ax.bar(xs[k] + w/2 + 0.012, MODEL[lbl], w, facecolor="white", edgecolor=c,
               linewidth=2, hatch="///")
        for xx, vv in ((xs[k] - w/2 - 0.012, gt), (xs[k] + w/2 + 0.012, MODEL[lbl])):
            ax.text(xx, vv + 0.35, f"{vv:.1f}", ha="center", fontsize=11, color=INK)
    ax.set_xticks(xs); ax.set_xticklabels(["FAFB", "BANC"], fontsize=12, color=INK)
    tidy(ax); ax.grid(axis="x", visible=False); ax.set_ylim(0, 15.5)
    ax.set_ylabel("DCVs per µm³ of soma", fontsize=10.5, color=INK)
    ax.set_title("c.  and each model reproduces its own", fontsize=12, color=INK, pad=10)
    ax.legend(handles=[Patch(facecolor=MUTED, edgecolor="white", label="ground truth"),
                       Patch(facecolor="white", edgecolor=MUTED, hatch="///",
                             label="model output")],
              frameon=False, fontsize=10, loc="upper left")

    fig.suptitle("FAFB and BANC soma ground truths encode different rules for what counts "
                 "as a DCV", fontsize=13.5, color=INK, y=1.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    p = os.path.join(OUT, "gt_conventions_fafb_vs_banc_simple.png")
    fig.savefig(p, dpi=200, facecolor="white", bbox_inches="tight")
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
