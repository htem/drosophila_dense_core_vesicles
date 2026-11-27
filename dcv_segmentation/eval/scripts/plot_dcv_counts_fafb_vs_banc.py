"""
plot_dcv_counts_fafb_vs_banc.py

Every DCV detected on a proofread neuron, FAFB against BANC, split by region and by cell
class. Both sides are v6 models at threshold 0.8, instanced on the same 16 nm grid, and
each is attributed through ITS OWN FULL metadata table (the .feather, 144,837 FAFB /
188,508 BANC neurons) so neither dataset is missing a class the other has.

THE POINT IS THE RIGHT PANEL. On totals BANC leads, but only because it carries a nerve
cord FAFB does not have. Restricted to shared classes almost everything sits on parity --
sensory 1.06x, visual_projection 1.05x, optic_lobe_intrinsic 0.93x. The single real
asymmetry is CENTRAL_BRAIN_INTRINSIC at 0.69x, the large arborous cells whose vesicles sit
far out in neurites, on segments BANC's proofreading has not finished merging. Soma-level
counts, which test the soma MASK and never consult the segmentation, put BANC ahead at
1.10x -- so this is a segmentation-completeness gap, not a vesicle gap.

Palette computed, not eyeballed: normal-vision dE 33.6 (floor 15), worst CVD 29.5
(tritanopia, floor 8). BANC's orange is contrast 3.20 on white, a WARN, so every bar
carries a direct value label rather than relying on colour alone.

  python plot_dcv_counts_fafb_vs_banc.py
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#dcdbd6", "#ffffff"

TOTALS = dict(BANC=225_250_251, FAFB=211_624_826)
REGION = [                       # label, BANC, FAFB
    ("central brain",       120_605_372, 148_962_356),
    ("optic lobe",           43_189_156,  41_585_012),
    ("ventral nerve cord",   61_391_497,           0),
    ("neck connective",               0,  17_616_159),
]
KLASS = [                        # label, BANC, FAFB  (shared classes only)
    ("central brain intrinsic", 94_215_540, 136_028_532),
    ("optic lobe intrinsic",    29_163_991,  31_301_920),
    ("descending",              15_757_868,  11_662_427),
    ("ascending",               13_701_007,   5_444_965),
    ("visual projection",        7_684_346,   7_342_127),
    ("sensory",                  6_771_225,   6_399_955),
    ("motor",                    4_550_074,     539_925),
    ("visual centrifugal",       3_993_423,   6_322_297),
    ("visceral circulatory",     3_204_618,   2_563_723),
    ("glia",                     2_543_230,   3_428_394),
    ("sensory ascending",          986_539,     503_963),
    ("sensory descending",         122_932,      53_693),
]


def M(v):
    return f"{v/1e6:,.1f}M" if v else "—"


def tidy(ax, xgrid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)
    ax.grid(axis="x" if xgrid else "y", color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)


def main():
    fig = plt.figure(figsize=(14.2, 6.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25], wspace=0.42)

    # ---- A: counts by region, grouped bars. 2px surface gap between the pair.
    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(REGION))[::-1]
    h = 0.30                      # thin marks; 2px surface gap between the pair
    for off, col, lab, idx in ((+h/2 + 0.015, BANC, "BANC", 1), (-h/2 - 0.015, FAFB, "FAFB", 2)):
        v = [r[idx] for r in REGION]
        ax.barh(y + off, v, h, color=col, label=lab, zorder=3,
                edgecolor=SURF, linewidth=1.0)
        for yy, vv in zip(y + off, v):
            if vv:
                ax.text(vv + 2.5e6, yy, M(vv), va="center", fontsize=8.5, color=INK)
            else:
                ax.text(1.5e6, yy, "not in this dataset", va="center", fontsize=8,
                        color=MUTED, style="italic")
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in REGION], fontsize=9.5, color=INK)
    ax.set_xlim(0, 1.95e8)
    ax.set_xticks(np.arange(0, 1.9e8, 5e7))
    ax.set_xticklabels([f"{int(t/1e6)}M" for t in np.arange(0, 1.9e8, 5e7)])
    ax.set_xlabel("DCVs detected on proofread neurons", fontsize=9.5, color=MUTED)
    ax.set_title("A   Where the vesicles are", fontsize=11.5, color=INK, loc="left", pad=10)
    tidy(ax)
    ax.legend(frameon=False, fontsize=9.5, loc="lower right", labelcolor=INK)

    # ---- B: BANC/FAFB ratio per shared class, log axis, parity line.
    ax = fig.add_subplot(gs[0, 1])
    rows = sorted(KLASS, key=lambda r: r[1] / r[2])
    y = np.arange(len(rows))
    ratio = np.array([r[1] / r[2] for r in rows])
    size = np.array([r[1] + r[2] for r in rows], float)
    s = 60 + 420 * (size / size.max()) ** 0.5
    ax.axvline(1.0, color=MUTED, lw=1.3, ls=(0, (4, 3)), zorder=2)
    for yy, rr, ss in zip(y, ratio, s):
        ax.plot([1.0, rr], [yy, yy], color=GRID, lw=2.0, zorder=2, solid_capstyle="round")
    ax.scatter(ratio, y, s=s, color=np.where(ratio >= 1, BANC, FAFB),
               edgecolor=SURF, linewidth=1.6, zorder=4)
    for yy, rr in zip(y, ratio):
        ax.text(rr * (1.15 if rr >= 1 else 0.85), yy, f"{rr:.2f}×",
                va="center", ha="left" if rr >= 1 else "right", fontsize=8.5, color=INK)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9.5, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(0.33, 20)
    ax.set_xticks([0.5, 1, 2, 4, 8]); ax.set_xticklabels(["0.5×", "1× parity", "2×", "4×", "8×"])
    ax.set_xlabel("BANC ÷ FAFB  (marker area ∝ total DCVs in that class)",
                  fontsize=9.5, color=MUTED)
    ax.set_title("B   Only central brain is genuinely behind", fontsize=11.5,
                 color=INK, loc="left", pad=10)
    tidy(ax)
    ax.text(0.52, len(rows) - 0.35, "FAFB higher", fontsize=9, color=FAFB, ha="center")
    ax.text(3.6, len(rows) - 0.35, "BANC higher", fontsize=9, color=BANC, ha="center")

    fig.suptitle(
        f"Dense-core vesicles, FAFB vs BANC — v6 models, threshold 0.8, 16 nm   |   "
        f"BANC {TOTALS['BANC']/1e6:.1f}M vs FAFB {TOTALS['FAFB']/1e6:.1f}M total; "
        f"brain only 163.8M vs 190.5M (0.86×)",
        fontsize=12, color=INK, x=0.012, ha="left", y=0.995)
    fig.subplots_adjust(left=0.13, right=0.985, top=0.86, bottom=0.11)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "dcv_counts_fafb_vs_banc.png")
    fig.savefig(p, dpi=185, bbox_inches="tight", facecolor=SURF)
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", facecolor=SURF)
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
