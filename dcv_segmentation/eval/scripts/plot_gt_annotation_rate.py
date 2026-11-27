"""
plot_gt_annotation_rate.py

How densely was each soma ground truth annotated? Annotated voxels per um3 of cell_seg --
raw, with no watershed, no instancing and no size filter, so it cannot inherit a
post-processing choice.

PAIRED: all 49 re-annotated FAFB cutouts are a subset of the original 415, and cell_seg is
identical between rounds (ratio 1.000 on all 49), so v1 -> v2 is the same tissue with only
the annotation redone.

THE FIGURE SHOWS THE PER-CUTOUT MEDIAN, the statistic the original 6.2x FAFB-vs-BANC
figure reported. The POOLED (volume-weighted) rate tells a different story and is printed
to stdout rather than drawn: 12,591 -> 14,164 for FAFB against 7,669 for BANC, i.e. only
+12% from re-annotation, and FAFB ABOVE BANC. Re-annotation added voxels mostly to sparse,
small cutouts, which moves a per-cutout median far more than a volume-weighted mean. Quote
whichever matches the question; do not quote one as if it were both.

  python plot_gt_annotation_rate.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
OUT = os.path.join(HERE, "figures", "soma")

# Validated pair (normal-vision dE 33.6, worst CVD 16.7 against a floor of 8). v1 and v2
# are the same dataset at two annotation rounds, so they share the hue and differ by fill.
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"


def main():
    v1 = pd.read_csv(os.path.join(OUT, "gt_convention_per_cutout.csv"))
    v2 = pd.read_csv(os.path.join(OUT, "gt_convention_per_cutout_v2.csv"))
    a = v1[v1.dataset == "FAFB"].set_index("stack")
    b = v2[v2.dataset == "FAFB"].set_index("stack")
    both = sorted(set(a.index) & set(b.index))
    a, b, bn = a.loc[both], b.loc[both], v2[v2.dataset == "BANC"]

    C = "annot_vox_per_um3"
    med = [float(np.median(x[C])) for x in (a, b, bn)]
    pooled = [x.annot_vox.sum() / x.cell_um3.sum() for x in (a, b, bn)]
    top = max(med)

    fig, ax = plt.subplots(figsize=(6.6, 4.7))
    bars = ax.bar([0, 1, 2], med, 0.56, color=["white", FAFB, BANC],
                  edgecolor=[FAFB, FAFB, BANC], lw=2.0, zorder=3)
    for r, v in zip(bars, med):
        ax.text(r.get_x() + r.get_width() / 2, v + top * 0.02, f"{v:,.0f}",
                ha="center", va="bottom", fontsize=11.5, color=INK, zorder=4)

    def bracket(x0, x1, y, text):
        ax.plot([x0, x0, x1, x1], [y - top * 0.03, y, y, y - top * 0.03],
                color=MUTED, lw=1.1, zorder=4)
        ax.text((x0 + x1) / 2, y + top * 0.015, text, ha="center", va="bottom",
                fontsize=10.5, color=INK, zorder=4)

    bracket(0, 1, top * 1.16, f"re-annotation  ×{med[1] / med[0]:.1f}")
    bracket(1, 2, top * 1.37, f"BANC / FAFB v2  ×{med[2] / med[1]:.2f}")

    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([f"FAFB v1\n(n={len(a)})", f"FAFB v2\nsame {len(b)}",
                        f"BANC\n(n={len(bn)})"], fontsize=10.5, color=INK)
    ax.set_ylabel("annotated voxels / µm³   (median cutout)", fontsize=10, color=MUTED)
    ax.set_ylim(0, top * 1.58)
    ax.set_title("Soma ground-truth annotation rate", fontsize=12.5, color=INK,
                 pad=12, loc="left")
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9.5, length=0)

    fig.tight_layout()
    p = os.path.join(OUT, "gt_annotation_rate_v1_v2_banc.png")
    fig.savefig(p, dpi=170, bbox_inches="tight", facecolor="white")
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")

    t = pd.DataFrame(dict(set=["FAFB v1", "FAFB v2", "BANC"], n=[len(a), len(b), len(bn)],
                          median=np.round(med, 1), pooled=np.round(pooled, 1)))
    t.to_csv(os.path.join(OUT, "gt_annotation_rate.csv"), index=False)
    print(t.to_string(index=False))
    print(f"\ndrawn  (median): re-annotation ×{med[1]/med[0]:.2f}, "
          f"BANC/FAFBv2 ×{med[2]/med[1]:.2f}")
    print(f"NOT drawn (pooled): re-annotation ×{pooled[1]/pooled[0]:.2f}, "
          f"BANC/FAFBv2 ×{pooled[2]/pooled[1]:.2f}")
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
