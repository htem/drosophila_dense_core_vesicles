"""
plot_gt_dataset_summary.py

How much ground truth is there, per dataset? The companion to
gt_conventions_fafb_vs_banc_simple.png, which shows the RATE at which each set was
annotated; this one shows the SIZE of each set and the raw totals that rate is built on.

  python plot_gt_dataset_summary.py       (reads figures/soma/gt_convention_per_cutout.csv,
                                           written by compare_gt_conventions.py)

THE LAST PANEL IS THE POINT OF THE FIGURE. Pooling every voxel and every um3 in a dataset
and dividing once gives 3,218 vs 7,853 voxels/um3, only 2.4x -- against 6.2x for the
median of the per-cutout rates. Both are correct and they answer different questions.
The pooled number is volume-weighted, so FAFB's handful of large, DCV-dense somata carry
it upward while its 69 empty cutouts contribute volume but no voxels; the median treats
each soma as one observation. The per-soma median is the right statistic for "does an
annotator treat a FAFB soma differently from a BANC one", which is the question here, but
the gap between the two is worth stating rather than hiding.

OBJECT SIZE DIFFERS LESS THAN RATE, BUT IT DOES DIFFER -- and the pooled mean hides it.
Total voxels over total objects gives 248 in FAFB and 253 in BANC, which looks like a 2%
match, but that is a MEAN over a heavy-tailed distribution: the medians are 111 and 87
voxels at 8 nm, i.e. FAFB objects are ~28% larger, and median apparent diameter says the
same (92 vs 81 nm). The means agree only because BANC's tail is heavier (mean/median 2.9x
against FAFB's 2.3x), and those tails are clumps the watershed did not split rather than
vesicles -- both means run well over the volume of a sphere of the median diameter (160
and 97 voxels). Quote the medians. A 14% difference in diameter against a 6.2x difference
in rate still leaves rate as the dominant effect, but "the same-sized blob" is wrong.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"


def tidy(ax):
    ax.grid(True, axis="y", color=GRID, lw=0.6, alpha=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=10)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["FAFB", "BANC"], fontsize=11, color=INK)


def bars(ax, vals, title, fmt):
    """One panel: a FAFB bar and a BANC bar, value printed on top."""
    top = max(vals) * 1.28
    for k, (v, c) in enumerate(zip(vals, (FAFB, BANC))):
        ax.bar(k, v, 0.56, color=c, edgecolor="white", linewidth=2)
        ax.text(k, v + top * 0.045, fmt(v), ha="center", fontsize=11.5, color=INK)
    ax.set_ylim(0, top); tidy(ax)
    ax.set_title(title, fontsize=11, color=INK, pad=9)
    r = vals[1] / vals[0] if vals[0] else np.nan
    lead = f"BANC ×{r:.1f}" if r >= 1 else f"FAFB ×{1/r:.1f}"
    ax.text(0.5, 0.955, lead, transform=ax.transAxes, ha="center", va="top",
            fontsize=12.5, color=MUTED, fontweight="bold")


def main():
    t = pd.read_csv(os.path.join(OUT, "gt_convention_per_cutout.csv"))
    g = {l: t[t.dataset == l] for l in ("FAFB", "BANC")}
    V = lambda f: [f(g["FAFB"]), f(g["BANC"])]

    n_cut = V(len)
    n_empty = V(lambda d: int((d.n_obj == 0).sum()))
    vox = V(lambda d: float(d.annot_vox.sum()))
    obj = V(lambda d: float(d.n_obj.sum()))
    vol = V(lambda d: float(d.cell_um3.sum()))
    pooled = [vox[i] / vol[i] for i in (0, 1)]
    med = V(lambda d: float(d.annot_vox_per_um3.median()))

    fig, ax = plt.subplots(1, 5, figsize=(17.2, 4.4), facecolor="white")
    bars(ax[0], n_cut, "soma cutouts annotated", lambda v: f"{v:,.0f}")
    bars(ax[1], vol, "soma volume annotated  (µm³)", lambda v: f"{v:,.0f}")
    bars(ax[2], vox, "annotated voxels, total", lambda v: f"{v/1e6:.2f} M")
    bars(ax[3], obj, "annotated DCV objects, total", lambda v: f"{v:,.0f}")

    # pooled vs median, side by side, because they disagree
    a = ax[4]; w = 0.34
    for k, c in enumerate((FAFB, BANC)):
        a.bar(k - w/2 - 0.012, pooled[k], w, color=c, edgecolor="white", linewidth=2)
        a.bar(k + w/2 + 0.012, med[k], w, facecolor="white", edgecolor=c, linewidth=2,
              hatch="///")
        for xx, vv in ((k - w/2 - 0.012, pooled[k]), (k + w/2 + 0.012, med[k])):
            a.text(xx, vv + 250, f"{vv:,.0f}", ha="center", fontsize=10.5, color=INK)
    a.set_ylim(0, max(pooled + med) * 1.3); tidy(a)
    a.set_title("annotation rate  (voxels per µm³)", fontsize=11, color=INK, pad=9)
    a.text(0.5, 0.955, f"×{pooled[1]/pooled[0]:.1f}  pooled      "
                       f"×{med[1]/med[0]:.1f}  median",
           transform=a.transAxes, ha="center", va="top", fontsize=10.5, color=MUTED,
           fontweight="bold")
    from matplotlib.patches import Patch
    a.legend(handles=[Patch(facecolor=MUTED, edgecolor="white", label="pooled over dataset"),
                      Patch(facecolor="white", edgecolor=MUTED, hatch="///",
                            label="median across somata")],
             frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(0.0, 0.74))

    fig.suptitle("FAFB and BANC soma ground truth", fontsize=13.5, color=INK, y=1.0)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    p = os.path.join(OUT, "gt_dataset_summary_fafb_vs_banc.png")
    fig.savefig(p, dpi=200, facecolor="white", bbox_inches="tight")
    print(f"wrote {p}")

    cols = ["cutouts", "empty_cutouts", "soma_um3", "annot_vox", "n_obj",
            "pooled_vox_per_um3", "median_vox_per_um3", "vox_per_obj"]
    s = pd.DataFrame([[n_cut[i], n_empty[i], vol[i], vox[i], obj[i],
                       pooled[i], med[i], vox[i]/obj[i]] for i in (0, 1)],
                     index=["FAFB", "BANC"], columns=cols)
    s.to_csv(os.path.join(OUT, "gt_dataset_summary.csv"))
    print(s.round(1).to_string())


if __name__ == "__main__":
    main()
