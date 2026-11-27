"""
plot_s1d_soma_model_metrics.py

PROPOSAL for figure S1(d) of the dcv manuscript: the somatic DCV detector scored against
its own ground truth.

Why it is proposed. Figure 1 and figure S1 between them carry WHERE the ground truth came
from (S1a-c) and an INDEPENDENT human review of the predictions (S1d, e) -- but no
agreement with the annotations themselves. The only detector performance number anywhere
on figure 1 belongs to the CELL model, while panels 1c, 1d, 1f, 1g and 1j-n all rest on
the SOMA model.

This is a PYTHON MOCK of an R panel, so it can be shown before anyone commits to the
build. The real panel is R (R/figures/panels_soma_dcv_model_metrics.R in the dcv repo)
because every other panel on the page is; this script exists only to render the same
design for discussion. Everything below mirrors theme_paper():

  base_size 11, Helvetica; panels are placed at PANEL_SCALE = 0.625, so a size authored
  here is multiplied by 0.625 before a reader sees it. The repo's targets are 6 pt axis
  text and 7 pt axis titles DRAWN, i.e. 9.6 pt and 11.2 pt authored -- which is why the
  type looks oversized in this preview and is correct on the page.
  No gridlines (ASB), L-shaped grey20 axes at 0.4 mm, white ground, legend at the bottom.
  Colours from settings/paper_colours.csv: fafb #FC1707, banc #2a5f75.

Saved at 6/12 * PAGE_W / 0.625 = 5.48 in wide, the slot it is proposed for.

    python plot_s1d_soma_model_metrics.py
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# theme_paper() asks for Helvetica. It is not installed here; Nimbus Sans is the
# metric-compatible URW clone, so the mock matches the R panel's metrics closely.
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Helvetica", "Nimbus Sans",
                                          "Liberation Sans", "DejaVu Sans"]

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
DCV = os.path.normpath(os.path.join(HERE, "..", "..", "dcv"))
OUT = os.path.join(HERE, "figures", "soma", "dcv_proposal")

PAGE_W, PANEL_SCALE = 6.85, 0.625
W = 6 / 12 * PAGE_W / PANEL_SCALE          # 5.48 in -- the slot it is proposed for
H = 4.0                                    # a PR plot wants a near-square panel

FAFB, BANC = "#FC1707", "#2a5f75"          # settings/paper_colours.csv
AX = "#333333"          # R grey20
# theme_paper() sizes, AUTHORED (drawn pt / 0.625)
PT_TITLE, PT_SUB, PT_AXTITLE, PT_AXTEXT = 12.1, 9.9, 11.2, 9.6
# ggplot linewidth is MILLIMETRES, matplotlib lw is POINTS: 0.4 mm = 1.13 pt
LW = 0.4 * 72 / 25.4


def house(ax):
    """theme_paper(): no grid, L-shaped grey20 axes, no panel border."""
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AX)
        ax.spines[s].set_linewidth(LW)
    ax.tick_params(colors=AX, labelsize=PT_AXTEXT, width=LW, length=3, pad=2)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_color("black")
    ax.grid(False)
    ax.set_facecolor("white")


def main():
    met = pd.read_csv(os.path.join(DCV, "data", "soma_dcv_model_metrics.csv"))
    pr = pd.read_csv(os.path.join(DCV, "data", "soma_dcv_model_pr_curve.csv"))
    cols = {"FAFB": FAFB, "BANC": BANC}

    for stripped in (False, True):
        fig, ax = plt.subplots(figsize=(W, H), facecolor="white")
        for ds in ("FAFB", "BANC"):
            c = cols[ds]
            d = pr[pr.dataset == ds].sort_values("threshold")
            ax.plot(d.recall, d.precision, color=c, lw=1.0, zorder=2)
            v = met[(met.dataset == ds) & (met.level == "voxel")].iloc[0]
            i = met[(met.dataset == ds) & (met.level == "instance")].iloc[0]
            ax.plot(v.recall, v.precision, marker="o", ms=5, color=c, zorder=4,
                    markeredgecolor="white", markeredgewidth=0.6)
            ax.plot(i.recall, i.precision, marker="s", ms=5, mfc="none", mec=c,
                    mew=1.0, zorder=4)
        # AP, operating point and the marker key all in one block inside the axes.
        # An external bottom legend (theme_paper's default position) collided with the
        # x-axis title at this aspect; on the page the panel is 3.4 in wide and there is
        # no room below it either.
        y = 0.38
        for ds in ("FAFB", "BANC"):
            v = met[(met.dataset == ds) & (met.level == "voxel")].iloc[0]
            ax.text(0.04, y, f"{ds}   AP {v.average_precision:.2f}   (thr {v.threshold:g},"
                             f" {int(v.n_zarrs)} cutouts)",
                    color=cols[ds], fontsize=PT_AXTEXT, va="center", ha="left")
            y -= 0.085
        y -= 0.025
        ax.plot(0.055, y, marker="o", ms=4.5, color=AX, clip_on=False)
        ax.text(0.095, y, "voxel level", color="black", fontsize=PT_AXTEXT, va="center")
        y -= 0.085
        ax.plot(0.055, y, marker="s", ms=4.5, mfc="none", mec=AX, mew=1.0, clip_on=False)
        ax.text(0.095, y, "object level, 16 nm watershed", color="black",
                fontsize=PT_AXTEXT, va="center")
        house(ax)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xlabel("recall", fontsize=PT_AXTITLE, color="black", labelpad=4)
        ax.set_ylabel("precision", fontsize=PT_AXTITLE, color="black", labelpad=4)
        if not stripped:
            ax.set_title("Somatic detector against its ground truth", fontsize=PT_TITLE,
                         fontweight="bold", color="black", loc="left", pad=6)
        fig.tight_layout()
        tag = "_main" if stripped else ""
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(OUT, f"soma_dcv_model_metrics{tag}.{ext}"),
                        dpi=300, facecolor="white", bbox_inches="tight")
        plt.close(fig)

    # the sidecar the R build would write; the stripped text belongs in the legend
    v = {d: met[(met.dataset == d) & (met.level == "voxel")].iloc[0] for d in ("FAFB", "BANC")}
    i = {d: met[(met.dataset == d) & (met.level == "instance")].iloc[0] for d in ("FAFB", "BANC")}
    sub = (f"Voxel-level precision-recall over the probability sweep, each model on its own "
           f"validation cutouts (FAFB {int(v['FAFB'].n_zarrs)}, BANC {int(v['BANC'].n_zarrs)}). "
           f"Filled circle, the deployed threshold; open square, the same checkpoint scored at "
           f"the object level with the deployed 16 nm watershed. "
           + "; ".join(f"{d} voxel P {v[d].precision:.2f} R {v[d].recall:.2f} F1 {v[d].f1:.2f}, "
                       f"object P {i[d].precision:.2f} R {i[d].recall:.2f} F1 {i[d].f1:.2f}"
                       for d in ("FAFB", "BANC"))
           + ". The two ground truths differ several-fold in how densely they mark, so the "
             "datasets are not comparable to each other on this axis.")
    with open(os.path.join(OUT, "soma_dcv_model_metrics.labs.tsv"), "w") as f:
        f.write("key\tvalue\ntitle\tSomatic detector against its ground truth\nsubtitle\t"
                + sub.replace("\t", " ") + "\n")
    print(f"wrote {OUT}/soma_dcv_model_metrics{{,_main}}.{{png,pdf}} + .labs.tsv")
    print(f"  saved {W:.2f} x {H} in -> drawn {W*PANEL_SCALE:.2f} in at slot 6/12")
    print("\n" + sub)


if __name__ == "__main__":
    main()
