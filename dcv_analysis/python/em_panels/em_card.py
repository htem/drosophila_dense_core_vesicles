"""Shared drawing helpers for the EM strips of figure 1 and S1: the white name-card, the 1xN strip
geometry, and the density-order arrow. Imported by build_soma_em_panel.py and build_presyn_em_panel.py
so the grids look identical.

Names go in an opaque white card ON the image, bottom-aligned, rather than as titles
above it: this saves page height, and outlined text is illegible over mottled EM.
"""

from __future__ import annotations

import matplotlib

# House font: Helvetica, as every R panel, not matplotlib's DejaVu Sans. Where no Helvetica file exists,
# matplotlib falls through to Nimbus Sans (URW's metric-compatible Helvetica, /usr/share/fonts/urw-base35).
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Helvetica", "Nimbus Sans", "Arial", "DejaVu Sans"]
matplotlib.rcParams["pdf.fonttype"] = 42

#: 6 pt on the page (the house floor) at PANEL_SCALE 0.625: every text in the EM strips is at least this
TEXT_FONTSIZE = 6 / 0.625
CARD_FONTSIZE = TEXT_FONTSIZE
CARD_ALPHA = 0.92      # not 1.0: a hair of translucency stops it reading as a torn-out hole
CARD_PAD = 0.22


def draw_card(ax, text: str, fontsize: float = CARD_FONTSIZE) -> None:
    """Draw `text` in a white card at the BOTTOM of `ax`, inset from the frame (axes coordinates)."""
    ax.text(
        0.5, 0.015, text,
        transform=ax.transAxes,
        ha="center", va="bottom",
        fontsize=fontsize, color="#1A1A1A", linespacing=1.15,
        bbox=dict(boxstyle=f"square,pad={CARD_PAD}", facecolor="white",
                  edgecolor="none", alpha=CARD_ALPHA),
        zorder=6,
    )


# ---- 1xN strip geometry + the density-order arrow ------------------------------------------
# One row per grid, columns ordered by somatic DCV density (highest left), an arrow naming the
# decrease. The strip above the images carries the arrow and is the white ground the page's panel
# tag lands on; the arrow's ink also stops assemble_manuscript.R's image_trim removing the strip.

STRIP_IN = 0.38     # saved inches reserved above the images for the arrow + the page tag

# Strips sharing a page must be saved at the same width, or a cell type's column stops aligning.
PAGE_W = 6.85          # assemble_manuscript.R's PAGE_W -- Neuron/Cell Press, never 7.5
PANEL_SCALE = 0.625    # assemble_manuscript.R's PANEL_SCALE
GUTTER_L_PT = 8        # assemble_manuscript.R's GUTTER_L_PT: every cell gives this up to the panel letter


def strip_fig_w(slot_in: float) -> float:
    """Saved width for a strip occupying `slot_in` page inches: (slot - letter gutter) / PANEL_SCALE,
    so it draws at the house text scale."""
    return (slot_in - GUTTER_L_PT / 72) / PANEL_SCALE


STRIP_FIG_W = strip_fig_w(6 / 12 * PAGE_W)   # figure S1's extrasynaptic strip, alone on its row


def sig2(v: float) -> str:
    """`v` to two significant figures, trailing zero kept, half rounded up ("0.0765" -> "0.077", "0.0197" -> "0.020")."""
    from decimal import Decimal, ROUND_HALF_UP
    d = Decimal(repr(float(v)))
    r = d.quantize(Decimal(1).scaleb(d.adjusted() - 1), rounding=ROUND_HALF_UP)
    if r.adjusted() > d.adjusted():                    # rounding carried a digit (0.00999 -> 0.0100): one place fewer
        r = r.quantize(Decimal(1).scaleb(r.adjusted() - 1), rounding=ROUND_HALF_UP)
    return f"{r:f}"


def em_strip_figure(n: int, fig_w: float = STRIP_FIG_W, strip_in: float = STRIP_IN,
                    bottom_in: float = 0.02, wspace: float = 0.03):
    """One row of `n` SQUARE image axes with an empty strip above for the arrow -> (fig, axes).

    The height makes each axes box exactly square, so imshow does not letterbox. Margins are already
    applied: callers must not call subplots_adjust again.
    """
    import numpy as np
    import matplotlib.pyplot as plt
    left, right = 0.005, 0.995
    ax_w_in = fig_w * (right - left) / (n + (n - 1) * wspace)
    fig_h = ax_w_in + strip_in + bottom_in
    fig, axes = plt.subplots(1, n, figsize=(fig_w, fig_h), dpi=300)
    fig.subplots_adjust(left=left, right=right, wspace=wspace,
                        top=1 - strip_in / fig_h, bottom=bottom_in / fig_h)
    return fig, np.atleast_1d(axes).ravel()


def draw_density_arrow(fig, axes, label: str = "cell body DCV density",
                       fontsize: float = TEXT_FONTSIZE) -> None:
    """Thin left-to-right arrow (high -> low) in the strip above the images.

    The arrow runs from the left edge of the first image to the right edge of the last one; "high" sits at
    its left end, "low" at its right end and the label midway.
    """
    from matplotlib.patches import FancyArrowPatch
    p0, p1 = axes[0].get_position(), axes[-1].get_position()
    top = max(p0.y1, p1.y1)
    strip = 1 - top
    y_arrow = top + 0.26 * strip
    y_text = top + 0.42 * strip
    x0 = p0.x0
    x1 = p1.x1
    lw = 0.9
    # The shaft's round cap reaches half a line width past its tail: start it that far in, so its ink ends on the image edge.
    cap = lw / 2 / 72 / fig.get_figwidth()
    fig.add_artist(FancyArrowPatch((x0 + cap, y_arrow), (x1, y_arrow),
                                   transform=fig.transFigure, arrowstyle="-|>",
                                   mutation_scale=7, lw=lw, color="black",
                                   shrinkA=0, shrinkB=0))
    fig.text((x0 + x1) / 2, y_text, label, ha="center", va="bottom",
             fontsize=fontsize, color="black")
    fig.text(x0, y_text, "high", ha="left", va="bottom", fontsize=fontsize, color="black")
    fig.text(x1, y_text, "low", ha="right", va="bottom", fontsize=fontsize, color="black")


