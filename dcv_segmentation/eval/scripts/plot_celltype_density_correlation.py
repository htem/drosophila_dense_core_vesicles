"""
plot_celltype_density_correlation.py

Per-cell-type DCV density, FAFB against BANC, before and after FAFB's cutouts were
re-annotated. Central brain only, because that is where the two connectomes share a
cell-type nomenclature.

THE POINT: re-annotation did not change the RANKING, it changed the SCALE. Spearman was
already 0.83 under v1 -- the old pipeline put the same cell types in the same order, it
just reported every one of them ~4.4x too low. After re-annotation the cloud sits on the
diagonal instead of 4.4x off it, and log-linear r rises 0.82 -> 0.86.

IT OVERSHOOTS. The ratio does not converge on 1.0, it crosses to 0.74 -- FAFB now reads
1.35x denser than BANC by volume fraction. BANC is still running the OLD pipeline, so
part of that is BANC having its own correction still to come.

METRIC IS dcv_density_score = dcv_vol_nm3 / soma_vol_nm3, a dimensionless volume
fraction, which is what the existing cross-dataset script uses. By COUNT density the
comparison goes the other way (BANC 1.46x ahead), because FAFB's detected objects are
larger. Both rest on a soma-volume denominator measured by two different mask pipelines.

Merge keys: FAFB on nucleus_id (fafb_783_id is NOT unique), BANC on banc_888_id.

  python plot_celltype_density_correlation.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures", "soma")
FAFB, BANC = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dcdbd6"
MIN_N = 5          # neurons per cell type, per dataset


def groups(level="cell_type"):
    bd = pd.read_parquet(f"{ROOT}/outputs/metadata/banc/banc_888_soma_dcv_density_scores.parquet")
    bm = pd.read_parquet(f"{ROOT}/groundtruth/banc/data_files/banc_888_meta_with_nucleusmeta.parquet",
                         columns=["banc_888_id", "region", level]).drop_duplicates("banc_888_id")
    B = bm.merge(bd, on="banc_888_id", how="inner")
    B = B[(B.region == "central_brain") & (B.dcv_density_score > 0)]
    gb = B.groupby(level).dcv_density_score.agg(["median", "size"]).rename(
        columns={"median": "banc", "size": "bn"})

    fm = pd.read_parquet(f"{ROOT}/groundtruth/fafb/data_files/fafb_783_meta_with_nucleusmeta.parquet",
                         columns=["nucleus_id", "region", level]).drop_duplicates("nucleus_id")
    fm["nucleus_id"] = fm.nucleus_id.astype("uint64")
    out = {}
    for lab, p in (("v1", "fafb_783_soma_dcv_density_scores.parquet"),
                   ("v2", "fafb_783_soma_dcv_density_scores_reannot_v2.parquet")):
        fd = pd.read_parquet(f"{ROOT}/outputs/metadata/fafb/{p}")
        fd["nucleus_id"] = fd.nucleus_id.astype("uint64")
        F = fm.merge(fd, on="nucleus_id", how="inner")
        F = F[(F.region == "central_brain") & (F.dcv_density_score > 0)]
        gf = F.groupby(level).dcv_density_score.agg(["median", "size"]).rename(
            columns={"median": "fafb", "size": "fn"})
        j = gb.join(gf, how="inner")
        out[lab] = j[(j.bn >= MIN_N) & (j.fn >= MIN_N)]
    return out


def scatter(ax, j, title, col):
    x, y = j.fafb.to_numpy(), j.banc.to_numpy()
    rho, _ = spearmanr(x, y)
    r, _ = pearsonr(np.log10(x), np.log10(y))
    ratio = float(np.median(y / x))
    ax.scatter(x, y, s=16, color=col, alpha=.55, lw=0, zorder=3)
    lo = min(x.min(), y.min()) * 0.7
    hi = max(x.max(), y.max()) * 1.4
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.2, ls=(0, (4, 3)), zorder=2)
    ax.text(hi, hi, " parity", fontsize=8, color=MUTED, va="center", ha="left")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_title(title, fontsize=11, color=INK, pad=10, loc="left")
    ax.set_xlabel("FAFB  —  DCV volume fraction", fontsize=9.5, color=MUTED)
    ax.set_ylabel("BANC  —  DCV volume fraction", fontsize=9.5, color=MUTED)
    ax.text(.035, .965, f"n = {len(j):,} cell types\nSpearman ρ = {rho:.3f}\n"
                        f"BANC / FAFB = {ratio:.2f}×",
            transform=ax.transAxes, fontsize=9, color=INK, va="top",
            bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=GRID, lw=0.8))
    ax.grid(color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)
    return rho, r, ratio


def main():
    g = groups("cell_type")
    fig, ax = plt.subplots(1, 2, figsize=(10.6, 5.0))
    a = scatter(ax[0], g["v1"], "A   FAFB original", "#9bb8d8")
    b = scatter(ax[1], g["v2"], "B   FAFB w/ re-annotated cutouts", FAFB)
    fig.suptitle("DCV density per cell type, FAFB vs BANC (central brain)",
                 fontsize=12.5, color=INK, x=0.012, ha="left", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "celltype_density_correlation_fafb_vs_banc.png")
    fig.savefig(p, dpi=170, bbox_inches="tight", facecolor="white")
    fig.savefig(p.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    print(f"           {'rho':>7}{'log-r':>8}{'BANC/FAFB':>11}")
    for lab, v in (("FAFB v1", a), ("FAFB v2", b)):
        print(f"  {lab:<9}{v[0]:>7.3f}{v[1]:>8.3f}{v[2]:>10.2f}x")
    print(f"\nwrote {p}")


if __name__ == "__main__":
    main()
