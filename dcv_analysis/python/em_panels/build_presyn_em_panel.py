"""FAFB EM strip of the exemplar neurons at their axonal boutons, whole-cell-model detections drawn as masks.

Each neuron's most detection-rich presynaptic site, figure 1(g). Same construction as build_soma_em_panel.py
(FlyWire->FAFB14 per detection, one data-chosen section, v6 instance masks), same exemplars and column order.
Input: data/derived/dcv_appearance/fafb_presyn_em_coords.csv (O2 script export_em_coords_v6.py presyn) and the soma coords
(for the ordering densities). Output: figures/figure_1/links/cell_dcv_em_exemplars_presyn_fafb*.
The extrasynaptic mode (figure S1(f)) was removed with that panel (ASB 2026-11-08).

    python3 python/em_panels/build_presyn_em_panel.py
"""
import os, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/
from common.plot_style import use_house_style  # noqa: E402
use_house_style()   # python/matplotlibrc, the house font (matplotlib no longer finds it in the working directory)
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from cloudvolume import CloudVolume

import sys as _sys  # noqa: E402
_sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # python/ (the shared packages)
from em_panels.em_card import (draw_card, em_strip_figure, draw_density_arrow,  # noqa: E402
                     PAGE_W, strip_fig_w, TEXT_FONTSIZE)
# Cell types and the density that orders the columns come from the soma builder, so the
# stacked EM strips share one set and one order.
from em_panels.build_soma_em_panel import EXEMPLARS, COORDS as SOMA_COORDS  # noqa: E402
from common.dcv_masks import (instance_masks, draw_mask, mask_colour, INSTANCE, em_view_centre,  # noqa: E402
                       draw_adjacent_masks)

EM_SRC = "precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe"
MODE = "presyn"   # the export job name for this strip
# One row per DRAWN v6 instance at the recorded site, both frames (xfw/yfw FlyWire, where the
# instance zarr lives; x/y FAFB14, where the EM lives). Written by O2 script export_em_coords_v6.py.
COORDS = "data/derived/dcv_appearance/fafb_presyn_em_coords.csv"
OUT = "figures/figure_1/links/cell_dcv_em_exemplars_presyn_fafb"
FIG_W = strip_fig_w(12 / 24 * PAGE_W)   # figure 1(g), 12/24 of the page
HALF_UM = 1.25          # bouton-scale cutout half-width
# 2.5 um across: the same magnification and 1 um scale bar as the soma strip (ASB, 2026-08-14).
SLAB_NM = 40

DCV_COLOUR = mask_colour()   # dcv_masks: one overlay colour for every EM panel


def _residual_shift(img, sl, x0, y0, res, span_nm=320, step_nm=8):
    """Rigid (dx, dy) in nm, within +-span_nm, that puts the detections on the darkest EM.

    Warns when the optimum sits on the search boundary: that is a clamp, not a fit.
    """
    best = (0.0, 0.0); best_v = np.inf
    H, W = img.shape
    for dy in np.arange(-span_nm, span_nm + 1, step_nm):
        for dx in np.arange(-span_nm, span_nm + 1, step_nm):
            px = ((sl.x.values + dx) - x0) / res[0]
            py = ((sl.y.values + dy) - y0) / res[1]
            ok = (px >= 0) & (px < W - 1) & (py >= 0) & (py < H - 1)
            if ok.sum() < 8:
                continue
            v = img[py[ok].astype(int), px[ok].astype(int)].mean()
            if v < best_v:
                best_v, best = v, (float(dx), float(dy))
    if max(abs(best[0]), abs(best[1])) >= span_nm - step_nm:
        print(f"  WARNING: residual shift {best} nm sits on the +-{span_nm} nm search "
              f"boundary, so it is a CLAMP rather than a fit -- registration for this "
              f"cutout is not converged", flush=True)
    return best


# OPEN (review 2026-11-04, figure 1g): laptop (Helvetica) rebuild, lower-case "axonal bouton" tag with a lighter halo -- NOT done: the v6 instance zarr is O2-only (no local crop cache) and O2 ssh needs interactive Duo.
def main():
    """Draw the 1 x 3 strip and write PNG/PDF, _main copies and .labs.tsv."""
    if not os.path.exists(COORDS):
        raise SystemExit(f"{COORDS} missing -- run `O2 script export_em_coords_v6.py {MODE}` first.")
    ves = pd.read_csv(COORDS)
    # Keep only the shared exemplar set, ordered by somatic DCV density (highest first) from the
    # soma coordinate file; the site CSVs may carry extra cell types.
    keep = [ct for ct, _, _ in EXEMPLARS]
    if not os.path.exists(SOMA_COORDS):
        raise SystemExit(
            f"{SOMA_COORDS} missing -- it supplies the somatic densities that order the "
            "columns. Run `Rscript R/process/export_em_panel_coords.R (removed in f082080c78)` first; refusing to "
            "order the columns on a guess.")
    soma = pd.read_csv(SOMA_COORDS)
    ct_dens = (soma.dropna(subset=["soma_dcv_density"])
                   .groupby("cell_type")["soma_dcv_density"].first().to_dict())
    unscored = [ct for ct in keep if ct not in ct_dens]
    if unscored:
        print(f"  WARNING: no soma_dcv_density for {', '.join(unscored)} -- these sort LAST "
              f"rather than being placed on a guess", flush=True)
    absent = [ct for ct in keep if ct not in set(ves.cell_type)]
    if absent:
        # Fatal, not a warning: a strip missing an exemplar would no longer align column-for-
        # column with the soma strip it is read across (stale coordinate export).
        raise SystemExit(
            f"FATAL: {COORDS} has no rows for {', '.join(absent)}.\n"
            f"  The strip would draw {len(keep) - len(absent)} of {len(keep)} columns and would no "
            f"longer align with the somatic grid, which is read across it.\n"
            f"  EXEMPLARS in build_soma_em_panel.py lists: {', '.join(keep)}.\n"
            f"  Re-run the coordinate export for the current set:\n"
            f"    O2 script export_em_coords_v6.py {MODE}\n"
            f"  Refusing to write a panel that is one exemplar short.")
    cts = sorted((ct for ct in keep if ct not in absent),
                 key=lambda c: ct_dens.get(c, float("-inf")), reverse=True)
    cv = CloudVolume(EM_SRC, mip=0, use_https=True, fill_missing=True, progress=False)
    res = np.array(cv.resolution, dtype=float)

    # Geometry shared with build_soma_em_panel.py via em_card.em_strip_figure.
    fig, axes = em_strip_figure(len(cts), fig_w=FIG_W)
    for ax in axes[len(cts):]:          # unused cells: blank, not padded with a repeat
        ax.set_axis_off()
    for ax, ct in zip(axes, cts):
        tile = ves[ves.cell_type == ct]
        # plane 0 = the drawn section; -1 / +1 = the neuron's masks on the sections either side (drawn dashed below)
        v = tile[tile.plane == 0] if "plane" in tile.columns else tile
        # The most-populated section near the site (z binned by section pitch). The v6 table has
        # one row per 2D section, so "appears in this image" is an equality on the section,
        # not a 3D-centroid intersection test.
        zc = (v.z / SLAB_NM).round().value_counts().idxmax() * SLAB_NM
        sl = v[v.zfw == zc]
        cx, cy = float(v.site_x.iloc[0]), float(v.site_y.iloc[0])
        if len(sl):
            # THE EXPORTER'S WINDOW, not the drawn masks' median (dcv_masks.em_view_centre, 2026-10-23)
            cx, cy = em_view_centre(sl)

        halfpx_x = int(HALF_UM * 1000 / res[0]); halfpx_y = int(HALF_UM * 1000 / res[1])
        ix, iy, iz = int(cx / res[0]), int(cy / res[1]), int(zc / res[2])
        img = np.squeeze(np.asarray(
            cv[ix - halfpx_x: ix + halfpx_x, iy - halfpx_y: iy + halfpx_y, iz: iz + 1])).T
        x0 = (ix - halfpx_x) * res[0]; x1 = (ix + halfpx_x) * res[0]
        y0 = (iy - halfpx_y) * res[1]; y1 = (iy + halfpx_y) * res[1]
        ext = [(x0 - cx) / 1000, (x1 - cx) / 1000, (y1 - cy) / 1000, (y0 - cy) / 1000]
        ax.imshow(img, cmap="gray", extent=ext, interpolation="bilinear",
                  vmin=np.percentile(img, 1), vmax=np.percentile(img, 99))

        # Residual rigid shift, as in the soma panel, but from far fewer detections here, so:
        # < 8 detections -> not estimated, drawn unshifted (warned); < 20 -> warned as weak, and
        # any shift > 100 nm is rejected as fitting noise (the flywire2fafb transform is already
        # correct, so no shift is the honest default).
        n_sl = len(sl)
        if n_sl >= 8:
            dx, dy = _residual_shift(img, sl, x0, y0, res)
            if n_sl < 20 and (abs(dx) > 100 or abs(dy) > 100):
                print(f"  WARNING: {ct} -- residual shift ({dx:+.0f}, {dy:+.0f}) nm was estimated "
                      f"from only {n_sl} detections. A shift that large from that few points is "
                      f"the search fitting noise, not a warp. REJECTED; drawing unshifted.",
                      flush=True)
                dx, dy = 0.0, 0.0
            elif n_sl < 20:
                print(f"  WARNING: {ct} residual shift estimated from only {n_sl} detections -- "
                      f"weakly determined, treat this cell's alignment as provisional",
                      flush=True)
        else:
            dx, dy = 0.0, 0.0
            print(f"  WARNING: {ct} has only {n_sl} detections in this section (< 8), so NO "
                  f"residual alignment was estimated and the detections are drawn UNSHIFTED. "
                  f"They will sit less well on the vesicles than the cells around them.",
                  flush=True)
        # Same limits as build_soma_em_panel.py: refuse > 400 nm, warn > 150 nm.
        if abs(dx) > 400 or abs(dy) > 400:
            raise SystemExit(f"residual shift ({dx:.0f},{dy:.0f}) nm for {ct} exceeds 400 nm -- "
                             "investigate rather than apply.")
        if abs(dx) > 150 or abs(dy) > 150:
            print(f"  WARNING: {ct} needs a LARGE residual shift ({dx:+.0f}, {dy:+.0f}) nm -- "
                  f"applied, but the local warp is poorly resolved at this site", flush=True)
        print(f"  {ct}: {len(sl)} detections in section, shift ({dx:+.0f}, {dy:+.0f}) nm", flush=True)
        # Each mask = the pixels labelled with the detection's group_id in the 16 nm v6 instance
        # zarr (cut in FlyWire), moved onto FAFB14 by that detection's own displacement
        # (x - xfw) plus the rigid residual. Masks are never nudged individually: an off-vesicle
        # mask is a fact about the detector.
        polys, _, mstats = instance_masks(
            "fafb", float(sl.crop_cx_fw.iloc[0]), float(sl.crop_cy_fw.iloc[0]), int(sl.z_index.iloc[0]),
            HALF_UM * 1000 + 1000, sl.group_id.astype("uint64"))
        n_drawn = 0
        for _, r in sl.iterrows():
            p = polys.get(int(r.group_id))
            if p is None:
                continue
            pu = np.column_stack([(p[:, 0] + (r.x - r.xfw) + dx - cx) / 1000,
                                  (p[:, 1] + (r.y - r.yfw) + dy - cy) / 1000])
            n_drawn += draw_mask(ax, pu, DCV_COLOUR)   # translucent fill: draw_mask's default
        # the sections either side, dashed, as on the soma strip (ASB 2026-11-09); the soma strip carries the key
        n_adj = draw_adjacent_masks(ax, "fafb", tile, HALF_UM * 1000, (cx, cy), (dx, dy), DCV_COLOUR)
        print(f"  {ct}: {n_adj} masks from the sections either side drawn dashed", flush=True)
        print(f"  {ct}: {n_drawn}/{len(sl)} detections drawn as their own v6 instance masks "
              f"({mstats['zarr']}, section {mstats['section_index']})", flush=True)
        if n_drawn < len(sl):
            print(f"  WARNING: {ct} lost {len(sl) - n_drawn} of {len(sl)} detections -- the table and "
                  f"the instance volume disagree; a vintage mismatch, NOT something to paper over.", flush=True)

        # White name card as in the soma panel (python/em_panels/em_card.py); full wording goes in the
        # legend. Pin the view to the EM: masks extend past the crop and add_patch autoscales.
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        for art in ax.patches:
            art.set_clip_on(True)
        draw_card(ax, f"{ct}\n{len(sl):,} DCVs")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)

    # 1 um scale bar, top-right of the last image, exactly as in build_soma_em_panel.py.
    # REJECTED (aesthetic review 2026-11-04, S1 f): bar to bottom-right / gap to its label -- top-right is the EM family's (figure 1 f, g); a bar-label gap must land on all three strips at once, and this needs O2's v6 instance zarr (dcv_masks.VOL_ROOT), so it cannot be rebuilt on the laptop.
    _ink = [pe.withStroke(linewidth=2.4, foreground="black", alpha=0.7)]
    a_bar = axes[len(cts) - 1]
    _bar_w = 1.0 / (2 * HALF_UM)
    a_bar.plot([0.95 - _bar_w, 0.95], [0.93] * 2, "-", c="w", lw=1.6,
               path_effects=_ink, transform=a_bar.transAxes, zorder=5)
    a_bar.text(0.95 - _bar_w / 2, 0.90, "1 µm", color="w", ha="center", va="top",
               fontsize=TEXT_FONTSIZE, path_effects=_ink, transform=a_bar.transAxes, zorder=5)

    # Name the site inside the first image (axes coordinates: the image extent inverts y), so
    # the soma and bouton strips of the same neurons read as different places.
    a0 = axes[0]
    # lower case, 6 pt (style review 2026-11-09)
    a0.text(0.02, 0.98, "axonal bouton",
            transform=a0.transAxes, color="w", ha="left", va="top",
            fontsize=TEXT_FONTSIZE, path_effects=_ink, zorder=6, linespacing=1.1)

    # Density arrow: columns are ordered on SOMATIC density even on these cell-model strips.
    draw_density_arrow(fig, axes[:len(cts)])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for e in ("png", "pdf"):
        fig.savefig(f"{OUT}.{e}", dpi=300, bbox_inches="tight", facecolor="white")
        shutil.copyfile(f"{OUT}.{e}", f"{OUT}_main.{e}")
    with open(f"{OUT}.labs.tsv", "w") as fh:
        fh.write("field\ttext\n")
        fh.write("title\tCell-model detections at peptidergic axonal boutons\n")
        fh.write("subtitle\t" + (
              ("FAFB v14 EM through each exemplar neuron's most detection-rich PRESYNAPTIC site "
               "(chosen by the data from its own presynapses), with the cell model's own "
               "detection masks outlined. The cell model detects vesicles along "
               "the arbor, and the boutons are where they mass. ")
            + "Columns are ordered by somatic DCV density, highest on the left, matching "
            "the somatic grid, as the arrow indicates. Detections are from the CURRENT "
            "whole-cell model (v6, the 2026-10-27 FAFB reannot_v2 export), each drawn as a translucent mask: "
            "its OWN instance in the model's 16 nm instance segmentation, filled lightly so "
            "the dense core stays visible, never idealised to a circle. The 16 nm masks are "
            "drawn over 8 nm EM. Every detection of the neuron on this section is drawn, every "
            "appearance kind included: the export lists each 2D profile of a vesicle as its own "
            "row, and the masks are exactly the neuron's rows on the section. Dashed outlines: the neuron's detections on "
            "the sections immediately above and below that the drawn section does not cut (ASB 2026-11-09). Same per-vesicle FlyWire-to-FAFB14 transform and single rigid per-panel "
            "registration as the somatic EM panel. Scale bar 1 um.") + "\n")
    print(f"wrote {OUT}.png / .pdf (+ _main + .labs.tsv)", flush=True)


if __name__ == "__main__":
    main()
