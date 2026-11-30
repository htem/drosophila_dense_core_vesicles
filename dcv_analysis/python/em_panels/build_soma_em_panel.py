"""Figure 1f: real FAFB EM through the somata of three peptidergic cell types, detections drawn.

EM: public FAFB v14 CLAHE (8 x 8 x 40 nm, CloudVolume, no credentials); coordinates are in nm,
so divide by cv.resolution to index voxels. For each neuron the section holding the most
detections is shown (chosen by the data, not by eye), and each detection is drawn as its own v6
instance mask. Nothing is scattered, resized or simulated.
Input: data/derived/dcv_appearance/fafb_em_panel_coords.csv (O2 script export_em_coords_v6.py soma).
Output: figures/figure_1/links/soma_dcv_em_exemplars_fafb{,_main}.{png,pdf} + .labs.tsv.
EXEMPLARS is the one list of cell types shared with build_presyn_em_panel.py.

    python3 python/em_panels/build_soma_em_panel.py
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

# Masks carry their own extent, so no equiv_diam unit conversion (dcv_units) is needed here.
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # python/ (the shared packages)
from em_panels.em_card import (draw_card, em_strip_figure, draw_density_arrow,  # noqa: E402
                     PAGE_W, strip_fig_w, sig2, TEXT_FONTSIZE)
from common.dcv_masks import (instance_masks, draw_mask, mask_colour, em_view_centre,  # noqa: E402
                       draw_adjacent_masks, draw_plane_key)  # noqa: E402

EM_SRC = "precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe"
# one row per DRAWN v6 instance, both frames: O2 script export_em_coords_v6.py soma
COORDS = "data/derived/dcv_appearance/fafb_em_panel_coords.csv"
OUT = "figures/figure_1/links/soma_dcv_em_exemplars_fafb"
# Saved for this panel's own slot: a 12/24-page cell beside the bouton strip.
FIG_W = strip_fig_w(12 / 24 * PAGE_W)
# 2.5 um cutouts (ASB, 2026-08-14). The soma, bouton and extrasynaptic EM grids share this
# magnification and one 1 um scale bar, so vesicles compare directly across them.
HALF_UM = 1.25          # half-width of each cutout, micrometres
SLAB_NM = 40           # one EM section
DCV_COLOUR = mask_colour()   # dcv_masks: one overlay colour (`dcv_em`) for every EM panel
# White band under the images for the section key (style review 2026-11-09: the key moved off the EM), saved inches
KEY_BAND_IN = 0.2


# (cell type, nucleus_id, peptides). One neuron per cell type, sampling the known-peptide
# soma-DCV density distribution low / middle / high (ASB, 2026-08-12 and 2026-08-30); each is the
# neuron nearest its type's median density, so it represents the type. DNp29 (52nd percentile)
# replaced DN1pA at the same position (ASB, 2026-09-22), chosen as the candidate with by far the
# most detections, so one section shows vesicles. Columns are ordered by measured density at
# build time. build_presyn_em_panel.py and export_em_coords_v6.py import this list.
# Candidates near their type median in each band were rendered over FAFB14 and judged by eye, for the
# soma AND an own presynaptic site (rejecting detections in mitochondria and missed vesicles). The low
# band includes a KC.
EXEMPLARS = [
    ("KCab",      6315289, "sNPF"),
    ("LNd",       1815543, "ITP, NPF"),
    ("DNg22",     4799136, "FMRFa"),
]


# OPEN (review 2026-11-04, figure 1f): laptop (Helvetica) rebuild, captions as "<type> · <N>th pct · <n> DCVs", lower-case "soma" tag with a lighter halo -- NOT done: the v6 instance zarr is O2-only (no local crop cache) and O2 ssh needs interactive Duo.
def main():
    """Draw the 1 x 3 soma strip and write PNG/PDF, _main copies and the .labs.tsv legend text."""
    # Detections are in FlyWire (FAFB14.1) space but the CLAHE EM is FAFB14 (offsets ~250 nm).
    # The exporter transforms every detection individually (flywire2fafb); one per-neuron
    # offset is not enough.
    if not os.path.exists(COORDS):
        raise SystemExit(
            f"{COORDS} missing -- run `O2 script export_em_coords_v6.py soma` first. "
            "Refusing to fall back to the untransformed FlyWire coordinates, which draw the "
            "circles visibly off the vesicles.")
    # x/y = FAFB14 (the EM's frame); xfw/yfw = FlyWire (the detector's, where the instance zarr
    # is cut); z = section in nm, unchanged by the transform.
    ves = pd.read_csv(COORDS, dtype={"group_id": str})
    cv = CloudVolume(EM_SRC, mip=0, use_https=True, fill_missing=True, progress=False)
    res = np.array(cv.resolution, dtype=float)

    # Order columns by soma DCV density, highest first, read from the coordinate table so the
    # printed scores and the order come from one place.
    dens_of = (ves.dropna(subset=["soma_dcv_density"])
                  .groupby("nucleus_id")["soma_dcv_density"].first().to_dict())
    missing = [c for c, n, _ in EXEMPLARS if n not in dens_of]
    if missing:
        print(f"  WARNING: no soma_dcv_density for {', '.join(missing)} -- these keep their "
              f"listed position and print no score, rather than being sorted on a guess")
    # -inf puts an unscored exemplar last, unlabelled, rather than dropping or inventing it.
    order = sorted(EXEMPLARS, key=lambda e: dens_of.get(e[1], float("-inf")), reverse=True)

    # One row, one column per cell type, so the soma / bouton / extrasynaptic strips align by
    # column. em_strip_figure reserves a strip above the images for the density arrow (where
    # the page's panel tag also lands).
    mask_report = []   # (cell type, drawn, in-crop, stats) -> the stats sidecar
    fig, axes = em_strip_figure(len(order), fig_w=FIG_W, bottom_in=KEY_BAND_IN)
    for ax in axes[len(order):]:
        ax.set_axis_off()
    for ax, (ct, nid, pep) in zip(axes, order):
        tile = ves[ves.nucleus_id == nid]
        # plane 0 = the drawn section; -1 / +1 = the neuron's masks on the sections either side (drawn dashed below)
        v = tile[tile.plane == 0] if "plane" in tile.columns else tile
        if not len(v):
            ax.set_axis_off(); ax.set_title(f"{ct}\n(no detections)", fontsize=TEXT_FONTSIZE); continue

        # The section with the most detections. Bin z by section pitch, not 10 nm (finer bins
        # fragment the counts and can pick a sparse plane).
        zc = (v.z / SLAB_NM).round().value_counts().idxmax() * SLAB_NM
        # "In section" = the vesicle intersects the 40 nm slab: |dz| <= r + 20 nm. Same rule as
        # the bouton panel (build_presyn_em_panel.py); keep the two identical.
        sl = v[(v.z - zc).abs() <= v.equiv_diam / 2 + SLAB_NM / 2]
        # Centre on the exporter's view window (dcv_masks.em_view_centre), not the drawn masks' median.
        cx, cy = em_view_centre(sl)

        halfpx_x = int(HALF_UM * 1000 / res[0])
        halfpx_y = int(HALF_UM * 1000 / res[1])
        ix, iy, iz = int(cx / res[0]), int(cy / res[1]), int(zc / res[2])
        img = np.squeeze(np.asarray(
            cv[ix - halfpx_x: ix + halfpx_x, iy - halfpx_y: iy + halfpx_y, iz: iz + 1]))
        # CloudVolume returns (x, y); imshow wants rows = y.
        img = img.T

        # Extent from the crop's actual voxel bounds (int() truncation moves the centre slightly).
        x0 = (ix - halfpx_x) * res[0]; x1 = (ix + halfpx_x) * res[0]
        y0 = (iy - halfpx_y) * res[1]; y1 = (iy + halfpx_y) * res[1]
        ext = [(x0 - cx) / 1000, (x1 - cx) / 1000, (y1 - cy) / 1000, (y0 - cy) / 1000]
        ax.imshow(img, cmap="gray", extent=ext, interpolation="bilinear",
                  vmin=np.percentile(img, 1), vmax=np.percentile(img, 99))

        # Residual rigid registration: after flywire2fafb a small local offset remains (the two
        # warps are not exact inverses). Estimate ONE (dx, dy) per panel that minimises mean EM
        # intensity at detection centres (vesicles are dark); print it. Never snap individual
        # vesicles -- that would fake accuracy.
        def _residual_shift(img, sl, cx, cy, x0, y0, span_nm=320, step_nm=8):
            best = (0.0, 0.0); best_v = np.inf
            H, W = img.shape
            for dy in np.arange(-span_nm, span_nm + 1, step_nm):
                for dx in np.arange(-span_nm, span_nm + 1, step_nm):
                    px = ((sl.x.values + dx) - x0) / res[0]
                    py = ((sl.y.values + dy) - y0) / res[1]
                    ok = (px >= 0) & (px < W - 1) & (py >= 0) & (py < H - 1)
                    if ok.sum() < 20:
                        continue
                    v = img[py[ok].astype(int), px[ok].astype(int)].mean()
                    if v < best_v:
                        best_v, best = v, (float(dx), float(dy))
            return best
        dx, dy = _residual_shift(img, sl, cx, cy, x0, y0)
        # Refuse > 400 nm (not a registration residual); warn > 150 nm (poorly resolved local
        # warp). Measured residuals reach ~270 nm at some sites, hence the 400 nm limit.
        if abs(dx) > 400 or abs(dy) > 400:
            raise SystemExit(f"residual shift ({dx:.0f},{dy:.0f}) nm for {ct} exceeds 400 nm -- "
                             "that is no longer a registration residual; investigate rather than apply.")
        if abs(dx) > 150 or abs(dy) > 150:
            print(f"  WARNING: {ct} needs a LARGE residual shift ({dx:+.0f}, {dy:+.0f}) nm, "
                  f"beyond the 150 nm that is typical here -- applied, but the local "
                  f"FlyWire->FAFB14 warp is poorly resolved at this site", flush=True)
        print(f"  {ct}: residual rigid shift ({dx:+.0f}, {dy:+.0f}) nm", flush=True)
        # Each mask = the pixels labelled with the detection's group_id in the 16 nm v6 instance
        # zarr (cut in FlyWire), moved onto FAFB14 by that detection's own displacement
        # (x - xfw) plus the rigid residual. Drawn translucent (draw_mask's default).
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
            n_drawn += draw_mask(ax, pu, DCV_COLOUR)
        # The neuron's vesicles on the sections either side that this one does not cut (ASB 2026-11-09: "not all DCVs
        # are detected. Include the seg masks of DCVs one plane above and one plane below"): dashed outlines, no fill.
        n_adj = draw_adjacent_masks(ax, "fafb", tile, HALF_UM * 1000, (cx, cy), (dx, dy), DCV_COLOUR)
        print(f"  {ct}: {n_adj} masks from the sections either side drawn dashed", flush=True)
        # Warn loudly if any detection has no instance mask (table/volume vintage mismatch).
        n_in = len(sl)
        print(f"  {ct}: {n_drawn}/{n_in} detections drawn as their own v6 instance masks "
              f"({mstats['zarr']}, section {mstats['section_index']})", flush=True)
        if n_drawn < n_in:
            print(f"  WARNING: {ct} lost {n_in - n_drawn} of {n_in} detections -- table and instance "
                  f"volume disagree (a vintage mismatch), NOT something to paper over.", flush=True)
        mask_report.append((ct, n_drawn, n_in, mstats))
        # Card text: line 1 cell type (peptides go in the legend), line 2 "<density> · <count>
        # DCVs". A white card on the image costs no page height (titles above did) and stays
        # legible on mottled EM; drawn at the 6 pt floor. Density to two significant figures (style review 2026-11-09).
        _d = dens_of.get(nid)
        _dtxt = f"{sig2(_d)} · " if _d is not None else ""
        # Pin the view to the EM: masks extend past the crop and add_patch would autoscale.
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        for art in ax.patches:
            art.set_clip_on(True)
        draw_card(ax, f"{ct}\n{_dtxt}{len(sl):,} DCVs")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)

    # One 1 um scale bar (as on the other EM grids), top-right of the last image, clear of the
    # name card. Dark stroke so white stays visible on pale cytoplasm. Axes coordinates, because
    # the image extent inverts y; length = 1 um as a fraction of the 2*HALF_UM cutout.
    _ink = [pe.withStroke(linewidth=2.4, foreground="black", alpha=0.7)]
    a_bar = np.atleast_1d(axes)[len(order) - 1]
    _bar_w = 1.0 / (2 * HALF_UM)
    a_bar.plot([0.95 - _bar_w, 0.95], [0.93] * 2, "-", c="w", lw=1.6,
               path_effects=_ink, transform=a_bar.transAxes, zorder=5)
    a_bar.text(0.95 - _bar_w / 2, 0.90, "1 µm", color="w", ha="center", va="top",
               fontsize=TEXT_FONTSIZE, path_effects=_ink, transform=a_bar.transAxes, zorder=5)

    # Site label inside the first image (counterpart of BOUTON/EXTRASYNAPTIC in
    # build_presyn_em_panel.py), in axes coordinates because the image y-axis is inverted.
    a0 = np.atleast_1d(axes)[0]
    # lower case, 6 pt (style review 2026-11-09)
    a0.text(0.02, 0.98, "soma", transform=a0.transAxes, color="w", ha="left", va="top",
            fontsize=TEXT_FONTSIZE, path_effects=_ink, zorder=6)
    # ONE key for both strips (figure 1 f and g): filled = this section, dashed = the sections either side. In the white
    # band under the images, right-aligned to the last tile (style review 2026-11-09: off the EM; it sat on KCab's tile).
    draw_plane_key(fig, a_bar, DCV_COLOUR, KEY_BAND_IN)

    # Density arrow above the row, in the strip em_strip_figure reserved (margins set there).
    draw_density_arrow(fig, np.atleast_1d(axes)[:len(order)])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for ext_ in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext_}", dpi=300, bbox_inches="tight", facecolor="white")
    # The panel has no title block, so the `_main` asset the assembler reads is a plain copy.
    for ext_ in ("png", "pdf"):
        shutil.copyfile(f"{OUT}.{ext_}", f"{OUT}_main.{ext_}")
    peps = "; ".join(f"{ct} carries {pep}" for ct, _, pep in order)
    with open(f"{OUT}.labs.tsv", "w") as fh:
        fh.write("field\ttext\n")
        fh.write("title\tDense core vesicles detected in the somata of three peptidergic cell types\n")
        fh.write("subtitle\t" + (
            "FAFB v14 EM, one section through each soma, chosen as the plane holding the most "
            "detections (each counted once) on which every detection in view has its own instance in the segmentation; columns are ordered by somatic DCV density, highest on the left, as "
            "the arrow indicates. Each detected vesicle is drawn as a translucent mask: its OWN "
            "instance in the current model's 16 nm instance segmentation (v6, FAFB reannot_v2 "
            "export), drawn over 8 nm EM and filled lightly so the dense core stays visible; "
            "nothing is scattered, resized or idealised to a circle. Every detection of the "
            "neuron passing through the section is drawn, every appearance kind included (the paper's density uses all "
            "detections; DCV_EM_NP_ONLY=1 in export_em_coords_v6.py restores the NP-only draw). "
            "Dashed outlines: the neuron's detections on the sections immediately above and below that the drawn section "
            "does not cut, from the same instance segmentation (ASB 2026-11-09). "
            "A white stroke under each edge keeps it "
            "legible against both light and dark EM. After the per-vesicle "
            "FlyWire-to-FAFB14 transform, one rigid per-panel shift (at most ~100 nm) registers the "
            "two alignment fields, estimated as the darkness minimum over detection centers; "
            "detections are never moved individually. Cards give the neuron's somatic DCV "
            f"density and its detection count in the drawn section. {peps}. "
            "Scale bar 1 um.") + "\n")
    print(f"wrote {OUT}.png / .pdf (+ _main + .labs.tsv)", flush=True)


if __name__ == "__main__":
    main()
