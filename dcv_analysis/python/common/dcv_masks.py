#!/usr/bin/env python3
"""The detector's OWN instance masks for every EM panel in the paper (never circles).

A circle at `equiv_diam` summarises a mask; it cannot show the detected shape or boundary.
Panels draw the real mask as a translucent fill with a thin edge (ASB, 2026-09-16 / 2026-10-21).

v6 models (KMD's 2026-10-21 exports: FAFB `_reannot_v2`, BANC `_v2`): `instance_masks` reads the
16 nm instance zarr, whose label IS the export's `group_id` (checked at detection centroids on
whole-cell and soma exports). Nothing is re-thresholded. Masks are 16 nm, drawn over 8 nm (FAFB)
or 4 nm (BANC) EM.

EXCEPT slab-halo rows (2026-10-23, REQUEST_em_gaps F1): `group_id // 1e8` is the inference slab, the
export keeps an object's halo-side sections, and the zarr is written core-only, so a halo row has no
component on that section. `export_em_coords_v6.halo_rows` drops them; `match_export_rows` checks the rest.

v1 models: their instance volumes read all-zero, so `detection_masks` thresholds the PROBABILITY
volume at the model's own operating threshold (MODELS; never borrow another model's), labels
connected components, and takes the component under each detection centroid -- the rule the
inference pipeline applies before its watershed. `python3 python/common/dcv_masks.py --check` reproduces
the validation: mask-area diameters match `equiv_diam x 16`, one component per detection.

Space: the volumes are in the detector's frame (FlyWire / FAFB14.1 for FAFB), not the FAFB14 of the
CLAHE EM. Inputs and polygons are in detector nm; shifting onto a FAFB14 panel is the caller's job,
per detection (the shift varies by up to ~280 nm within a panel; see build_soma_em_panel.py), or via
`frame_shift` when only FAFB14 coordinates exist.
"""
from __future__ import annotations

import os
import numpy as np
from scipy import ndimage

#: Root of KMD's inference volumes on O2 (read-only; terabyte-scale, so no in-repo default).
#: Override with DCV_PRED_VOL_ROOT.
VOL_ROOT = os.environ.get(
    "DCV_PRED_VOL_ROOT",
    "/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv/outputs/bancdcvvol")

#: (dataset, model) -> the probability volume, its operating threshold, and its voxel size.
#: THRESHOLDS from manuscript/methods_dcv_detection.md section 4. Do not copy one row's
#: threshold onto another row's volume.
MODELS = {
    ("fafb", "soma"): dict(
        zarr="fafb_dcv_pred_v1_04192026.zarr", thr=0.5, res=(8.0, 8.0, 40.0),
        note="FAFB soma model, trained on 201 FAFB somata"),
    ("fafb", "cell"): dict(
        zarr="fafb_dcv_pred_whole_cell_v1_08312026.zarr", thr=0.5, res=(8.0, 8.0, 40.0),
        note="FAFB whole-cell v2, fine-tuned from the soma model"),
    ("banc", "soma"): dict(
        zarr="banc_dcv_pred_whole_cns_04182026.zarr", thr=0.425, res=(8.0, 8.0, 45.0),
        note="BANC soma model, trained on 42 BANC somata"),
}

#: v6 instance volumes per dataset (label = export group_id). The 0.8 threshold is baked into the
#: volume and recorded only. Geometry from each zarr's .zattrs.
INSTANCE = {
    "fafb": dict(zarr="fafb_cell_dcv_instance_16nm_v6_thr0.8.zarr", res=(16.0, 16.0, 40.0), thr=0.8,
                 model="v6 (FAFB _reannot_v2 exports)",
                 prob_zarr="fafb_dcv_pred_wholecell_v6_10192026.zarr"),
    "banc": dict(zarr="banc_cell_dcv_instance_16nm_v6_thr0.8.zarr", res=(16.0, 16.0, 45.0), thr=0.8,
                 model="v6 (BANC _v2 exports)",
                 prob_zarr="banc_dcv_pred_wholecns_v6_10202026.zarr"),
}

#: One overlay colour for detections on EM: palette key `dcv_em` (amber; the house `dcv` colour
#: vanishes on mid-grey EM). Read from settings/paper_colours.csv.
MASK_COLOUR_KEY = "dcv_em"
#: Fill opacity of the translucent mask (ASB 2026-10-21); see draw_mask.
MASK_FILL_ALPHA = 0.40


def mask_colour(repo="."):
    """Hex for MASK_COLOUR_KEY from the paper palette; exits if the key is missing."""
    import csv
    with open(os.path.join(repo, "settings/paper_colours.csv")) as fh:
        for row in csv.reader(fh):
            if row and row[0] == MASK_COLOUR_KEY:
                return row[1]
    raise SystemExit(f"no `{MASK_COLOUR_KEY}` key in settings/paper_colours.csv -- add it rather than hardcoding")


def instance_crop(dataset, x_nm, y_nm, z_index, half_nm):
    """v6: the raw 16 nm instance-label crop. Returns `(lab, x0_nm, y0_nm, spec)`, lab rows = y.

    Coordinates as for `instance_masks`. One read for both the polygons and the export-row matching
    (`match_export_rows`), so the two can never be cut from different windows."""
    import zarr
    spec = dict(INSTANCE[dataset])
    path = os.path.join(VOL_ROOT, spec["zarr"])
    if not os.path.exists(path):
        raise SystemExit(f"dcv_masks: {path} not found (O2-side; set DCV_PRED_VOL_ROOT). No circle fallback.")
    vol = zarr.open(path, mode="r")
    rx, ry, _ = spec["res"]
    hx = int(half_nm / rx) + MARGIN_PX
    hy = int(half_nm / ry) + MARGIN_PX
    ix, iy = int(x_nm // rx), int(y_nm // ry)
    x0_px, y0_px = ix - hx, iy - hy
    lab = np.asarray(vol[x0_px:ix + hx, y0_px:iy + hy, int(z_index)]).T   # rows = y
    return lab, x0_px * rx, y0_px * ry, spec


def instance_table(lab, x0_nm, y0_nm, res, labels):
    """(polys, comps) for the given labels of a crop: polys {label: (N, 2) nm}, comps one row each
    (group_id, cx_nm, cy_nm, area_px16, equiv_diam_px8). A label absent from the crop is skipped."""
    import pandas as pd
    rx, ry = res[0], res[1]
    polys, rows = {}, []
    for gid in labels:
        ys, xs = np.nonzero(lab == gid)
        if not len(xs):
            continue
        polys[int(gid)] = _contour(lab, gid, x0_nm, y0_nm, rx, ry)
        a16 = len(xs)
        rows.append((int(gid), x0_nm + (xs.mean() + 0.5) * rx, y0_nm + (ys.mean() + 0.5) * ry,
                     a16, 2 * np.sqrt(4 * a16 / np.pi)))
    return polys, pd.DataFrame(rows, columns=["group_id", "cx_nm", "cy_nm", "area_px16", "equiv_diam_px8"])


def instance_masks(dataset, x_nm, y_nm, z_index, half_nm, group_ids=None):
    """v6: every instance in a crop of the 16 nm instance zarr, as polygons keyed by group_id.

    `x_nm`, `y_nm`, `half_nm` in the DETECTOR's space (FlyWire for FAFB), `z_index` the section
    index (the export's `z` column). With `group_ids` given, only those instances are returned
    (a panel draws its own neuron's detections); a requested id absent from the crop is counted,
    never invented. Returns `(polys, comps, stats)`: polys {group_id: (N, 2) nm}, comps a
    DataFrame (group_id, cx_nm, cy_nm, area_px16, equiv_diam_px8) for every returned instance.
    """
    lab, x0_nm, y0_nm, spec = instance_crop(dataset, x_nm, y_nm, z_index, half_nm)
    ids = np.unique(lab); ids = ids[ids != 0]
    want = ids if group_ids is None else np.intersect1d(
        ids, np.asarray(list(group_ids), dtype=lab.dtype))
    polys, comps = instance_table(lab, x0_nm, y0_nm, spec["res"], want)
    n_req = None if group_ids is None else len(set(int(g) for g in group_ids))
    stats = dict(model=spec["model"], zarr=spec["zarr"], threshold=spec["thr"], res_nm=spec["res"],
                 section_index=int(z_index), instances_in_crop=int(len(ids)),
                 instances_returned=int(len(want)), requested=n_req)
    return polys, comps, stats


#: How far (16 nm px) from an export row's centroid its zarr component may lie and still be its mask.
SNAP_PX = 2.0


def match_export_rows(lab, x0_nm, y0_nm, res, x_nm, y_nm, group_ids, snap_px=SNAP_PX):
    """Which zarr component each EXPORT ROW is drawn with, on one section (REQUEST_em_gaps F1, 2026-10-23).

    For each row (centroid `x_nm`, `y_nm` in the detector's frame, its `group_id`): `own` if a pixel of
    its own label lies within `snap_px` of the centroid; else `other` -- the label under the centroid,
    or the nearest labelled pixel within `snap_px` -- with that label returned; else `none` (label 0).
    Returns `(label, how)` arrays. Deciding what an `other` means (an exact twin from the neighbouring
    inference block, or a substitution) is the caller's job: it needs the export rows' own metrics.

    WHY `other` EXISTS: a slab-halo row's group_id is not a zarr label on that section (module docstring)."""
    rx, ry = res[0], res[1]
    r = int(np.ceil(snap_px))
    H, W = lab.shape
    gids = np.asarray(group_ids, dtype=np.int64)
    fx = (np.asarray(x_nm, float) - x0_nm) / rx          # continuous pixel coordinates
    fy = (np.asarray(y_nm, float) - y0_nm) / ry
    out_l = np.zeros(len(gids), dtype=np.int64)
    how = np.full(len(gids), "none", dtype=object)
    for k in range(len(gids)):
        px, py = int(np.floor(fx[k])), int(np.floor(fy[k]))
        ya, yb, xa, xb = max(py - r, 0), min(py + r + 1, H), max(px - r, 0), min(px + r + 1, W)
        if ya >= yb or xa >= xb:
            continue
        win = lab[ya:yb, xa:xb].astype(np.int64)
        yy, xx = np.mgrid[ya:yb, xa:xb]
        dist = np.hypot(xx + 0.5 - fx[k], yy + 0.5 - fy[k])
        near = (dist <= snap_px) & (win != 0)
        if (near & (win == gids[k])).any():
            out_l[k], how[k] = gids[k], "own"
            continue
        under = int(lab[py, px]) if (0 <= py < H and 0 <= px < W) else 0
        if under:
            out_l[k], how[k] = under, "other"
        elif near.any():
            j = np.argmin(np.where(near, dist, np.inf))
            out_l[k], how[k] = int(win.flat[j]), "other"
    return out_l, how


def em_view_centre(sl):
    """The EM crop centre (in the EM's own frame) of the window the exporter MATCHED, for one tile's rows.

    O2 script export_em_coords_v6.py matches every export row within the view around (crop_cx_fw,
    crop_cy_fw) -- the median of the rows in that view, in the detector's frame -- and the builders must
    show that same window. Until 2026-10-23 they centred on the median of the DRAWN masks
    instead, which sits up to ~1.2 um away (DNg80 soma +678/-240 nm, CB0684 inset -1078/+306), so part of
    every such tile was EM the exporter never looked at: predicted DCVs there were simply never drawn
    (REQUEST_em_gaps F1, the dark vesicles at the right of the rebuilt DNg80 tile). The detector-frame
    centre is moved into the EM frame by the tile's median per-detection displacement (x - xfw)."""
    return (float(sl.crop_cx_fw.iloc[0] + (sl.x - sl.xfw).median()),
            float(sl.crop_cy_fw.iloc[0] + (sl.y - sl.yfw).median()))


#: Extra pixels fetched beyond the drawn crop, so a vesicle on the edge is not clipped.
MARGIN_PX = 16


def model_spec(dataset: str, model: str) -> dict:
    """MODELS entry for (dataset, model) plus its full path; raises on an unknown pair."""
    try:
        spec = dict(MODELS[(dataset, model)])
    except KeyError:
        raise KeyError(
            f"dcv_masks: no probability volume recorded for ({dataset!r}, {model!r}). "
            f"Known: {sorted(MODELS)}. Add it with the threshold from "
            f"manuscript/methods_dcv_detection.md, never with a threshold borrowed from "
            f"another model."
        ) from None
    spec["path"] = os.path.join(VOL_ROOT, spec["zarr"])
    return spec


def _open(spec):
    """Open a probability zarr read-only; exits (no circle fallback) if absent."""
    import zarr
    if not os.path.exists(spec["path"]):
        raise SystemExit(
            f"dcv_masks: {spec['path']} not found. These are O2-side volumes; set "
            f"DCV_PRED_VOL_ROOT if they live elsewhere on this machine. This module CANNOT "
            f"fall back to drawing circles -- a circle is not a mask, and a silent "
            f"substitution would hide that the masks are missing.")
    return zarr.open(spec["path"], mode="r")


def detection_masks(dataset, model, x_nm, y_nm, z_nm, half_nm, det_x_nm, det_y_nm,
                    snap_nm=0.0):
    """Cut one mask per detection from the detector's probability volume.

    `x_nm`, `y_nm` are the crop centre and `half_nm` its half-width, all in the DETECTOR's
    space (FlyWire for FAFB); `z_nm` is the section. `det_x_nm`/`det_y_nm` are the detection
    centroids in that same space.

    Returns `(polys, stats)`. `polys` is one entry per detection, each either an (N, 2) array
    of (x, y) in detector-space NANOMETRES tracing that detection's mask boundary, or None
    where the centroid does not land in any thresholded component (never a circle). `stats`
    reports coverage so a panel cannot silently drop detections.
    """
    spec = model_spec(dataset, model)
    vol = _open(spec)
    rx, ry, rz = spec["res"]
    thr = int(round(spec["thr"] * 255))

    half_px_x = int(half_nm / rx)
    half_px_y = int(half_nm / ry)
    ix, iy, iz = int(x_nm / rx), int(y_nm / ry), int(z_nm / rz)
    x0_px = ix - half_px_x - MARGIN_PX
    y0_px = iy - half_px_y - MARGIN_PX
    x1_px = ix + half_px_x + MARGIN_PX
    y1_px = iy + half_px_y + MARGIN_PX

    # zarr is [x, y, z]; transpose so rows are y, matching how the panels imshow their EM.
    prob = np.asarray(vol[x0_px:x1_px, y0_px:y1_px, iz]).T
    lab, n_comp = ndimage.label(prob >= thr)

    x0_nm, y0_nm = x0_px * rx, y0_px * ry
    det_x_nm = np.asarray(det_x_nm, dtype=float)
    det_y_nm = np.asarray(det_y_nm, dtype=float)
    px = np.round((det_x_nm - x0_nm) / rx).astype(int)
    py = np.round((det_y_nm - y0_nm) / ry).astype(int)

    polys, seen = [], {}
    n_hit = n_out = n_snapped = 0
    cents = None
    for k in range(len(det_x_nm)):
        if not (0 <= px[k] < prob.shape[1] and 0 <= py[k] < prob.shape[0]):
            polys.append(None)
            n_out += 1
            continue
        lid = int(lab[py[k], px[k]])
        if lid == 0 and snap_nm > 0:
            # Bounded snap, only when the centroid came through an ESTIMATED frame shift
            # (frame_shift leaves a 16-51 nm residual): assign the nearest component centroid
            # within snap_nm. It picks one of the detector's components; it never draws a mask.
            if cents is None:
                cents = _centroids(lab, n_comp, x0_nm, y0_nm, rx, ry)
            if len(cents):
                d2 = ((cents[:, 0] - det_x_nm[k]) ** 2 + (cents[:, 1] - det_y_nm[k]) ** 2)
                j = int(np.argmin(d2))
                if d2[j] <= snap_nm ** 2:
                    lid = int(cents[j, 2])
                    n_snapped += 1
        if lid == 0:
            polys.append(None)
            continue
        n_hit += 1
        seen.setdefault(lid, []).append(k)
        polys.append(_contour(lab, lid, x0_nm, y0_nm, rx, ry))

    n_in = len(det_x_nm) - n_out
    stats = dict(
        model=f"{dataset}/{model}", zarr=spec["zarr"], threshold=spec["thr"],
        res_nm=spec["res"], section_z_nm=z_nm, components_in_crop=int(n_comp),
        detections_in_crop=int(n_in), detections_with_mask=int(n_hit),
        detections_outside_crop=int(n_out), detections_snapped=int(n_snapped),
        # a component claimed by two detections is a merge; reported, not split (splitting would
        # draw a boundary the detector never emitted)
        merged_components=int(sum(1 for v in seen.values() if len(v) > 1)),
    )
    return polys, stats


def draw_mask(ax, poly_um, colour, lw=0.35, alpha=0.9, fill_alpha=MASK_FILL_ALPHA, zorder=5):
    """Draw one detection as a TRANSLUCENT FILLED mask with a thin edge of the same colour.

    Fill opacity MASK_FILL_ALPHA lets the dense core read through (ASB, 2026-10-21; earlier
    outline-only style is `fill_alpha=0`). A white under-stroke keeps the edge visible on any
    grey level.
    """
    import matplotlib.patheffects as pe
    from matplotlib.patches import Polygon
    if poly_um is None or len(poly_um) < 3:
        return False
    if fill_alpha > 0:
        ax.add_patch(Polygon(poly_um, closed=True, facecolor=colour, edgecolor="none",
                             alpha=fill_alpha, zorder=zorder - 1))
    ax.add_patch(Polygon(
        poly_um, closed=True, fill=False, edgecolor=colour, lw=lw, alpha=alpha,
        joinstyle="round", zorder=zorder,
        path_effects=[pe.withStroke(linewidth=lw + 0.65, foreground="white", alpha=0.55)]))
    return True


#: Dashes of an ADJACENT-section mask (ASB 2026-11-09): the neuron's vesicles on the sections either side of the one
#: shown, outline only, so they read as "nearby, not in this section" against the filled masks.
#: Dash lengths are in multiples of the line width (matplotlib scales them), so a heavier line keeps the same pattern.
ADJACENT_DASH = (0, (2.4, 1.6))


def draw_mask_adjacent(ax, poly_um, colour, lw=0.8, alpha=1.0, zorder=4):
    """One mask from an ADJACENT section: a dashed outline in the mask colour, no fill, under the drawn section's masks.

    lw 0.8 at a panel saved for slot / 0.625 draws ~0.5 pt on the page (review 2026-11-09: at 0.45, ~0.28 pt drawn, the
    outlines were hair-thin and hard to tell from EM texture at print size). The white under-stroke keeps them legible on
    dark cytoplasm."""
    import matplotlib.patheffects as pe
    from matplotlib.patches import Polygon
    if poly_um is None or len(poly_um) < 3:
        return False
    ax.add_patch(Polygon(poly_um, closed=True, fill=False, edgecolor=colour, lw=lw, alpha=alpha, linestyle=ADJACENT_DASH,
                         joinstyle="round", zorder=zorder,
                         path_effects=[pe.withStroke(linewidth=lw + 0.8, foreground="white", alpha=0.55)]))
    return True


def draw_adjacent_masks(ax, dataset, tile, half_nm, centre, shift, colour):
    """Draw a tile's `plane != 0` rows (export_em_coords_v6.adjacent_planes) as dashed outlines; returns the count drawn.

    `tile`: the tile's coordinate rows (any plane). Masks are cut from the instance volume at each row's own section
    (`z_index`) around the exporter's window (`crop_cx_fw`, `crop_cy_fw`), and moved into the EM frame exactly as the
    drawn section's masks are: the row's own displacement (x - xfw) plus the panel's rigid residual `shift`, relative to
    the EM centre `centre`. A table written before 2026-11-09 has no `plane` column: that is said, loudly."""
    if "plane" not in tile.columns:
        print("  WARNING: the coordinate table has no `plane` column (written before 2026-11-09), so NO adjacent-section "
              "masks are drawn -- re-run O2 script export_em_coords_v6.py", flush=True)
        return 0
    adj = tile[tile.plane != 0]
    n = 0
    for zi, g in adj.groupby("z_index"):
        polys, _, _ = instance_masks(dataset, float(g.crop_cx_fw.iloc[0]), float(g.crop_cy_fw.iloc[0]), int(zi),
                                     half_nm + 1000, g.group_id.astype("uint64"))
        for _, r in g.iterrows():
            p = polys.get(int(r.group_id))
            if p is None:
                continue
            pu = np.column_stack([(p[:, 0] + (r.x - r.xfw) + shift[0] - centre[0]) / 1000,
                                  (p[:, 1] + (r.y - r.yfw) + shift[1] - centre[1]) / 1000])
            n += draw_mask_adjacent(ax, pu, colour)
    if n < len(adj):
        print(f"  WARNING: {len(adj) - n} of {len(adj)} adjacent-section masks were not found in the volume", flush=True)
    return n


def draw_plane_key(fig, ax, colour, band_in, fontsize=9.6):
    """One-row key in the white band UNDER the images (style review 2026-11-09: the key moves off the EM), right-aligned
    to `ax`'s right edge and centred in the `band_in` saved inches below it: a filled mask = this section, a dashed
    outline = the sections immediately above and below. The glyphs are drawn as the masks are. One key serves both
    figure 1 strips (f soma, g bouton); it sits under the soma strip, whose builder reserves the band."""
    from matplotlib.patches import Ellipse
    fw, fh = fig.get_size_inches()
    gd = 0.105                                         # glyph diameter, saved inches
    gap, sep = 0.05, 0.16                              # glyph-to-word and item-to-item gaps, saved inches
    yc = ax.get_position().y0 - 0.5 * band_in / fh
    rend = fig.canvas.get_renderer()
    items = (("this section", False), ("sections \u00b11", True))
    texts = [fig.text(0, yc, label, ha="left", va="center", fontsize=fontsize, color="#1A1A1A") for label, _ in items]
    widths = [t.get_window_extent(rend).width / fig.dpi for t in texts]   # inches
    x = ax.get_position().x1 * fw - sum(gd + gap + w for w in widths) - sep * (len(items) - 1)   # inches from left
    for (label, dashed), t, w in zip(items, texts, widths):
        xy = ((x + gd / 2) / fw, yc)
        if dashed:
            fig.add_artist(Ellipse(xy, gd / fw, gd / fh, transform=fig.transFigure, fill=False, edgecolor=colour,
                                   lw=1.3, linestyle=ADJACENT_DASH))
        else:
            fig.add_artist(Ellipse(xy, gd / fw, gd / fh, transform=fig.transFigure, facecolor=colour, alpha=0.9,
                                   edgecolor=colour, lw=0.9))
        t.set_x((x + gd + gap) / fw)
        x += gd + gap + w + sep


def frame_shift(dataset, model, x14_nm, y14_nm, z_nm,
                span_nm=1200.0, step_nm=8.0, min_det=3,
                min_peak=80.0, min_ratio=2.5):
    """Recover the FAFB14 -> detector-frame (Dx, Dy) from the detector's own probability map.

    For FAFB cell-model coordinate tables that carry FAFB14 only. Grid-searches the rigid shift
    (step_nm, within +-span_nm) that maximises mean detector probability at the shifted
    detections; validated against the soma panels, where both frames are known (errors <= ~30 nm).

    Candidate shifts need >= 80% of detections inside the patch (a COVERAGE FRACTION; an absolute
    count wrongly rejected every shift at small n). Refuses (SystemExit) rather than returning a
    default when there is no lock: peak < min_peak or peak/median < min_ratio.
    Returns ((dx_nm, dy_nm), diagnostics).
    """
    spec = model_spec(dataset, model)
    vol = _open(spec)
    rx, ry, rz = spec["res"]
    x14_nm = np.asarray(x14_nm, float); y14_nm = np.asarray(y14_nm, float)
    if len(x14_nm) < min_det:
        raise SystemExit(
            f"dcv_masks.frame_shift: {len(x14_nm)} detections is below min_det={min_det}; "
            f"a rigid two-parameter shift is not constrained by fewer. Refusing rather than "
            f"returning an unconstrained answer.")
    pad = span_nm + 200
    x0 = int((x14_nm.min() - pad) / rx); x1 = int((x14_nm.max() + pad) / rx) + 1
    y0 = int((y14_nm.min() - pad) / ry); y1 = int((y14_nm.max() + pad) / ry) + 1
    pr = np.asarray(vol[x0:x1, y0:y1, int(z_nm / rz)]).T.astype(np.float32)

    grid = np.arange(-span_nm, span_nm + 1, step_nm)
    surf = np.full((len(grid), len(grid)), np.nan, np.float32)
    for i, dy in enumerate(grid):
        py = ((y14_nm + dy) / ry - y0).astype(int)
        for j, dx in enumerate(grid):
            px = ((x14_nm + dx) / rx - x0).astype(int)
            ok = (px >= 0) & (px < pr.shape[1]) & (py >= 0) & (py < pr.shape[0])
            # coverage fraction, not an absolute count (see docstring)
            if ok.mean() < 0.8:
                continue
            surf[i, j] = pr[py[ok], px[ok]].mean()
    if not np.isfinite(surf).any():
        raise SystemExit("dcv_masks.frame_shift: every candidate shift fell outside the "
                         "fetched probability patch -- widen it, do not lower the coverage bar.")
    k = np.unravel_index(np.nanargmax(surf), surf.shape)
    peak = float(surf[k]); med = float(np.nanmedian(surf))
    ratio = peak / max(med, 1e-9)
    if peak < min_peak or ratio < min_ratio:
        raise SystemExit(
            f"dcv_masks.frame_shift: NO LOCK (peak {peak:.1f} < {min_peak} or peak/median "
            f"{ratio:.2f} < {min_ratio}, n={len(x14_nm)}). The detections do not land in this "
            f"model's blobs at any shift in +-{span_nm:.0f} nm. Do NOT draw masks from an "
            f"unlocked shift and do NOT fall back to circles -- work out why first (wrong "
            f"model? wrong section? a site with no detections?).")
    return (float(grid[k[1]]), float(grid[k[0]])), dict(peak=peak, median=med, ratio=ratio,
                                                        n=int(len(x14_nm)))


def _centroids(lab, n_comp, x0_nm, y0_nm, rx, ry):
    """(x_nm, y_nm, label) for every component. Built lazily -- only snapping needs it."""
    if n_comp == 0:
        return np.zeros((0, 3))
    c = np.array(ndimage.center_of_mass(lab > 0, lab, range(1, n_comp + 1)))
    return np.column_stack([x0_nm + c[:, 1] * rx, y0_nm + c[:, 0] * ry,
                            np.arange(1, n_comp + 1)])


def _contour(lab, lid, x0_nm, y0_nm, rx, ry):
    """Trace one labeled component's boundary, in nm. Sub-pixel, via marching squares."""
    from skimage import measure
    ys, xs = np.nonzero(lab == lid)
    # Work in the component's padded bounding box (fast, and the 1 px pad closes the contour).
    # Clamp the box to the array and take offsets FROM THE CLAMPED BOX, or edge masks shift.
    y0 = max(int(ys.min()) - 1, 0); y1 = min(int(ys.max()) + 2, lab.shape[0])
    x0 = max(int(xs.min()) - 1, 0); x1 = min(int(xs.max()) + 2, lab.shape[1])
    sub = np.zeros((y1 - y0 + 2, x1 - x0 + 2), dtype=float)
    sub[1:-1, 1:-1] = (lab[y0:y1, x0:x1] == lid).astype(float)
    cs = measure.find_contours(sub, 0.5)
    if not cs:
        return None
    c = max(cs, key=len)                      # the outer boundary, if a mask has a hole
    yy = c[:, 0] + y0 - 1
    xx = c[:, 1] + x0 - 1
    return np.column_stack([x0_nm + xx * rx, y0_nm + yy * ry])


def _check():
    """Reproduce the two validation numbers in this module's docstring."""
    import pandas as pd
    v = pd.read_csv("data/derived/dcv_appearance/fafb_em_panel_coords.csv")
    for nid, ct in [(5343148, "DNg80"), (2965016, "DN1pA"), (6692852, "KCg-m")]:
        w = v[v.nucleus_id == nid]
        zc = (w.z / 40).round().value_counts().idxmax() * 40
        sl = w[(w.z - zc).abs() <= w.equiv_diam / 2 + 20]
        polys, st = detection_masks("fafb", "soma", sl.x.median(), sl.y.median(), zc,
                                    1250.0, sl.x.values, sl.y.values)
        got = [p for p in polys if p is not None]
        # shoelace area -> equivalent diameter, against equiv_diam x 16 nm (dcv_units)
        d_mask = []
        for p in got:
            a = 0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1))
                          - np.dot(p[:, 1], np.roll(p[:, 0], 1)))
            d_mask.append(2 * np.sqrt(a / np.pi))
        keep = [k for k, p in enumerate(polys) if p is not None]
        d_tab = (sl.equiv_diam.values[keep] * 16.0) if len(keep) else np.array([])
        print(f"{ct}: {st['detections_with_mask']}/{st['detections_in_crop']} in-crop "
              f"detections have a mask, {st['merged_components']} merged; "
              f"median diam mask {np.median(d_mask):.1f} nm vs table {np.median(d_tab):.1f} nm")


if __name__ == "__main__":
    import sys
    if "--check" in sys.argv:
        _check()
    else:
        print(__doc__)
        for k, v in MODELS.items():
            print(f"  {k}: {v}")
