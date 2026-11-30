"""BANC EM strip: one section through each of four ground-truth somata, detections as masks.

RETIRED: no page draws soma_dcv_em_exemplars_banc and build_paper.sh no longer runs it; kept
because O2 script export_em_coords_v6.py imports HALF_UM from here.
BANC counterpart of build_soma_em_panel.py (FAFB). BANC coordinates are native, so there is no
cross-alignment transform; one rigid per-panel shift (printed, refused above 150 nm) guards
against alignment-version drift.
Input: data/derived/dcv_appearance/banc_em_panel_coords.csv. Output: figures/figure_1/links/soma_dcv_em_exemplars_banc*.

    python3 O2 script export_em_coords_v6.py banc_soma   # writes the selection + coords
    python3 python/em_panels/build_banc_em_panel.py
"""
import os, sys, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/
from common.plot_style import use_house_style  # noqa: E402
use_house_style()   # python/matplotlibrc, the house font (matplotlib no longer finds it in the working directory)
import matplotlib.pyplot as plt
from cloudvolume import CloudVolume

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # python/ (the shared packages)
from common.dcv_masks import instance_masks, draw_mask, mask_colour, em_view_centre

EM_SRC = "precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0"
COORDS = "data/derived/dcv_appearance/banc_em_panel_coords.csv"
OUT = "figures/figure_1/links/soma_dcv_em_exemplars_banc"
HALF_UM = 6.0



def _pdf_width_in(path):
    """Width of a PDF's first page in inches, or None if it cannot be measured."""
    try:
        from pypdf import PdfReader
        return float(PdfReader(path).pages[0].mediabox.width) / 72.0
    except Exception:
        pass
    try:
        import subprocess
        out = subprocess.run(["pdfinfo", path], capture_output=True, text=True, timeout=20).stdout
        for line in out.splitlines():
            if line.startswith("Page size:"):
                return float(line.split()[2]) / 72.0
    except Exception:
        pass
    return None


def _fit_ink_width(fig, probe_pdf, target_in, tol=0.01, max_iter=5):
    """Rescale `fig` until its bbox_inches="tight" output is `target_in` wide.

    Iterates (one correction does not converge: the tight-bbox offset scales with figsize).
    Multiplies by target/measured, so it works whether `tight` trims or expands.
    """
    w, h = fig.get_size_inches()
    measured = None
    for i in range(max_iter):
        fig.set_size_inches(w, h)
        fig.savefig(probe_pdf, dpi=300, bbox_inches="tight", facecolor="white")
        measured = _pdf_width_in(probe_pdf)
        if measured is None:
            sys.stderr.write(
                "build_banc_em_panel: WARNING -- cannot measure %s (no pypdf, no pdfinfo), so the "
                "panel is saved at figsize %.2f in UNVERIFIED. It may not draw at the contract's "
                "%.2f in of ink, which shrinks its text against every neighbour on the page.\n"
                % (probe_pdf, w, target_in))
            return None
        if abs(measured - target_in) < tol:
            sys.stderr.write("build_banc_em_panel: ink width %.3f in after %d pass(es).\n"
                             % (measured, i + 1))
            return measured
        w = w * target_in / measured
    sys.stderr.write(
        "build_banc_em_panel: WARNING -- ink width did not converge in %d passes (last %.3f in "
        "against a target of %.3f). The panel is saved anyway; check it against the contract.\n"
        % (max_iter, measured, target_in))
    return measured

# `dcv_em`, not `dcv`: the house DCV colour has the lightness of grey EM and vanishes on it.
DCV_COLOUR = mask_colour()   # dcv_masks: one overlay colour (`dcv_em`) for every EM panel


def residual_shift(img, sl, x0, y0, res, span_nm=96, step_nm=8):
    """One rigid (dx, dy) per panel minimising mean EM intensity at detection centers."""
    best, best_v = (0.0, 0.0), np.inf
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


def main():
    """Draw the strip, fit it to the contract ink width, write PNG/PDF, _main copies and labs."""
    if not os.path.exists(COORDS):
        raise SystemExit(f"{COORDS} missing -- run O2 script export_em_coords_v6.py banc_soma "
                         "first. Refusing to guess a soma selection here.")
    ves = pd.read_csv(COORDS, dtype={"group_id": str})
    panels = ves[["nucleus_id", "cell_type", "banc_region"]].drop_duplicates("nucleus_id")
    cv = CloudVolume(EM_SRC, mip=0, use_https=True, fill_missing=True, progress=False)
    res = np.array(cv.resolution, dtype=float)
    print(f"volume resolution: {res.tolist()} nm", flush=True)

    # Ink width from the slot (full page width): PAGE_W / PANEL_SCALE. _fit_ink_width() below
    # measures the saved output and adjusts, so no trim constant is needed.
    PANEL_INK_W_IN = 10.96      # = PAGE_W / PANEL_SCALE, from assemble_manuscript.R
    fig, axes = plt.subplots(1, len(panels),
                             figsize=(PANEL_INK_W_IN, 3.4), dpi=300)
    for ax, (_, row) in zip(np.atleast_1d(axes), panels.iterrows()):
        v = ves[ves.nucleus_id == row.nucleus_id]
        zc = float(v.z.iloc[0])     # the exporter wrote ONE section per soma
        sl = v
        # Centre on the exporter's view window (dcv_masks.em_view_centre), not the drawn masks' median.
        cx, cy = em_view_centre(sl)
        halfpx_x = int(HALF_UM * 1000 / res[0]); halfpx_y = int(HALF_UM * 1000 / res[1])
        ix, iy, iz = int(cx / res[0]), int(cy / res[1]), int(zc / res[2])
        # Clamp to the volume bounds: an off-volume crop comes back truncated and breaks extents.
        b = cv.bounds
        x_lo = max(ix - halfpx_x, b.minpt[0]); x_hi = min(ix + halfpx_x, b.maxpt[0])
        y_lo = max(iy - halfpx_y, b.minpt[1]); y_hi = min(iy + halfpx_y, b.maxpt[1])
        if (x_hi - x_lo, y_hi - y_lo) != (2 * halfpx_x, 2 * halfpx_y):
            print(f"  {row.cell_type}: crop clamped to volume bounds "
                  f"({x_hi - x_lo}x{y_hi - y_lo} px of {2*halfpx_x}x{2*halfpx_y})", flush=True)
        ix, iy = (x_lo + x_hi) // 2, (y_lo + y_hi) // 2
        halfpx_x, halfpx_y = (x_hi - x_lo) // 2, (y_hi - y_lo) // 2
        img = np.squeeze(np.asarray(
            cv[ix - halfpx_x: ix + halfpx_x, iy - halfpx_y: iy + halfpx_y, iz: iz + 1])).T
        x0 = (ix - halfpx_x) * res[0]; x1 = (ix + halfpx_x) * res[0]
        y0 = (iy - halfpx_y) * res[1]; y1 = (iy + halfpx_y) * res[1]
        ext = [(x0 - cx) / 1000, (x1 - cx) / 1000, (y1 - cy) / 1000, (y0 - cy) / 1000]
        ax.imshow(img, cmap="gray", extent=ext, interpolation="bilinear",
                  vmin=np.percentile(img, 1), vmax=np.percentile(img, 99))
        dx, dy = residual_shift(img, sl, x0, y0, res)
        if abs(dx) > 150 or abs(dy) > 150:
            raise SystemExit(f"residual shift ({dx:.0f},{dy:.0f}) nm for {row.cell_type} exceeds "
                             "150 nm -- alignment-version drift; investigate, do not absorb.")
        print(f"  {row.cell_type}: residual rigid shift ({dx:+.0f}, {dy:+.0f}) nm, "
              f"{len(sl):,} DCVs in section", flush=True)
        # Draw each detection's v6 instance mask (keyed on group_id); BANC is native, so a mask
        # moves only by the rigid residual.
        polys, _, mst = instance_masks("banc", float(sl.crop_cx_fw.iloc[0]), float(sl.crop_cy_fw.iloc[0]),
                                       int(sl.z_index.iloc[0]), HALF_UM * 1000 + 1000,
                                       sl.group_id.astype("uint64"))
        n_drawn = sum(draw_mask(ax, np.column_stack([(p[:, 0] + dx - cx) / 1000, (p[:, 1] + dy - cy) / 1000]),
                                DCV_COLOUR) for p in polys.values() if p is not None)
        if n_drawn < len(sl):
            print(f"  WARNING: {row.cell_type}: {len(sl) - n_drawn} of {len(sl)} detections have no v6 instance",
                  flush=True)
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        region = "nerve cord" if row.banc_region == "ventral_nerve_cord" else "brain"
        # 9 pt authored draws at ~5 pt on the page (the 5 pt floor) after scaling.
        ax.set_title(f"{row.cell_type}  ({region})\n{len(sl):,} DCVs in section",
                     fontsize=9, pad=3)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)

    a0 = np.atleast_1d(axes)[0]
    a0.plot([-HALF_UM + 0.6, -HALF_UM + 2.6], [HALF_UM - 0.8] * 2, "-", c="w", lw=1.6)
    a0.text(-HALF_UM + 1.6, HALF_UM - 1.1, "2 µm", color="w", ha="center", va="bottom", fontsize=9)

    fig.subplots_adjust(left=0.005, right=0.995, top=0.86, bottom=0.02, wspace=0.03)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    _fit_ink_width(fig, f"{OUT}.pdf", PANEL_INK_W_IN)
    for e in ("png", "pdf"):
        fig.savefig(f"{OUT}.{e}", dpi=300, bbox_inches="tight", facecolor="white")
        shutil.copyfile(f"{OUT}.{e}", f"{OUT}_main.{e}")
    with open(f"{OUT}.labs.tsv", "w") as fh:
        fh.write("field\ttext\n")
        fh.write("title\tThe transferred detector, seen through BANC ground-truth somata\n")
        fh.write("subtitle\t" + (
            "BANC EM (aligned v0), one section through each of four ground-truth somata, chosen as "
            "the plane holding the most detections. Each detection of the soma passing through that "
            "section is drawn as a translucent mask, its own instance in the current model's 16 nm "
            "instance segmentation (v6, BANC _v2 export), over 8 nm EM. BANC coordinates are native, so no cross-alignment "
            "transform is applied; one rigid per-panel shift (printed at build time, bounded at "
            "150 nm) registers any alignment-version drift. Three of the four somata are nerve cord, which is what BANC adds over FAFB. "
            "Scale bar 2 um.") + "\n")
    print(f"wrote {OUT}.png / .pdf (+ _main + .labs.tsv)", flush=True)


if __name__ == "__main__":
    main()
