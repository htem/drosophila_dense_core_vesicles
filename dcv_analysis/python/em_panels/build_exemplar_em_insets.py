"""Circular EM zoom-in per exemplar cell type, for the chosen-cell-type panels (figure 1).

Each inset: real EM through the exemplar soma's chosen section, every detection there drawn as a
translucent mask of its own v6 16 nm instance, the crop clipped to a circle with a grey rim.
Which detections are drawn is decided upstream in export_em_coords_v6.py, which draws EVERY detection by
default. The insets show NP-DCVs only, so their coordinates MUST be exported with DCV_EM_NP_ONLY=1 (the triage network's
per-DCV call). Other detections are then left unmasked, which the legend says.
R/figures/panels_chosen_cell_types.R composites each PNG and STOPS if one on the page is missing.
On O2 the whole set is O2 script npdcv/run_all.sh stage galinsets (DCV_EM_OUT = its run folder).
Output: figures/figure_1/links/chosen_cts_<dataset>/em_inset_<cell type>.png

THE SAME INSETS FOR FIGURE S4, in the style of S3. One inset
per S4 row (lmem_np_gallery_<dataset>, R/figures/panels_lmem_galleries.R), of the row's first cell type in
LMEM_NP_TYPES: LMEM_TYPES below lists them. Sets `lmem_fafb` and `lmem_banc`, coordinates from the exporter's
insets_lmem_<dataset> jobs, PNGs in figures/figure_1/links/lmem_insets_<dataset>/. Same neuron rule (the type's member
with the most somatic detections), same NP-only call, same field, rim and bar as S3.

    DCV_EM_NP_ONLY=1 python3 O2 script export_em_coords_v6.py insets_fafb insets_banc   # selections + coords
    python3 python/em_panels/build_exemplar_em_insets.py banc fafb   # S3
    python3 python/em_panels/build_exemplar_em_insets.py fafb   # one dataset
    DCV_EM_NP_ONLY=1 python3 O2 script export_em_coords_v6.py insets_lmem_fafb insets_lmem_banc
    python3 python/em_panels/build_exemplar_em_insets.py lmem_fafb lmem_banc                            # S4
    DCV_EM_NP_ONLY=1 python3 O2 script export_em_coords_v6.py insets_fig2_banc
    python3 python/em_panels/build_exemplar_em_insets.py fig2_banc                                      # Figure 2 (D-F)

The tables carry both frames: xfw/yfw (the detector's, where the instance zarr is cut) and x/y
(the EM's: FAFB14 via a per-detection flywire2fafb, BANC unchanged). A mask moves by its own
detection's displacement plus one rigid residual, which refuses anything over 150 nm.
"""
import csv, os, re, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/
from common.plot_style import use_house_style  # noqa: E402
use_house_style()   # python/matplotlibrc, the house font
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from cloudvolume import CloudVolume

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # python/ (the shared packages)
OUT = os.environ.get("DCV_EM_OUT") or "."     # stands in for the repo root: the exporter's tables and the PNGs
from common.dcv_masks import instance_masks, draw_mask, mask_colour, em_view_centre

# out_dir must match where panels_chosen_cell_types.R reads the insets (figure_1/links).
DATASETS = {
    "banc": dict(
        em_src="precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0",
        coords="data/derived/dcv_appearance/banc_exemplar_em_coords.csv",
        out_dir="figures/figure_1/links/chosen_cts_banc",
        slab_nm=45),          # one BANC section
    "fafb": dict(
        em_src="precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_clahe",
        coords="data/derived/dcv_appearance/fafb_exemplar_em_coords.csv",
        out_dir="figures/figure_1/links/chosen_cts_fafb",
        slab_nm=40),          # one FAFB section
}
# Figure S4: one inset per row, of the row's FIRST type in panels_lmem_galleries.R LMEM_NP_TYPES (keep the two in step;
# the R side stops when a row has no inset). The exporter's insets_lmem_<dataset> jobs read this list.
LMEM_TYPES = {"fafb": ["ISN", "SEZ_NSC_CAPA", "DNp27", "Sm15", "Pm09", "MLt5", "Li03"],   # Pm09/MLt5/Li03: S4 optic-lobe rows
              "banc": ["EN27X010", "ENXXX012", "AN27X013", "AN05B100"]}   # AN05B100: CCHa1 row
for _d in ("fafb", "banc"):
    DATASETS[f"lmem_{_d}"] = dict(DATASETS[_d], dataset=_d, coords=f"data/derived/dcv_appearance/{_d}_lmem_em_coords.csv",
                                  out_dir=f"figures/figure_1/links/lmem_insets_{_d}", job=f"insets_lmem_{_d}")
# Figure 2 (D-F): the nine BANC exemplars of panels_chosen_cell_types.R build_figure2_exemplars(), selection in
# chosen_exemplars_fig2_banc.csv (exporter job insets_fig2_banc), PNGs beside the Figure 2 tiles.
DATASETS["fig2_banc"] = dict(DATASETS["banc"], dataset="banc", coords="data/derived/dcv_appearance/banc_fig2_em_coords.csv",
                             out_dir="figures/figure_2/links/exemplars_banc", job="insets_fig2_banc")
HALF_UM = 1.5          # a 3 um field. Re-run on O2 with the EM volumes.
BAR_UM = 0.5           # scale bar drawn in every inset; 500 nm
SPAN_NM, STEP_NM = 96, 8   # residual rigid registration search (safety net)


DCV_COLOUR = mask_colour()   # dcv_masks: one overlay colour (`dcv_em`) for every EM panel


def residual_shift(img, sl, x0, y0, res):
    """Rigid (dx, dy) in nm, within +-SPAN_NM, that puts the detections on the darkest EM."""
    best, best_v = (0.0, 0.0), np.inf
    H, W = img.shape
    for dy in np.arange(-SPAN_NM, SPAN_NM + 1, STEP_NM):
        for dx in np.arange(-SPAN_NM, SPAN_NM + 1, STEP_NM):
            px = ((sl.x.values + dx) - x0) / res[0]
            py = ((sl.y.values + dy) - y0) / res[1]
            ok = (px >= 0) & (px < W - 1) & (py >= 0) & (py < H - 1)
            if ok.sum() < 10:
                continue
            v = img[py[ok].astype(int), px[ok].astype(int)].mean()
            if v < best_v:
                best_v, best = v, (float(dx), float(dy))
    return best


def build(ds_name):
    """Write one inset PNG per cell type in this dataset's coordinate table."""
    ds = DATASETS[ds_name]
    em_ds = ds.get("dataset", ds_name)      # the EM / instance volume (lmem_fafb draws on FAFB)
    ds = dict(ds, coords=os.path.join(OUT, ds["coords"]), out_dir=os.path.join(OUT, ds["out_dir"]))
    if not os.path.exists(ds["coords"]):
        raise SystemExit(f"{ds['coords']} missing -- run DCV_EM_NP_ONLY=1 "
                         f"O2 script export_em_coords_v6.py {ds.get('job', 'insets_' + ds_name)} first.")
    ves = pd.read_csv(ds["coords"], dtype={"soma_id": str, "group_id": str})
    os.makedirs(ds["out_dir"], exist_ok=True)
    cv = CloudVolume(ds["em_src"], mip=0, use_https=True, fill_missing=True, progress=False)
    res = np.array(cv.resolution, dtype=float)
    b = cv.bounds

    for ct, v in ves.groupby("cell_type"):
        # The exporter wrote ONE section per exemplar: every row is a mask drawn in it.
        zc = float(v.z.iloc[0])
        sl = v
        # THE EXPORTER'S WINDOW, not the drawn masks' median (dcv_masks.em_view_centre)
        cx, cy = em_view_centre(sl)
        half_x = int(HALF_UM * 1000 / res[0]); half_y = int(HALF_UM * 1000 / res[1])
        ix, iy, iz = int(cx / res[0]), int(cy / res[1]), int(zc / res[2])
        x_lo = max(ix - half_x, b.minpt[0]); x_hi = min(ix + half_x, b.maxpt[0])
        y_lo = max(iy - half_y, b.minpt[1]); y_hi = min(iy + half_y, b.maxpt[1])
        ix, iy = (x_lo + x_hi) // 2, (y_lo + y_hi) // 2
        half_x, half_y = (x_hi - x_lo) // 2, (y_hi - y_lo) // 2
        img = np.squeeze(np.asarray(
            cv[ix - half_x: ix + half_x, iy - half_y: iy + half_y, iz: iz + 1])).T
        x0 = (ix - half_x) * res[0]; y0 = (iy - half_y) * res[1]
        dx, dy = residual_shift(img, sl, x0, y0, res)
        if abs(dx) > 150 or abs(dy) > 150:
            raise SystemExit(f"residual shift ({dx:.0f},{dy:.0f}) nm for {ct} exceeds 150 nm "
                             "-- alignment-version drift; investigate, do not absorb.")

        fig = plt.figure(figsize=(2.2, 2.2), dpi=300)
        ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
        ext = [x0 / 1000, (x0 + img.shape[1] * res[0]) / 1000,
               (y0 + img.shape[0] * res[1]) / 1000, y0 / 1000]
        ax.imshow(img, cmap="gray", extent=ext, interpolation="bilinear",
                  vmin=np.percentile(img, 1), vmax=np.percentile(img, 99))
        polys, _, mst = instance_masks(em_ds, float(sl.crop_cx_fw.iloc[0]), float(sl.crop_cy_fw.iloc[0]),
                                       int(sl.z_index.iloc[0]), HALF_UM * 1000 + 600,
                                       sl.group_id.astype("uint64"))
        n_drawn = 0
        for _, r in sl.iterrows():
            p = polys.get(int(r.group_id))
            if p is None:
                continue
            pu = np.column_stack([(p[:, 0] + (r.x - r.xfw) + dx) / 1000,
                                  (p[:, 1] + (r.y - r.yfw) + dy) / 1000])
            n_drawn += draw_mask(ax, pu, DCV_COLOUR, lw=0.5)
        if n_drawn < len(sl):
            print(f"  WARNING: {ct}: {len(sl) - n_drawn} of {len(sl)} detections have no instance "
                  "in the v6 volume -- a vintage mismatch, not something to paper over", flush=True)
        # circular mask + thin rim: the inset reads as a magnifier, not a second panel
        cxk, cyk = (ext[0] + ext[1]) / 2, (ext[2] + ext[3]) / 2
        rk = min(ext[1] - ext[0], ext[2] - ext[3]) / 2 * 0.98
        ax.add_patch(Circle((cxk, cyk), abs(rk), transform=ax.transData,
                            fill=False, ec="grey", lw=2.2))
        clip = Circle((cxk, cyk), abs(rk), transform=ax.transData)
        for art in ax.get_images() + ax.patches[:-1]:
            art.set_clip_path(clip)
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        # scale bar inside the lower rim (y runs downward in this extent), white with a thin dark halo so it reads on any EM
        by = cyk + 0.80 * abs(rk)
        ax.plot([cxk - BAR_UM / 2, cxk + BAR_UM / 2], [by, by], color="black", lw=3.4, solid_capstyle="butt", zorder=9)
        ax.plot([cxk - BAR_UM / 2, cxk + BAR_UM / 2], [by, by], color="white", lw=2.0, solid_capstyle="butt", zorder=10)
        # No length label on the bar: the inset is drawn ~0.3x on the page, so any label legible here
        # lands near 2 pt there. The legend states the bar is 500 nm.

        out = os.path.join(ds["out_dir"], f"em_inset_{re.sub(r'[^0-9A-Za-z_.-]', '_', ct)}.png")
        fig.savefig(out, dpi=300, transparent=True)
        plt.close(fig)
        print(f"  [{ds_name}] {ct}: shift ({dx:+.0f},{dy:+.0f}) nm, {n_drawn}/{len(sl)} "
              f"detections in section drawn -> {out}", flush=True)


if __name__ == "__main__":
    picked = sys.argv[1:] or list(DATASETS)
    for name in picked:
        if name not in DATASETS:
            raise SystemExit(f"unknown dataset {name!r}; choose from {list(DATASETS)}")
        build(name)
