"""
repro_fig1_em_overlay.py

Redraw figure 1(f) and 1(g)'s EM crops from our side, so each published panel can be compared
against the full v6/_reannot_v2 detection set on the same pixels.

  (f) soma    exemplar somata, detections from the SOMA model's per-vesicle export
  (g) presyn  the same three neurons at their most detection-rich presynaptic site,
              detections from the CELL model's per-slice shards

Three rows per panel, same crop and section in each column:
  EM only                 -- unmarked, to judge by eye
  as drawn in the paper   -- exactly the rows of dcv/data/dcv_new/fafb_*_em_coords.csv
  every v2 detection      -- every detection of that neuron in the same box and section

Rows 2 vs 3 is what the NP-only carve-out removes (DCV_EM_NP_ONLY).

THIS LOCAL EM IS FLYWIRE, NOT FAFB14, and getting that backwards is the trap. The paper
draws over the public CLAHE FAFB14 volume, so it transforms every detection FlyWire->FAFB14
first and its table carries both frames. $DCV_FAFB_VOLUMES/fafbv14-em-8nm with coord_offset
[8192, 0, 4] is in FlyWire (FAFB14.1) space instead, measured by sampling EM intensity at the
detection centres against the field median (DCVs are dark, so lower is better aligned):

    DNg80   paper x,y (FAFB14) -10.5   xfw,yfw (FlyWire) -74.5   best offset from FlyWire 0,0
    DNp29   paper x,y (FAFB14)  -1.9   xfw,yfw (FlyWire) -57.5   best offset from FlyWire 0,0

So use xfw/yfw and our global_x_nm/global_y_nm UNCHANGED here. An earlier version applied the
paper's shift and the circles sat 300-710 nm off -- 4-9 vesicle diameters, plainly visible.

  python repro_fig1_em_overlay.py            # both panels
  python repro_fig1_em_overlay.py soma       # one
"""
import glob, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd, pyarrow.parquet as pq, tensorstore as ts

# Detector tree (code, ground truth, checkpoints): set DCV_DETECTOR_ROOT.
ROOT = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
sys.path.insert(0, f"{ROOT}/inference/pipeline")
from utils import open_tensorstore_vol

# FAFB EM volumes: set DCV_FAFB_VOLUMES.
EM = "precomputed://" + os.environ.get("DCV_FAFB_VOLUMES", "/path/to/fafb_volumes") + "/fafbv14-em-8nm"
EM_OFF = [8192, 0, 4]
HALF, PX = 1250.0, 8
DRAWN, EXTRA, INK = "#2a78d6", "#eb6834", "#0b0b0b"

PANELS = {
    # key: (coords csv, id column, detection source, panel label)
    "soma":   (f"{ROOT}/dcv/data/dcv_new/fafb_em_panel_coords.csv", "nucleus_id",
               "soma", "figure 1(f)"),
    "presyn": (f"{ROOT}/dcv/data/dcv_new/fafb_presyn_em_coords.csv", "soma_id",
               "cell", "figure 1(g)"),
}
SOMA_PQ = f"{ROOT}/outputs/metadata/fafb/fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet"
CELL_SHARDS = f"{ROOT}/outputs/metadata/fafbcell_v6_thr0.8"


def shard_for(sec):
    """The per-slice cell shard holding this section (names carry their own z range)."""
    for f in sorted(glob.glob(os.path.join(CELL_SHARDS, "*.parquet"))):
        a, b = os.path.basename(f)[:-8].split("_")[2:4]
        if int(a[1:]) <= sec < int(b):
            return f
    raise SystemExit(f"no cell shard for section {sec}")


def detections(src, ids, secs):
    """Per-slice detections for these neurons, from whichever model the panel uses."""
    cols = ["global_x_nm", "global_y_nm", "global_z_nm", "group_id",
            "equivalent_diameter_area"]
    if src == "soma":
        out = []
        for b in pq.ParquetFile(SOMA_PQ).iter_batches(batch_size=4_000_000,
                                                      columns=cols + ["nucleus_id"]):
            d = b.to_pandas()
            d = d[d.nucleus_id.astype("uint64").isin(ids)]
            if len(d):
                out.append(d.rename(columns={"nucleus_id": "key"}))
        return pd.concat(out)
    out = []
    for sec in sorted({int(round(s / 40)) for s in secs}):
        d = pd.read_parquet(shard_for(sec), columns=cols + ["root_id"])
        d = d[d.root_id.astype("uint64").isin(ids)]
        if len(d):
            out.append(d.rename(columns={"root_id": "key"}))
    return pd.concat(out) if out else pd.DataFrame(columns=cols + ["key"])


def build(which):
    csv, idc, src, label = PANELS[which]
    c = pd.read_csv(csv)
    g = c.groupby(["cell_type", idc]).agg(
        cx=("crop_cx_fw", "first"), cy=("crop_cy_fw", "first"),
        z=("z", "first")).reset_index().rename(columns={idc: "key"})
    v2 = detections(src, set(g.key.astype("uint64")), g.z.tolist())

    ctx = ts.Context({"cache_pool": {"total_bytes_limit": 2_000_000_000}})
    em = open_tensorstore_vol(EM, [PX, PX, 40], ctx, coord_offset=EM_OFF)

    n = len(g)
    fig, ax = plt.subplots(3, n, figsize=(3.3 * n, 10.2))
    for j, r in g.iterrows():
        sub = c[c[idc] == r.key]
        x0, y0 = r.cx - HALF, r.cy - HALF            # FlyWire nm; this EM's own frame
        sec = int(round(r.z / 40))
        img = np.squeeze(np.asarray(em[int(x0 / PX):int(x0 / PX) + int(2 * HALF / PX),
                                       int(y0 / PX):int(y0 / PX) + int(2 * HALF / PX),
                                       sec:sec + 1])).astype(np.float32).T
        lo, hi = np.percentile(img, [1, 99])
        s = v2[(v2.key.astype("uint64") == np.uint64(r.key)) & (v2.global_z_nm == r.z)]
        s = s[s.global_x_nm.between(x0, x0 + 2 * HALF) &
              s.global_y_nm.between(y0, y0 + 2 * HALF)].drop_duplicates("group_id")
        drawn = set(sub.group_id.astype("int64"))
        dcol = "equiv_diam" if "equiv_diam" in sub.columns else "equivalent_diameter_area"

        for row, (title, mode) in enumerate((
                (f"{r.cell_type}\nEM only", None),
                (f"as drawn in {label}\n{len(drawn)} circles", "drawn"),
                (f"every v2 detection\n{len(s)} circles", "all"))):
            a = ax[row, j]
            a.imshow(img, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest",
                     extent=[x0, x0 + 2 * HALF, y0 + 2 * HALF, y0])
            if mode == "drawn":
                for _, q in sub.iterrows():
                    a.add_patch(plt.Circle((q.xfw, q.yfw), q[dcol] * 8 / 2,
                                           fill=False, ec=DRAWN, lw=1.1))
            elif mode == "all":
                for _, q in s.iterrows():
                    k = int(q.group_id) in drawn
                    a.add_patch(plt.Circle(
                        (q.global_x_nm, q.global_y_nm), q.equivalent_diameter_area * 8 / 2,
                        fill=False, ec=DRAWN if k else EXTRA, lw=1.1,
                        ls="-" if k else (0, (2, 1.4))))
            a.set_xlim(x0, x0 + 2 * HALF); a.set_ylim(y0 + 2 * HALF, y0)
            a.set_xticks([]); a.set_yticks([])
            for sp in a.spines.values():
                sp.set_color("#dcdbd6")
            a.set_title(title, fontsize=9, color=INK, pad=5)
        ax[2, j].plot([x0 + 150, x0 + 650], [y0 + 2 * HALF - 150] * 2, color="white", lw=2.5)
        ax[2, j].text(x0 + 400, y0 + 2 * HALF - 200, "500 nm", color="white",
                      fontsize=7.5, ha="center", va="bottom")
        print(f"  {r.cell_type:8s} sec {sec}  drawn {len(drawn):>3}  all v2 {len(s):>3}")

    fig.suptitle(f"{label} crops redrawn — solid blue = drawn in the paper, "
                 f"dashed orange = detected by v6 but omitted by the NP-only carve-out",
                 fontsize=11.5, color=INK, x=0.012, ha="left", y=0.997)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = f"{ROOT}/eval/figures/soma/repro_fig1{'f' if which=='soma' else 'g'}_em_overlay.png"
    fig.savefig(out, dpi=190, bbox_inches="tight", facecolor="white")
    fig.savefig(out.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    print(f"  wrote {out}\n")


if __name__ == "__main__":
    for w in (sys.argv[1:] or ["soma", "presyn"]):
        print(f"=== {PANELS[w][3]}")
        build(w)
