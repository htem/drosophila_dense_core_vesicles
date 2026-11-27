"""
generate_instance_seg_cell_level.py
-----------------------------------
Whole-cell DCV instance segmentation and per-neuron attribution.

The per-soma pipeline (generate_per_soma_instance_seg_v2.py) iterates NEURONS: mesh ->
bounding box -> download that neuron's mask -> detect -> keep instances whose centroid is
inside. That works because a soma is compact. A whole arbor is not: its bounding box spans
a large fraction of the brain, is almost entirely empty, and overlaps its neighbours', so
summed over ~110k neurons the volume would be fetched many times over.

This script inverts the loop: iterate the VOLUME once, and let the segmentation say who
owns each DCV.

    for each z-slab (one SLURM array task, with a z halo):
        for each xy block (with an xy halo):
            threshold the DCV prediction
            deployed watershed + 3D IoU stitch, at 16 nm
            majority-vote each instance's voxels against flywire_v141_m783
            keep instances whose centroid lies in the block CORE   (no double counting)
        write one parquet shard

Cost is proportional to tissue volume once, not to neuron count.

Why the pieces are what they are
--------------------------------
* 16 nm. The deployed instance segmentation runs at 16 nm (generate_per_soma_instance_seg_v2
  reads the prediction with an xy stride of 2), and the reported object-level metrics in
  eval/ are measured there. flywire_v141_m783 also publishes a 16_16_40 scale, so the DCV
  labels and the segmentation land on the same grid with no resampling.

* Root ids, not supervoxels. gs://flywire_v141_m783 is a flat materialised segmentation, so
  a voxel read returns a v783 root id directly -- verified against
  fafb_783_meta_with_nucleusmeta.parquet, 15/15 nucleus positions returning the neuron's
  own fafb_783_id. No CAVE round-trip, which is what makes ~1e8 objects affordable. The
  ids are frozen at materialisation 783 and join directly to that table; proofreading after
  v783 is not reflected.

* Majority vote, not centroid lookup. A DCV is ~100 nm and may abut a membrane, so the
  single centroid voxel can fall in the neighbour. Voting over the instance's voxels costs
  nothing extra (the label mask is already in hand) and yields a purity score, which is
  kept per DCV so assignment quality can be re-thresholded without recomputing.

* Ownership by centroid at block borders. Blocks overlap by a halo so that objects crossing
  a border are segmented whole; an object is then emitted by exactly one block -- the one
  containing its centroid. Same trick v2 uses for masks, reused here for tiling.

Coverage caveat
---------------
The segmentation is smaller than the EM: at 16 nm it spans x[5100,59200) y[1440,29600)
z[16,7062) against the EM's x[4096,67584) y[0,36864) z[4,7064). DCVs outside that box can
never be attributed; they are emitted with root_id 0 and reason "out_of_bounds" so the
fraction is measurable rather than silently dropped.

Usage
-----
# one block, for testing (prints a summary, writes nothing unless --out-dir given)
python generate_instance_seg_cell_level.py --config ../configs/fafb_cell_783_localem.yaml \
    --z-start 3604 --z-size 16 --x0 70000 --y0 30000 --block-xy 4096 --dry-run

# one z-slab as a SLURM array task
SLURM_ARRAY_TASK_ID=36 python generate_instance_seg_cell_level.py \
    --config ../configs/fafb_cell_783_localem.yaml --slices-per-task 100 \
    --out-dir ../../outputs/cell_dcvs
"""

import argparse
import json
import os
import shutil
import sys
import time

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
import tensorstore as ts
import yaml

from utils import open_tensorstore_vol, segment_dcvs_watershed_par, stitch_2d_labels_to_3d
import subpixel_geometry as SPG

# The prediction volume is written at 8 nm by inference.py. PRED_STRIDE sets the grid the
# INSTANCES are formed on: 2 -> 16 nm (what the per-soma pipeline deploys), 1 -> 8 nm (the
# resolution the watershed parameters were actually tuned at -- see --pred-stride).
# Reassigned from --pred-stride in main; every use reads the global at call time.
PRED_NM = 8                 # the prediction zarr's own xy resolution, fixed by inference.py
# xy chunk of the output label volume, in voxels of the instance grid. See open_label_zarr.
LABEL_CHUNK_XY = 2048
PRED_STRIDE = 2
# xy decimation applied to the EM read, mirroring inference.py's reader. 1 = read the
# configured mip directly. 2 = read a 4 nm volume and take [::2, ::2] to land on the
# 8 nm grid. BANC needs 2: its predictions were made that way (EM-4nm decimated, phase
# 0,0) and EM-sharded-8nm-jpegq75 is a DIFFERENT rendition of 8 nm -- jpeg q75 smooths,
# measurably compressing contrast ~3%, which lands straight on std_intensity,
# contrast_ratio and contrast_cnr, the features the FAFB-vs-BANC vesicle-kind UMAP runs
# on. Costs ~13% of task runtime (EM read 0.11 h -> 0.20 h per 20-slice task) and ~1.1 GB
# of transient peak, which is cheap enough that there is no reason to accept the mismatch.
EM_DECIMATE = 1
SEG_PATH_KEY = "segmentation"
DEFAULT_SEG_MIP = [16, 16, 40]

# Instance forming, matching the deployed pipeline (inference/pipeline/utils.py)
IOU_THRESH = 0.15
MIN_OVERLAP_PX = 3

# Enriched-metric geometry, copied from generate_enriched_dcv_metrics.py's COMPUTE_RES == 8
# branch so the columns mean the same thing as the per-soma outputs.
DIL_ITER, ERO_ITER, CROP_PAD = 4, 2, 6


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--threshold", type=float, default=None,
                   help="Probability threshold; default = the config's model.probability_threshold")
    p.add_argument("--pred-stride", type=int, default=PRED_STRIDE, choices=[1, 2],
                   help="xy stride on the 8 nm prediction, i.e. the grid instances are "
                        "formed on. 2 -> 16 nm, matching what the per-soma pipeline "
                        "deploys. 1 -> 8 nm, matching the resolution the watershed was "
                        "tuned at: SEED_MIN_DISTANCE=4 means 32 nm at 8 nm but 64 nm at "
                        "16 nm, and SEED_SMOOTH_SIGMA=1 likewise doubles, so the deployed "
                        "16 nm pass suppresses seeds far harder than anything that was "
                        "validated and should under-split touching DCVs. Costs ~4x the xy "
                        "voxels. Attribution stays at 16 nm either way -- "
                        "flywire_v141_m783 publishes no finer scale -- and is upsampled "
                        "to the instance grid.")
    p.add_argument("--seg-mip", type=int, nargs=3, default=DEFAULT_SEG_MIP,
                   help="Segmentation scale to attribute against (default 16 16 40)")

    # --- what to process: either an explicit block, or a z-slab by array id
    p.add_argument("--slices-per-task", type=int, default=100)
    p.add_argument("--z-start", type=int, default=None,
                   help="Absolute z to start at; overrides SLURM_ARRAY_TASK_ID")
    p.add_argument("--z-size", type=int, default=None, help="Number of z (default slices-per-task)")
    p.add_argument("--x0", type=int, default=None, help="Single xy block at this x (8 nm coords)")
    p.add_argument("--y0", type=int, default=None)

    p.add_argument("--block-xy", type=int, default=8192,
                   help="xy block size in 8 nm px (memory knob; 8192 -> 4096 px at 16 nm)")
    p.add_argument("--halo-xy", type=int, default=64,
                   help="xy overlap in 8 nm px, >= the largest expected DCV")
    p.add_argument("--halo-z", type=int, default=3, help="z overlap in sections")

    p.add_argument("--min-purity", type=float, default=0.6,
                   help="Flag (not drop) instances whose winning root id holds less than this")
    p.add_argument("--min-voxels", type=int, default=0,
                   help="Drop instances below this many 16 nm voxels (0 = keep all; the size "
                        "floor is better applied downstream from the stored voxel count)")
    p.add_argument("--n-jobs", type=int, default=8)

    p.add_argument("--enriched", action="store_true",
                   help="Also compute per-object EM intensity metrics (ring/core/shell "
                        "contrast) in this pass, so no second pass over the volume is "
                        "needed. Definitions match generate_enriched_dcv_metrics.py at "
                        "COMPUTE_RES=8.")
    p.add_argument("--enriched-table-only", action="store_true",
                   help="Keep only DCVs on a neuron in the config's full_table_path "
                        "(falling back to soma_table_path). NB with --enriched this DROPS "
                        "the other objects from the table entirely -- they get no row at "
                        "all, not merely a row without intensity columns -- because the "
                        "enriched path returns the per-slice frame, which is built only "
                        "for the neurons that pass. They remain in the label volume, "
                        "which is written unfiltered.")
    p.add_argument("--enriched-min-voxels", type=int, default=0,
                   help="Also skip enriched metrics for objects below this many 16 nm "
                        "voxels (20 ~ 80 nm, i.e. DCV scale). Bigger lever than "
                        "--enriched-table-only if the intensity work is the bottleneck.")
    p.add_argument("--label-zarr", default=None,
                   help="Also write 16 nm instance labels here, with globally unique "
                        "uint64 ids. Only the block CORE is written, so tasks never race.")
    p.add_argument("--id-stride", type=int, default=100_000_000,
                   help="Label ids for slab i start at i*stride, and the slab's share is "
                        "split evenly between its blocks so a block's ids do not depend on "
                        "how many objects earlier blocks found (see --resume). Measured: a "
                        "dense slab used 1.1e6 ids over 378 blocks, worst block ~3e4.")
    p.add_argument("--out-dir", default=None, help="Write a parquet shard here")
    p.add_argument("--resume", action="store_true", default=True,
                   help="Checkpoint each xy block to <out-dir>/_partial/<slab>/ and skip "
                        "blocks already done, so a timeout or crash costs one block "
                        "(~25 s) instead of the whole slab (~2.5 h). On by default.")
    p.add_argument("--no-resume", dest="resume", action="store_false",
                   help="Process every block and keep nothing on disk until the slab ends")
    p.add_argument("--dry-run", action="store_true", help="Summarise only, write nothing")
    p.add_argument("--overwrite", action="store_true",
                   help="Recompute a slab whose shard already exists (default: skip it)")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--profile", action="store_true",
                   help="Time each stage per block and print a cumulative breakdown, to see "
                        "where the pass actually spends its time")
    return p.parse_args()


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)


def open_label_zarr(path, pred_domain, ctx):
    """uint64 label volume on the instance grid (8*PRED_STRIDE nm).

    Chunks are LABEL_CHUNK_XY square and the tiling origin is snapped to a multiple of it
    (see main), so every block write covers whole chunks: no read-modify-write. That is not
    a micro-optimisation -- unaligned writes are what left chunks longer than their blosc
    header claimed in the 8 nm prediction volume, and what made tensorstore take a per-chunk
    .__lock whose stale leftovers then wedged eight sections for hours.

    2048, not 512: at --pred-stride 1 this volume is 8 nm, so 512 chunks would mean ~250M
    files for FAFB. 2048 brings that to ~16M. It must stay a multiple of PRED_STRIDE's
    chunk arithmetic in main."""
    shape = [int(pred_domain[0].exclusive_max) // PRED_STRIDE,
             int(pred_domain[1].exclusive_max) // PRED_STRIDE,
             int(pred_domain[2].exclusive_max)]
    return ts.open({
        "driver": "zarr",
        # tensorstore's file kvstore requires an absolute path
        "kvstore": {"driver": "file", "path": os.path.abspath(path)},
        # fill_value 0 (not null) so tensorstore omits all-zero chunks entirely:
        # ~99.5% of voxels are background, and with a null fill it cannot tell a written
        # zero from an unwritten voxel, so every core chunk got stored.
        "metadata": {"shape": shape, "chunks": [LABEL_CHUNK_XY, LABEL_CHUNK_XY, 1],
                     "dtype": "<u8", "dimension_separator": "/", "fill_value": 0},
        "create": True, "open": True,
    }, context=ctx).result()


def open_volumes(cfg, seg_mip, ctx, want_em=False):
    """DCV prediction (zarr, 8 nm) and the flat segmentation (precomputed, seg_mip)."""
    pred = ts.open({
        "driver": "zarr",
        "kvstore": {"driver": "file", "path": os.path.abspath(cfg["global_dcvs"]["path"])},
        "open": True,
    }, context=ctx).result()
    seg = open_tensorstore_vol(cfg[SEG_PATH_KEY]["path"], seg_mip, ctx,
                               coord_offset=cfg[SEG_PATH_KEY].get("coord_offset"))
    em = None
    if want_em:
        em = open_tensorstore_vol(cfg["highres_em"]["path"], cfg["highres_em"]["mip"], ctx,
                                  coord_offset=cfg["highres_em"].get("coord_offset"))
    return pred, seg, em


def block_grid(lo, hi, size, halo):
    """Yield (core_lo, core_hi, read_lo, read_hi) covering [lo, hi) with an overlap."""
    for a in range(lo, hi, size):
        b = min(a + size, hi)
        yield a, b, max(lo, a - halo), min(hi, b + halo)


def attribute(labels_xyz, seg_xyz, min_purity):
    """Majority-vote each instance's voxels against the segmentation.

    labels_xyz : uint32 (X, Y, Z) instance labels, ids dense-ish from 1
    seg_xyz    : uint64 (X, Y, Z) root ids on the same grid, or None if out of bounds
    -> (root_id, purity, n_voxels) arrays indexed by instance id (index 0 unused)
    """
    n_max = int(labels_xyz.max())
    if n_max == 0:
        z = np.zeros(1, dtype=np.uint64)
        return z, np.zeros(1, np.float32), np.zeros(1, np.int64)

    fg = labels_xyz > 0
    lab = labels_xyz[fg].astype(np.int64)
    n_vox = np.bincount(lab, minlength=n_max + 1)

    if seg_xyz is None:                      # entirely outside the segmented box
        return (np.zeros(n_max + 1, dtype=np.uint64),
                np.zeros(n_max + 1, np.float32), n_vox)

    sid, inv = np.unique(seg_xyz[fg], return_inverse=True)   # compact the root ids
    # one bincount over (instance, seg) pairs -> votes; instances are sparse so this is small
    pair = lab * len(sid) + inv
    votes = np.bincount(pair, minlength=(n_max + 1) * len(sid)).reshape(n_max + 1, len(sid))
    win = votes.argmax(axis=1)
    top = votes[np.arange(n_max + 1), win]
    tot = votes.sum(axis=1)
    root = sid[win].astype(np.uint64)
    purity = np.divide(top, tot, out=np.zeros(n_max + 1, np.float64),
                       where=tot > 0).astype(np.float32)
    return root, purity, n_vox


def enriched_rows(labels_xyz, group_of_label, inst_xyz, em_xyz, ids2d, id_base,
                  x_off16, y_off16, z_off, seg_mip, pred8_xyz=None, threshold=None,
                  em4_xyz=None):
    """Per-SLICE metrics, one row per 2D watershed object -- the granularity
    generate_enriched_dcv_metrics.py writes and build_fafb_neuron_dcv_features_enriched.py
    reads (it does its own 3D dedup via groupby(group_id).area.idxmax()).

    Geometry is measured on the mask UPSAMPLED to 8 nm, matching that script's
    COMPUTE_RES=8 branch, so `area` and `eccentricity` are in the units its filters assume
    (area 12-400, eccentricity < 0.82).

        ring  = dilate(mask) minus mask, excluding voxels owned by another object
        core  = erode(mask);   shell = mask minus core

    SHAPE (area, perimeter, equivalent_diameter_area, axis lengths, eccentricity, solidity,
    core_area) is measured on the 8 nm PROBABILITY when pred8_xyz is given: the outline is the
    iso-line at `threshold`, traced with sub-pixel interpolation (subpixel_geometry.py). The
    binary-mask values move in 16 nm steps and depend on where the vesicle sits on that grid,
    so they are kept only as crop_<name>. Intensity metrics still use the binary regions.
    When the EM was read at 4 nm (em4_xyz; BANC), the same shape is ALSO measured on the EM's
    own half-contrast edge at 4 nm (subpixel_geometry.measure_em), as em_<name>, in 8 nm px.
    """
    from skimage.measure import regionprops
    objs = ndi.find_objects(labels_xyz)
    rows = []
    for L in ids2d:
        sl = objs[L - 1]
        if sl is None:
            continue
        z16 = sl[2].start                      # a 2D label lives in exactly one slice
        m16 = (labels_xyz[sl[0], sl[1], z16] == L)
        if not m16.any():
            continue
        other16 = (labels_xyz[sl[0], sl[1], z16] != 0) & ~m16

        k = PRED_STRIDE
        m8 = np.repeat(np.repeat(m16, k, 0), k, 1)
        o8 = np.repeat(np.repeat(other16, k, 0), k, 1)
        x0, y0 = sl[0].start * k, sl[1].start * k
        pad = CROP_PAD
        xa, xb = max(x0 - pad, 0), min(x0 + m8.shape[0] + pad, em_xyz.shape[0])
        ya, yb = max(y0 - pad, 0), min(y0 + m8.shape[1] + pad, em_xyz.shape[1])
        img = em_xyz[xa:xb, ya:yb, z16]
        mask = np.zeros(img.shape, bool); other = np.zeros(img.shape, bool)
        mask[x0 - xa:x0 - xa + m8.shape[0], y0 - ya:y0 - ya + m8.shape[1]] = m8
        other[x0 - xa:x0 - xa + o8.shape[0], y0 - ya:y0 - ya + o8.shape[1]] = o8
        if not mask.any():
            continue

        ring = ndi.binary_dilation(mask, iterations=DIL_ITER) & ~mask & ~other
        core = ndi.binary_erosion(mask, iterations=ERO_ITER)
        shell = mask & ~core
        vo, vr, vc, vs = img[mask], img[ring], img[core], img[shell]

        pr = regionprops(mask.astype(np.uint8))[0]      # geometry at 8 nm
        mo = float(vo.mean()); so = float(vo.std())
        mr = float(vr.mean()) if vr.size else np.nan
        sr = float(vr.std()) if vr.size else np.nan
        binary_shape = {"area": float(pr.area), "perimeter": float(pr.perimeter),
                        "equivalent_diameter_area": float(pr.equivalent_diameter_area),
                        "major_axis_length": float(pr.major_axis_length),
                        "minor_axis_length": float(pr.minor_axis_length),
                        "eccentricity": float(pr.eccentricity), "solidity": float(pr.solidity),
                        "core_area": float(vc.size)}
        if pred8_xyz is not None:
            # same 8 nm crop window as the EM; probability in the zarr's uint8 scale
            prob = pred8_xyz[xa:xb, ya:yb, z16]
            shape = SPG.measure(prob, mask, other, threshold * 255.0, ero_px=ERO_ITER, return_outline=True)
            conf = SPG.confidence(prob, mask, other)
        else:
            shape = SPG.nan_shape(); conf = {k: np.nan for k in SPG.CONFIDENCE_COLUMNS}
        if em4_xyz is not None:
            # 4 nm window = the 8 nm window x 2; masks nearest-upsampled again (selectors only)
            e4 = em4_xyz[2 * xa:2 * xb, 2 * ya:2 * yb, z16]
            m4 = np.repeat(np.repeat(mask, 2, 0), 2, 1)[:e4.shape[0], :e4.shape[1]]
            o4 = np.repeat(np.repeat(other, 2, 0), 2, 1)[:e4.shape[0], :e4.shape[1]]
            em_shape = SPG.measure_em(e4, m4, o4, ero_px=ERO_ITER, px_scale=2, return_outline=True)
        else:
            em_shape = SPG.nan_shape()
        # appearance against the outline: the 4 nm EM's own (BANC), else the probability outline on the 8 nm EM
        if em_shape["subpixel_ok"]:
            ap, ap_src = SPG.appearance(e4, em_shape["outline"], o4, 4), 1
        elif shape["subpixel_ok"]:
            ap, ap_src = SPG.appearance(img, shape["outline"], other, PRED_NM), 2
        else:
            ap, ap_src = SPG.nan_appearance(), 0
        rows.append({
            "group_id": np.uint64(int(group_of_label[L]) + id_base),
            "label": np.uint64(L),
            "z": int(z16 + z_off),
            # geometry, 8 nm units: continuous (sub-pixel, 8 nm probability) under the
            # canonical names; the binary-mask regionprops values as crop_<name>
            **{k: shape[k] for k in SPG.SHAPE_COLUMNS},
            **{f"crop_{k}": binary_shape[k] for k in SPG.SHAPE_COLUMNS if k in binary_shape},
            **conf,
            "subpixel_ok": bool(shape["subpixel_ok"]),
            **{f"em_{k}": em_shape[k] for k in SPG.SHAPE_COLUMNS},
            "em_subpixel_ok": bool(em_shape["subpixel_ok"]),
            # cytoplasm reference, cytoplasm-normalised intensities, denseness, membrane, halo, granularity
            **{k: ap[k] for k in SPG.APPEARANCE_COLUMNS},
            "appearance_outline": np.int8(ap_src),
            # intensity
            "mean_intensity": mo, "std_intensity": so,
            "min_intensity": float(vo.min()), "max_intensity": float(vo.max()),
            "p10_intensity": float(np.percentile(vo, 10)),
            "p90_intensity": float(np.percentile(vo, 90)),
            "ring_mean_intensity": mr, "ring_std_intensity": sr,
            "contrast_mean": (mr - mo) if mr == mr else np.nan,
            "contrast_ratio": (mr / mo) if (mr == mr and mo) else np.nan,
            "contrast_cnr": ((mr - mo) / sr) if (sr == sr and sr > 0) else np.nan,
            "core_mean_intensity": float(vc.mean()) if vc.size else np.nan,
            "core_std_intensity": float(vc.std()) if vc.size else np.nan,
            "shell_mean_intensity": float(vs.mean()) if vs.size else np.nan,
            "shell_std_intensity": float(vs.std()) if vs.size else np.nan,
            # absolute position of this slice's centroid
            # pr.centroid is in 8 nm px of the crop; xa/ya are 8 nm px within the block
            "global_x_nm": int((x_off16 * k + xa + pr.centroid[0]) * PRED_NM),
            "global_y_nm": int((y_off16 * k + ya + pr.centroid[1]) * PRED_NM),
            "global_z_nm": int((z16 + z_off) * seg_mip[2]),
        })
    return rows


def instance_centroids(labels_xyz, n_max):
    """Voxel-count-weighted centroid per instance, in block-local (x, y, z) 16 nm coords."""
    fg = labels_xyz > 0
    lab = labels_xyz[fg].astype(np.int64)
    xs, ys, zs = np.nonzero(fg)
    n = np.bincount(lab, minlength=n_max + 1).astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        cx = np.bincount(lab, weights=xs, minlength=n_max + 1) / n
        cy = np.bincount(lab, weights=ys, minlength=n_max + 1) / n
        cz = np.bincount(lab, weights=zs, minlength=n_max + 1) / n
    zmin = np.full(n_max + 1, np.iinfo(np.int32).max, dtype=np.int64)
    zmax = np.full(n_max + 1, -1, dtype=np.int64)
    np.minimum.at(zmin, lab, zs)
    np.maximum.at(zmax, lab, zs)
    return cx, cy, cz, zmin, zmax


def load_table_root_ids(cfg):
    """Root ids of the neurons --enriched-table-only keeps.

    Read from `full_table_path` when the config sets it, falling back to
    `soma_table_path`. The two are SEPARATE ON PURPOSE. `soma_table_path` is keyed on
    nucleus id, so it can only hold neurons whose soma is inside the volume -- in FAFB
    that excludes 99.4% of afferents (17,445 of 17,558), whose somata sit in the
    periphery, plus 10% of optic-lobe intrinsics: 20.7% of neurons and a measured 20.5%
    of objects. Using it as the membership test silently deleted every sensory neuron's
    DCVs from the output. Downstream still wants the nucleus table for
    `nucleus_position_nm` (extract_neuron_dcvs.py), so the fix is a second key rather
    than a change to that one.
    """
    path = cfg.get("full_table_path") or cfg.get("soma_table_path")
    col = cfg.get("soma_table_rootid_colname", "fafb_783_id")
    if not path or not os.path.exists(path):
        print(f"  !! neuron table missing ({path}); --enriched-table-only ignored")
        return None
    ids = pd.read_parquet(path, columns=[col])[col].dropna().astype("uint64")
    print(f"neuron table: {len(ids.unique()):,} neurons from {os.path.basename(path)}")
    return set(ids.unique().tolist())


def process_block(pred, seg, args, cx0, cx1, cy0, cy1, rx0, rx1, ry0, ry1, rz0, rz1,
                  seg_domain, threshold, em=None, lab_vol=None, id_base=0,
                  table_ids=None, cz0=None, cz1=None):
    """One block. Returns a DataFrame of DCVs whose centroid lies in the core."""
    k = PRED_STRIDE
    T = {}
    _t = time.time()
    # ---- read the prediction (8 nm) strided to 16 nm, as (X, Y, Z) for utils' watershed
    p = pred[rx0:rx1:k, ry0:ry1:k, rz0:rz1].read().result()
    T["pred_read"] = time.time() - _t; _t = time.time()
    p = np.squeeze(p)
    if p.ndim == 2:
        p = p[..., None]
    if p.size == 0 or int(p.max()) == 0:
        return None

    # grid_nm: the seeding scale is defined in nm, so instancing at 16 nm uses md 2 /
    # sigma 0.5. Passing the wrong grid here costs 14-31% of objects (see utils.py).
    labels, n_lab = segment_dcvs_watershed_par(p, threshold, n_jobs=args.n_jobs,
                                               grid_nm=PRED_NM * PRED_STRIDE)
    if n_lab == 0:
        return None
    T["watershed"] = time.time() - _t; _t = time.time()
    group_of_label, n_groups = stitch_2d_labels_to_3d(labels, iou_thresh=IOU_THRESH,
                                                      min_overlap_px=MIN_OVERLAP_PX)
    labels2d = labels                      # per-slice ids, before 3D stitching
    if n_groups == 0:
        return None
    inst = group_of_label[labels].astype(np.uint32)      # 3D instance ids
    T["stitch"] = time.time() - _t; _t = time.time()

    # ---- segmentation for the same physical box.
    # The segmentation has no scale finer than 16 nm, so it is always read on ITS grid and
    # then nearest-upsampled onto the instance grid. At stride 2 the two coincide and `up`
    # is 1; at stride 1 each seg voxel covers 2x2 instance voxels. Attribution is therefore
    # 16 nm-limited at both strides -- only the instance boundaries get finer.
    seg_k = args.seg_mip[0] // PRED_NM       # 8 nm px per seg px (2 for a 16 nm seg)
    up = seg_k // k                          # seg px -> instance px
    sx0, sx1 = rx0 // seg_k, -(-rx1 // seg_k)
    sy0, sy1 = ry0 // seg_k, -(-ry1 // seg_k)
    (dx0, dx1), (dy0, dy1), (dz0, dz1) = seg_domain
    if sx1 <= dx0 or sx0 >= dx1 or sy1 <= dy0 or sy0 >= dy1 or rz1 <= dz0 or rz0 >= dz1:
        seg_block = None                                  # wholly outside the segmentation
    else:
        seg_block = np.zeros(inst.shape, dtype=np.uint64)
        ax0, ax1 = max(sx0, dx0), min(sx1, dx1)
        ay0, ay1 = max(sy0, dy0), min(sy1, dy1)
        az0, az1 = max(rz0, dz0), min(rz1, dz1)
        got = np.squeeze(seg[ax0:ax1, ay0:ay1, az0:az1].read().result())
        if got.ndim == 2:
            got = got[..., None]
        if up > 1:
            got = np.repeat(np.repeat(got, up, axis=0), up, axis=1)
        # where this lands on the instance grid (seg px ax0 is 8 nm coord ax0*seg_k)
        ox, oy, oz = (ax0 * seg_k - rx0) // k, (ay0 * seg_k - ry0) // k, az0 - rz0
        if ox < 0:
            got = got[-ox:]; ox = 0
        if oy < 0:
            got = got[:, -oy:]; oy = 0
        got = got[:seg_block.shape[0] - ox, :seg_block.shape[1] - oy,
                  :seg_block.shape[2] - oz]
        seg_block[ox:ox + got.shape[0], oy:oy + got.shape[1],
                  oz:oz + got.shape[2]] = got

    T["seg_read"] = time.time() - _t; _t = time.time()
    root, purity, n_vox = attribute(inst, seg_block, args.min_purity)
    n_max = int(inst.max())
    cx, cy, cz, zmin, zmax = instance_centroids(inst, n_max)
    T["attribute"] = time.time() - _t; _t = time.time()

    ids = np.arange(1, n_max + 1)
    keep = n_vox[ids] > 0
    if args.min_voxels:
        keep &= n_vox[ids] >= args.min_voxels

    # absolute coordinates: block-local 16 nm -> global 16 nm -> nm
    gx = cx[ids] + rx0 // k
    gy = cy[ids] + ry0 // k
    gz = cz[ids] + rz0

    # ownership: centroid inside the core (in 8 nm terms, so it matches the grid we tile on)
    in_core = ((gx * k >= cx0) & (gx * k < cx1) &
               (gy * k >= cy0) & (gy * k < cy1) &
               (gz >= rz0 + (args.halo_z if rz0 > 0 else 0)) &
               (gz < rz1 - (args.halo_z if rz1 < seg_domain[2][1] else 0)))
    keep &= in_core
    if not keep.any():
        return None

    ids = ids[keep]

    # --- EM intensity metrics, in this pass so no second sweep over the volume is needed
    enr_rows = []
    if args.enriched and em is not None and len(ids):
        want = np.ones(len(ids), bool)
        if table_ids is not None:
            want &= np.array([int(r) in table_ids for r in root[ids]])
        if args.enriched_min_voxels:
            want &= n_vox[ids] >= args.enriched_min_voxels
        keep_groups = set(int(i) for i in ids[want])
        if keep_groups:
            d = EM_DECIMATE
            if d > 1:
                # read the finer grid and stride down; the 4 nm volume is exactly 2x the
                # 8 nm one in xy, so rx1*d never leaves the domain
                em_block = np.squeeze(
                    em[rx0 * d:rx1 * d, ry0 * d:ry1 * d, rz0:rz1].read().result())
                em4_block = em_block if d == 2 else None     # kept for 4 nm EM shape
                em_block = em_block[::d, ::d]
            else:
                em4_block = None
                em_block = np.squeeze(em[rx0:rx1, ry0:ry1, rz0:rz1].read().result())
            if em_block.ndim == 2:
                em_block = em_block[..., None]
            # 2D labels whose 3D group survived the keep/centroid/table filters
            l2 = np.unique(labels2d)
            l2 = l2[l2 > 0]
            l2 = [int(L) for L in l2 if int(group_of_label[L]) in keep_groups]
            T["em_read"] = time.time() - _t; _t = time.time()
            # the full-resolution 8 nm prediction, for sub-pixel shape (the watershed read
            # above is strided to the instance grid)
            p8 = p if PRED_STRIDE == 1 else np.squeeze(pred[rx0:rx1, ry0:ry1, rz0:rz1].read().result())
            if p8.ndim == 2:
                p8 = p8[..., None]
            enr_rows = enriched_rows(labels2d, group_of_label, inst, em_block, l2, id_base,
                                     rx0 // PRED_STRIDE, ry0 // PRED_STRIDE, rz0,
                                     args.seg_mip, pred8_xyz=p8, threshold=threshold,
                                     em4_xyz=(em4_block[..., None] if em4_block is not None
                                              and em4_block.ndim == 2 else em4_block))
            T["enriched"] = time.time() - _t; _t = time.time()

    # --- 16 nm labels, CORE ONLY IN ALL THREE AXES so two tasks never write the same
    # voxel. This must clip z to the core as well: writing rz0:rz1 would have adjacent
    # z-slabs both write their halo sections, and the task finishing second would zero the
    # other's labels there (2 of every 20 sections with --halo-z 1). Ids are made globally
    # unique by id_base. An object straddling a core edge is therefore CLIPPED in the
    # volume while remaining whole, and counted once, in the table.
    if lab_vol is not None and len(ids):
        kx0, kx1 = cx0 // PRED_STRIDE, cx1 // PRED_STRIDE
        ky0, ky1 = cy0 // PRED_STRIDE, cy1 // PRED_STRIDE
        wz0 = rz0 if cz0 is None else max(cz0, rz0)
        wz1 = rz1 if cz1 is None else min(cz1, rz1)
        sub = inst[kx0 - rx0 // PRED_STRIDE:kx1 - rx0 // PRED_STRIDE,
                   ky0 - ry0 // PRED_STRIDE:ky1 - ry0 // PRED_STRIDE,
                   wz0 - rz0:wz1 - rz0]
        keep_lut = np.zeros(n_max + 1, dtype=np.uint64)
        keep_lut[ids] = ids.astype(np.uint64) + np.uint64(id_base)
        lab_vol[kx0:kx1, ky0:ky1, wz0:wz1].write(keep_lut[sub]).result()
        T["label_write"] = time.time() - _t; _t = time.time()

    reason = np.where(root[ids] == 0,
                      "out_of_bounds" if seg_block is None else "background", "")
    obj = pd.DataFrame({
        "root_id": root[ids].astype(np.uint64),
        "n_voxels_16nm": n_vox[ids].astype(np.int32),
        "purity": purity[ids],
        "low_purity": purity[ids] < args.min_purity,
        "x_nm": (gx[keep] * args.seg_mip[0]).astype(np.int64),
        "y_nm": (gy[keep] * args.seg_mip[1]).astype(np.int64),
        "z_nm": (gz[keep] * args.seg_mip[2]).astype(np.int64),
        "z_extent": (zmax[ids] - zmin[ids] + 1).astype(np.int16),
        "unassigned_reason": reason,
        # always assigned: group_id downstream is this id, whether or not a label
        # volume is written
        "label_id": ids.astype(np.uint64) + np.uint64(id_base),
    })
    if not args.enriched:
        obj.attrs["n_local_ids"] = n_max
        obj.attrs["timing"] = T
        return obj

    # per-slice rows, joined to the object-level attribution on group_id
    if not enr_rows:
        return None
    df = pd.DataFrame(enr_rows)
    keys = obj[["label_id", "root_id", "purity", "low_purity", "n_voxels_16nm",
                "z_extent", "unassigned_reason"]].rename(columns={"label_id": "group_id"})
    df = df.merge(keys, on="group_id", how="left")
    df.attrs["n_local_ids"] = n_max
    df.attrs["timing"] = T
    return df


def main():
    global PRED_STRIDE, EM_DECIMATE
    args = parse_args()
    PRED_STRIDE = int(args.pred_stride)
    if args.seg_mip[0] % PRED_NM:
        sys.exit(f"--seg-mip xy {args.seg_mip[0]} nm is not a multiple of the "
                 f"prediction's {PRED_NM} nm grid")
    if args.block_xy % (LABEL_CHUNK_XY * PRED_STRIDE):
        sys.exit(f"--block-xy {args.block_xy} is not a multiple of "
                 f"{LABEL_CHUNK_XY * PRED_STRIDE} (label chunk {LABEL_CHUNK_XY} at "
                 f"pred-stride {PRED_STRIDE}); block writes would straddle chunks and "
                 f"need read-modify-write")
    if (args.seg_mip[0] // PRED_NM) % PRED_STRIDE:
        sys.exit(f"--pred-stride {PRED_STRIDE} does not divide the segmentation's "
                 f"{args.seg_mip[0] // PRED_NM} 8-nm-px grid; instances and segmentation "
                 f"would not tile onto each other")
    cfg = load_config(args.config)
    threshold = args.threshold if args.threshold is not None \
        else float(cfg["model"]["probability_threshold"])

    ctx = ts.Context({"cache_pool": {"total_bytes_limit": 512_000_000}})
    pred, seg, em = open_volumes(cfg, args.seg_mip, ctx, want_em=args.enriched)
    table_ids = load_table_root_ids(cfg) if (args.enriched and args.enriched_table_only) else None
    sd = seg.domain
    seg_domain = ((sd[0].inclusive_min, sd[0].exclusive_max),
                  (sd[1].inclusive_min, sd[1].exclusive_max),
                  (sd[2].inclusive_min, sd[2].exclusive_max))

    # ---- what to process
    if args.z_start is not None:
        z0 = args.z_start
        z1 = z0 + (args.z_size if args.z_size else args.slices_per_task)
    else:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))
        z0 = seg_domain[2][0] + task * args.slices_per_task
        z1 = min(z0 + args.slices_per_task, seg_domain[2][1])
    if args.x0 is not None:
        xs = [(args.x0, args.x0 + args.block_xy,
               max(0, args.x0 - args.halo_xy), args.x0 + args.block_xy + args.halo_xy)]
        ys = [(args.y0, args.y0 + args.block_xy,
               max(0, args.y0 - args.halo_xy), args.y0 + args.block_xy + args.halo_xy)]
    else:
        px, py = pred.domain[0], pred.domain[1]
        # only tile where the segmentation can attribute anything (8 nm coords)
        seg_k = args.seg_mip[0] // PRED_NM     # seg px -> 8 nm px (2 for a 16 nm seg)
        xlo, xhi = seg_domain[0][0] * seg_k, seg_domain[0][1] * seg_k
        ylo, yhi = seg_domain[1][0] * seg_k, seg_domain[1][1] * seg_k
        xlo, xhi = max(xlo, px.inclusive_min), min(xhi, px.exclusive_max)
        ylo, yhi = max(ylo, py.inclusive_min), min(yhi, py.exclusive_max)
        # Snap the tiling origin down so every block's CORE starts on a chunk boundary of
        # the LABEL volume, expressed in 8 nm coords. Without this the label writes straddle
        # chunks and need read-modify-write -- the failure mode that cost us eight sections
        # of the prediction volume.
        CHUNK8 = LABEL_CHUNK_XY * PRED_STRIDE
        xlo -= xlo % CHUNK8
        ylo -= ylo % CHUNK8
        xs = list(block_grid(xlo, xhi, args.block_xy, args.halo_xy))
        ys = list(block_grid(ylo, yhi, args.block_xy, args.halo_xy))

    shard = None if not args.out_dir else \
        os.path.join(args.out_dir, f"cell_dcvs_z{z0:05d}_{z1:05d}.parquet")
    if shard and not args.overwrite and not args.dry_run:
        for done, what in ((shard, "shard"), (shard + ".empty", "empty marker")):
            if os.path.exists(done):
                print(f"z {z0}..{z1}: {what} exists, skipping "
                      f"({os.path.basename(done)}; --overwrite to recompute)")
                return

    EM_DECIMATE = int(cfg["highres_em"].get("decimate", 1)) if args.enriched else 1
    print(f"prediction : {cfg['global_dcvs']['path']}")
    print(f"segmentation: {cfg[SEG_PATH_KEY]['path']}  @ {args.seg_mip}")
    if args.enriched:
        print(f"EM          : {cfg['highres_em']['path']}  @ {cfg['highres_em']['mip']}"
              + (f"  decimated [::{EM_DECIMATE},::{EM_DECIMATE}]" if EM_DECIMATE > 1 else ""))
    print(f"seg domain  : x{seg_domain[0]} y{seg_domain[1]} z{seg_domain[2]}")
    print(f"threshold   : {threshold}   instances at {PRED_NM * PRED_STRIDE} nm "
          f"(pred-stride {PRED_STRIDE}), attribution at {args.seg_mip[0]} nm")
    print(f"z range     : {z0}..{z1}   xy blocks: {len(xs)} x {len(ys)} = {len(xs)*len(ys)}")

    lab_vol = None
    slab_index = (z0 - seg_domain[2][0]) // max(args.slices_per_task, 1)
    id_base = slab_index * args.id_stride
    if args.label_zarr and not args.dry_run:
        lab_vol = open_label_zarr(args.label_zarr, pred.domain, ctx)
        print(f"labels      : {args.label_zarr}  ids {id_base}..{id_base+args.id_stride-1}")
    if args.enriched:
        lim = []
        if args.enriched_table_only: lim.append("table neurons only")
        if args.enriched_min_voxels: lim.append(f">={args.enriched_min_voxels} vox")
        print(f"enriched    : ring/core/shell at 8 nm (dil {DIL_ITER}, ero {ERO_ITER})"
              + (f"  [{', '.join(lim)}]" if lim else ""))

    # ---- per-block checkpointing, so a timeout costs one block and not the whole slab.
    # A block's ids must not depend on how many objects earlier blocks found, or resuming
    # (which skips those blocks) would renumber everything after the resume point. So the
    # slab's id range is divided EVENLY between its blocks and each block's base is a pure
    # function of its index.
    n_grid = len(xs) * len(ys)
    block_stride = max(1, args.id_stride // max(n_grid, 1))
    part_dir = None
    if args.resume and shard and not args.dry_run:
        part_dir = os.path.join(args.out_dir, "_partial",
                                f"cell_dcvs_z{z0:05d}_{z1:05d}")
        os.makedirs(part_dir, exist_ok=True)

    frames = []
    prof = {}
    t0 = time.time()
    n_blocks = n_done = n_resumed = 0
    id_overflow = []
    for ix, (cx0, cx1, rx0, rx1) in enumerate(xs):
        for iy, (cy0, cy1, ry0, ry1) in enumerate(ys):
            bidx = ix * len(ys) + iy
            blk_base = id_base + bidx * block_stride
            # A .parquet holds a finished block's rows; a .none marks a finished EMPTY
            # block, which must also be recorded or it would be recomputed every resume.
            pq = None if part_dir is None else os.path.join(part_dir, f"b{bidx:05d}.parquet")
            nn = None if part_dir is None else os.path.join(part_dir, f"b{bidx:05d}.none")
            if part_dir is not None and (os.path.exists(pq) or os.path.exists(nn)):
                if os.path.exists(pq):
                    frames.append(pd.read_parquet(pq))
                n_blocks += 1
                n_resumed += 1
                continue

            rz0 = max(pred.domain[2].inclusive_min, z0 - args.halo_z)
            rz1 = min(pred.domain[2].exclusive_max, z1 + args.halo_z)
            df = process_block(pred, seg, args, cx0, cx1, cy0, cy1,
                               rx0, rx1, ry0, ry1, rz0, rz1, seg_domain, threshold,
                               em=em, lab_vol=lab_vol, id_base=blk_base,
                               table_ids=table_ids, cz0=z0, cz1=z1)
            if df is not None and len(df):
                used = int(df.attrs.get("n_local_ids", len(df))) + 1
                if used >= block_stride:
                    id_overflow.append((cx0, cy0, used))
                for kk, vv in (df.attrs.get("timing") or {}).items():
                    prof[kk] = prof.get(kk, 0.0) + vv
            n_blocks += 1
            if df is not None and len(df):
                frames.append(df)
                n_done += 1
            # checkpoint AFTER the label write inside process_block has returned, so a
            # marker is never left for a block whose labels are only half written
            if part_dir is not None:
                if df is not None and len(df):
                    tmp = pq + ".tmp"
                    df.to_parquet(tmp, index=False)
                    os.replace(tmp, pq)
                else:
                    open(nn, "w").close()
            if args.verbose:
                # flush: SLURM buffers stdout to the .out file, so without this a 2.5 h
                # task shows nothing until it exits and progress cannot be watched
                print(f"  block x{cx0} y{cy0}: {0 if df is None else len(df)} DCVs "
                      f"[{time.time()-t0:.1f}s]", flush=True)

    if n_resumed:
        print(f"\nresumed: {n_resumed} of {n_blocks} blocks were already checkpointed")
    if id_overflow:
        print(f"\n!! {len(id_overflow)} block(s) used more than the {block_stride:,} ids "
              f"per block ({args.id_stride:,} / {n_grid} blocks) -- ids may collide with "
              f"the next block. Worst: x{id_overflow[0][0]} y{id_overflow[0][1]} used "
              f"{max(o[2] for o in id_overflow):,}. Raise --id-stride and re-run the slab "
              f"with --overwrite.")
    if args.profile and prof:
        tot = sum(prof.values())
        print(f"\nstage breakdown over {n_blocks} blocks ({tot:.0f}s accounted, "
              f"{time.time()-t0:.0f}s wall):")
        for kk, vv in sorted(prof.items(), key=lambda kv: -kv[1]):
            print(f"   {kk:<12} {vv:>7.1f}s  {100*vv/tot:>5.1f}%")
    if not frames:
        print("\nno DCVs found")
        # Mark the slab done anyway. A genuinely empty slab (the z ends, outside tissue)
        # writes no shard, so without this marker every resubmission would re-scan all
        # 378 of its blocks forever. An empty parquet is not used because it has no
        # schema to concat downstream.
        if shard and not args.dry_run:
            os.makedirs(args.out_dir, exist_ok=True)
            open(shard + ".empty", "w").close()
            if part_dir is not None:
                shutil.rmtree(part_dir, ignore_errors=True)
        return
    out = pd.concat(frames, ignore_index=True)

    n = len(out)
    assigned = out["root_id"] != 0
    print(f"\n{n:,} DCVs from {n_blocks} block(s) in {time.time()-t0:.1f}s")
    print(f"  assigned to a root id : {assigned.sum():>9,}  ({100*assigned.mean():.1f}%)")
    for r, c in out.loc[~assigned, "unassigned_reason"].value_counts().items():
        print(f"    unassigned, {r:<14}: {c:>9,}")
    print(f"  low purity (<{args.min_purity})    : {out['low_purity'].sum():>9,} "
          f"({100*out['low_purity'].mean():.1f}%)")
    print(f"  distinct neurons      : {out.loc[assigned,'root_id'].nunique():>9,}")
    print(f"  voxels/DCV @16nm      : median {out['n_voxels_16nm'].median():.0f}, "
          f"p95 {out['n_voxels_16nm'].quantile(0.95):.0f}")
    print(f"  z extent              : median {out['z_extent'].median():.0f}, "
          f"max {out['z_extent'].max()}")
    print(f"  bytes in memory       : {out.memory_usage(deep=True).sum()/1e6:.1f} MB "
          f"-> {out.memory_usage(deep=True).sum()/max(n,1):.0f} B/DCV")

    if args.dry_run or not args.out_dir:
        print("\n(dry run: nothing written)")
        return
    os.makedirs(args.out_dir, exist_ok=True)
    tmp = shard + ".tmp"                     # write-then-rename: a killed task leaves no
    out.to_parquet(tmp, index=False)         # half-written shard that would be "skipped"
    os.replace(tmp, shard)
    print(f"\nwrote {shard}  ({os.path.getsize(shard)/1e6:.1f} MB)")
    # the per-block checkpoints have served their purpose; the shard supersedes them
    if part_dir is not None:
        shutil.rmtree(part_dir, ignore_errors=True)
        print(f"cleaned {part_dir}")


if __name__ == "__main__":
    main()
