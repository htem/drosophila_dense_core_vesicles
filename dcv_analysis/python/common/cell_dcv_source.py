"""Which FAFB cell-DCV detection table python reads: the v2 export only.

Mirrors R/startup/cell_dcv_source.R; keep the two in step. See FAFB_CELL_DCV_V2.md.
Caller cautions:
  * v2 has no `size`; `n_voxels_16nm` and `area_sum_px8` (summed 2D area, not a volume) are
    different quantities.
  * v2 has no `neuropil`; neuropil_path() supplies it, keyed on `group_id`.
  * `root_783` is a string: 18-digit ids lose precision as floats.
"""
import os

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# env DCV_CELL_DCV_V2 points the readers at another table of the same schema: O2 script npdcv/run_all.sh passes the NP-only table of
# the triage NP-DCV call (np_dcv_table("fafb")) so the presynapse-load chain reads NP-DCVs with no worktree link trick
V2 = os.environ.get("DCV_CELL_DCV_V2") or os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_detections.parquet")
V2_NEUROPIL = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_neuropil.parquet")


def version():
    """Always "v2"; exits if DCV_CELL_MODEL asks for another model."""
    want = os.environ.get("DCV_CELL_MODEL", "v2")
    if want != "v2":
        raise SystemExit(f"DCV_CELL_MODEL={want} is not supported: only the v2 cell DCV export is "
                         "kept. Unset DCV_CELL_MODEL.")
    return "v2"


def path(v=None):
    """Path to the v2 detection table (python/process/build_fafb_cell_dcv_v2_detections.py builds it)."""
    if (v or version()) != "v2":
        raise SystemExit(f"cell DCV model {v} is not supported; only v2.")
    return V2


def neuropil_path():
    """Path to the v2 per-detection neuropil map; exits with the build command if absent."""
    if not os.path.exists(V2_NEUROPIL):
        raise SystemExit(f"cell DCV v2 neuropil map absent: {V2_NEUROPIL}\n"
                         "Build with: python3 python/process/assign_cell_dcv_v2_neuropil.py --cube-nm 2000")
    return V2_NEUROPIL


# The sensory arm reads the production table: the reannot_v2 export covers afferents.
def sensory_path():
    """The detection table a sensory analysis reads: the production one, which has the afferents."""
    return path()


# ---------------------------------------------------------------------------------------------------------------------
# Whole-cell DCV EXPORTS (one row per 2D section). Only the sub-pixel exports are read (the deposit ships one
# version). Same rows, order and row groups as the plain exports; the 16 nm binary-mask shape values are named
# crop_<name> and the sub-pixel values take the plain names (area, perimeter, equivalent_diameter_area, axis
# lengths, eccentricity, core_area, max_diameter_px), plus solidity. Count DCVs with
# is_rep_subpixel (one row per DCV: the section with the largest sub-pixel area), never is_rep. The deposit splits each
# export into <stem>_partNN.parquet, so export_files() takes a single file, a folder of parts, or the stem's parts.
WHOLE_CELL_EXPORT = {"fafb": "fafb_783_cell_dcv_reannot_v2_subpixel.parquet",
                     "banc": "banc_888_cell_dcv_v2_subpixel.parquet"}
WHOLE_CELL_GCS_DIR = "brain-and-nerve-cord_exports/dcv"
REP_SUBPIXEL = "is_rep_subpixel"


def whole_cell_gcs(dataset):
    """GCS path (no scheme) of a dataset's sub-pixel whole-cell export."""
    return f"{WHOLE_CELL_GCS_DIR}/{WHOLE_CELL_EXPORT[dataset]}"


def export_files(where, fs=None):
    """Files making up one export, in order: `where` is a parquet file, a folder of parquet parts, or a
    <stem>.parquet path whose deposit parts <stem>_partNN.parquet sit beside it. `fs` is an fsspec filesystem
    (e.g. gcsfs) or None for local paths. Stops if nothing is found."""
    import glob
    isfile = fs.isfile if fs else os.path.isfile
    isdir = fs.isdir if fs else os.path.isdir
    globf = fs.glob if fs else glob.glob
    where = where.rstrip("/")
    if isfile(where):
        return [where]
    stem = where[:-len(".parquet")] if where.endswith(".parquet") else where
    for d in (where, stem):
        if isdir(d):
            files = sorted(globf(d + "/*.parquet"))
            if files:
                return files
    files = sorted(globf(stem + "_part*.parquet"))
    if files:
        return files
    raise SystemExit(f"whole-cell export absent: {where} (no file, no folder of parts, no {stem}_partNN.parquet)")


def iter_row_groups(files, columns=None, fs=None):
    """Yield (pyarrow.Table, row group index across all parts, total row groups) in file order."""
    import pyarrow.parquet as pq
    pfs = [pq.ParquetFile(fs.open(f, "rb") if fs else f) for f in files]
    total = sum(p.metadata.num_row_groups for p in pfs)
    k = 0
    for p in pfs:
        for i in range(p.metadata.num_row_groups):
            yield p.read_row_group(i, columns=columns), k, total
            k += 1


def rep_column(names, what="detection table"):
    """The one-row-per-DCV flag to use: is_rep_subpixel; is_rep only for a table cut before the sub-pixel export,
    with a loud warning."""
    if REP_SUBPIXEL in names:
        return REP_SUBPIXEL
    if "is_rep" in names:
        import sys
        print(f"WARNING {what} has no {REP_SUBPIXEL} -- FALLING BACK to is_rep (the 16 nm widest section). It was cut "
              "from the plain whole-cell export; regenerate it from the sub-pixel export. Positions differ for ~12-13% "
              "of DCVs.", file=sys.stderr)
        return "is_rep"
    return None
