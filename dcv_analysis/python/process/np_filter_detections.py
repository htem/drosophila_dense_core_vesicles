"""Drop non-NP DCV classes from the per-vesicle detection tables.

Per-neuron metrics are filtered in R/startup/np_carveout.R; this filters the per-vesicle tables
that maps, morphology and compartment analyses read, so they need no filter of their own.
Input: each detection table plus its NP flag file.
  FAFB whole cell: the triage NP-DCV call (settings/np_dcv_source.csv, python/common/np_dcv_source.py np_dcv_flags("fafb")),
  which lives on O2 at $DCV_SSL_DATA1/fig2_step1/flags/ and is not on GCS, so this entry runs on O2 or wherever that file is
  copied. A partial (tier-1) source STOPS this entry: the table is dataset-wide and needs a call on every DCV.
  BANC soma: the soma flags. The final call is whole-cell only; no final call exists for this table.
Output: the table rewritten to NP rows only; the as-exported file is kept as <stem>_all.<ext>.
A detection with no flag (too small, unmatched, or absent from the final call) counts as NOT NP, as on O2.
Idempotent: a usual-name file with no _all copy is moved to _all first.
Run:  python3 python/process/np_filter_detections.py [FAFB|BANC]
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import os, sys
import pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
from fetch.fetch_data import o2_root, o2_path   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_flags, np_dcv_coverage, np_dcv_vintage   # the triage NP-DCV call

GCS = "brain-and-nerve-cord_exports/dcv/o19/"
D1 = o2_root()
TABLES = [
    # (name, detection table, NP flag file, join key columns)
    ("BANC soma", "data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet",
     "data/banc/detection_np_flag_banc.parquet", ["nucleus_id", "group_id"]),
    # group_id is unique in the FAFB v2 export, so the join is exact
    ("FAFB whole cell v2", "data/fafb/fafb_783_cell_dcv_v2_detections.parquet",
     np_dcv_flags("fafb"), ["group_id"]),
]


def fetch(flag):
    """A flag file named on O2 cannot be fetched; a bare data/ one comes from GCS."""
    if os.path.exists(flag):
        return
    if os.path.isabs(flag):
        sys.exit(f"{flag} ABSENT: the final NP call is on O2 only; run this there, or copy the file here")
    import gcsfs
    print("fetching", flag, flush=True)
    gcsfs.GCSFileSystem(token="google_default").get(GCS + os.path.basename(flag), flag)


def all_path(p):
    """'x.parquet' -> 'x_all.parquet' (the as-exported copy)."""
    s, e = os.path.splitext(p)
    return s + "_all" + e


def main():
    only = sys.argv[1] if len(sys.argv) > 1 else ""   # e.g. "FAFB" to redo one table
    for name, det, flag, cols in TABLES:
        if only not in name:
            continue
        fetch(flag)
        if "FAFB" in name and np_dcv_coverage("fafb") is not None:
            sys.exit(f"{name}: STOP: the active NP-DCV source ({np_dcv_vintage()}) is partial; this dataset-wide table needs a "
                     f"call on every DCV (DCV_NP_SOURCE=triage once tier 2 is merged)")
        n_flag = pq.ParquetFile(flag).metadata.num_rows
        src = all_path(det)
        if os.path.exists(det) and not os.path.exists(src):
            os.replace(det, src)            # as-exported: keep as _all
        if not os.path.exists(src):
            sys.exit(f"{name}: neither {det} nor {src} exists")
        t = pq.read_table(src)
        # the final flags hold classed detections only; refuse anything that is not nearly the whole table
        if n_flag > t.num_rows or n_flag < 0.99 * t.num_rows:
            sys.exit(f"{name}: {src} has {t.num_rows:,} rows, the flags {n_flag:,} -- a different vintage")
        f = pq.read_table(flag, columns=cols + ["is_np"])
        # cast ids to int64 on both sides: v2 exports are uint64, the flags int64, and arrow
        # will not join across the two
        f = pa.table({**{c: f[c].cast(pa.int64()) for c in cols}, "is_np": f["is_np"]})
        key = pa.table({c: t[c].cast(pa.int64()) for c in cols}).append_column("_row", pa.array(range(t.num_rows)))
        j = key.join(f, keys=cols, join_type="left outer").sort_by("_row")   # keep original row order
        keep = pc.fill_null(j["is_np"], False)
        n_un = pc.sum(pc.is_null(j["is_np"]).cast(pa.int64())).as_py()
        print(f"  {name}: {n_un:,} detections have no flag (unmatched) -> not NP", flush=True)
        out = t.filter(keep)
        tmp = det + ".tmp"
        pq.write_table(out, tmp)
        os.replace(tmp, det)
        print(f"{name}: {out.num_rows:,} of {t.num_rows:,} detections NP "
              f"({out.num_rows / t.num_rows:.3f}); all kinds kept at {src}", flush=True)


if __name__ == "__main__":
    main()
