#!/usr/bin/env python3
"""The NP-DCV source (one NP-DCV definition, the triage network's per-DCV call).

settings/np_dcv_source.csv names, per source and dataset, the per-DCV flag table (root_id, group_id uint64, call, p_np, is_np;
a DCV absent from it is NOT NP), whether the source is partial (column partial: some neurons have only a sample called) and the run folder holding the NP-only tables cut from it (np/) and caches built on them
(a5_cache.parquet). The row with active TRUE is used; env DCV_NP_SOURCE picks another source. Every consumer of an NP call
reads these functions, never a path. Env DCV_NP_ROOT (pilots) moves flags and run folder under another root. R twin: R/startup/o2_paths.R np_dcv_*().

    from common.np_dcv_source import np_dcv_flags, np_dcv_table, np_dcv_run_dir, np_dcv_source
    python3 python/common/np_dcv_source.py flags banc      # print a path, for shell drivers (flags | table | run_dir | source)
"""
import csv, json, os, sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D1 = os.environ.get("DCV_SSL_DATA1", "/path/to/dcv_ssl")
NP_TABLE = {"fafb": "fafb_783_cell_dcv_v2_detections.parquet", "banc": "banc_888_cell_dcv_v2.parquet"}


def _table():
    with open(os.path.join(REPO, "settings", "np_dcv_source.csv")) as fh:
        return list(csv.DictReader(fh))


def np_dcv_source():
    tab = _table()
    s = os.environ.get("DCV_NP_SOURCE") or None
    act = sorted({r["source"] for r in tab if r["active"].upper() == "TRUE"})
    if s is None:
        if len(act) != 1:
            raise SystemExit(f"np_dcv_source: need exactly one active source in settings/np_dcv_source.csv, got {act}")
        s = act[0]
    if s not in {r["source"] for r in tab}:
        raise SystemExit(f"np_dcv_source: unknown source {s!r}")
    return s


def _row(ds):
    s = np_dcv_source()
    r = [x for x in _table() if x["source"] == s and x["dataset"] == ds]
    if len(r) != 1:
        raise SystemExit(f"np_dcv_source: no row for source {s}, dataset {ds}")
    return r[0]


def _root():
    """env DCV_NP_ROOT moves the flags and run folder under another root (pilots), never the inputs"""
    return os.environ.get("DCV_NP_ROOT") or D1


def np_dcv_flags(ds):
    """per-DCV NP flag table of the active source (absolute O2 path)"""
    return os.path.join(_root(), _row(ds)["flags"])


def np_dcv_fetched_run():
    """Off O2 the run folder is the one O2 script npdcv/laptop_fetch.py fetched (data/derived/npdcv_run/fetch.json): the csv's
    run_dir below the default root is another run when the O2 half ran under DCV_NP_ROOT. STOP when nothing was fetched,
    or when the fetched run was made on another source."""
    f = os.path.join(REPO, "data", "derived", "npdcv_run", "fetch.json")
    if not os.path.exists(f):
        raise SystemExit(f"STOP: {D1} is not on this machine and {f} is absent: the run folder of the NP-DCV tables here is "
                         "unknown. Fetch a run first: python3 O2 script npdcv/laptop_fetch.py RUN")
    run = json.load(open(f))["run"]
    rs = os.path.join(os.path.dirname(f), "run_settings.txt")
    if os.path.exists(rs):
        src = [ln.split("=", 1)[1].strip() for ln in open(rs) if ln.startswith("DCV_NP_SOURCE=")]
        if src and src[0] != np_dcv_source():
            raise SystemExit(f"STOP: the fetched run {run} was made on source {src[0]}, the active source is {np_dcv_source()}")
    return run


def np_dcv_run_dir(ds):
    if not os.path.isdir(D1):
        return np_dcv_fetched_run()
    return os.path.join(_root(), _row(ds)["run_dir"])


def np_dcv_table(ds):
    """NP-only whole-cell table cut from the flags (FAFB one row per detection, BANC one row per 2D section)"""
    return os.path.join(np_dcv_run_dir(ds), "np", NP_TABLE[ds])


def np_dcv_partial(ds):
    """True if the active source calls only a sample of some neurons' DCVs (column `partial`, TRUE / FALSE)"""
    v = (_row(ds).get("partial") or "").strip().upper()
    if v not in ("TRUE", "FALSE"):
        raise SystemExit(f"np_dcv_source: settings/np_dcv_source.csv partial must be TRUE or FALSE, got {v!r} ({np_dcv_source()}, {ds})")
    return v == "TRUE"


def np_dcv_coverage(ds):
    """per-neuron coverage of a partial source (root_id uint64, n_dcv, n_called, n_np, complete), or None for a full source.
    Under a partial source a neuron with complete False has only its capped sample (<= 256 DCVs) called: per-DCV consumers
    keep complete neurons only; per-neuron counts may use n_dcv * n_np / n_called (an estimate: say so)."""
    return os.path.splitext(np_dcv_flags(ds))[0] + "_coverage.parquet" if np_dcv_partial(ds) else None


def np_dcv_complete_roots(ds):
    """set of root ids (str) whose every DCV carries a call; None = all neurons (full source)"""
    p = np_dcv_coverage(ds)
    if p is None:
        return None
    import pyarrow.parquet as pq, pyarrow.compute as pc
    t = pq.read_table(p, columns=["root_id", "complete"])
    t = t.filter(t.column("complete"))
    return set(pc.cast(t.column("root_id"), "string").to_pylist())


def np_dcv_rows_fafb(roots, columns):
    """NP-DCVs of FAFB neurons `roots` (text ids) from the NP-only table of the active source, root_783 as text. For the
    per-neuron analyses that used to read data/fafb/fafb_783_cell_dcv_v2_detections.parquet by repo path, which holds every
    detection in most checkouts. Stops if the table was cut from other flags or the source holds only a sample of a neuron."""
    import pyarrow as pa, pyarrow.dataset as pads
    table = np_dcv_table("fafb"); np_dcv_check_table("fafb", table)
    roots = [str(r) for r in roots]
    done = np_dcv_complete_roots("fafb")
    if done is not None and set(roots) - done:
        raise SystemExit(f"STOP: partial NP source ({np_dcv_vintage()}): {sorted(set(roots) - done)} have only a sample called")
    d = pads.dataset(table); ty = d.schema.field("root_783").type
    ids = pa.array([int(r) for r in roots], type=ty) if pa.types.is_integer(ty) else pa.array(roots, type=ty)
    t = d.to_table(filter=pads.field("root_783").isin(ids), columns=columns).to_pandas()
    t["root_783"] = t.root_783.astype(str)
    print(f"{np_dcv_vintage()}: {len(t):,} NP-DCVs of {t.root_783.nunique()} of {len(roots)} neurons, {table}", flush=True)
    return t


def np_dcv_join(ds, root, gid, flags=None):
    """is_np (bool) per measured DCV (root ids and group_ids, row-aligned) under the active per-DCV call, joined on
    (root_id, group_id). A row with no call is not NP, the flags' own rule, and is counted. Returns (is_np, counts dict).
    Only the flag rows of these neurons are read. Under a partial source pass complete neurons only (np_dcv_complete_roots)."""
    import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.dataset as pads
    flags = flags or np_dcv_flags(ds); vintage = np_dcv_vintage()
    d = pads.dataset(flags)
    for c in ("root_id", "group_id", "is_np"):
        if c not in d.schema.names:
            raise SystemExit(f"FATAL: {flags} has no {c!r} column: {d.schema.names}")
    ty = d.schema.field("root_id").type
    uroot = np.unique(root)
    want = pa.array([int(r) for r in uroot], type=ty) if pa.types.is_integer(ty) else pa.array([str(r) for r in uroot], type=ty)
    t = d.to_table(columns=["root_id", "group_id", "is_np"], filter=pads.field("root_id").isin(want))
    col = lambda c, ty_: pc.cast(c, ty_).combine_chunks().to_numpy(zero_copy_only=False)
    f = pd.DataFrame({"root_id": col(t.column("root_id"), pa.uint64()), "group_id": col(t.column("group_id"), pa.uint64()),
                      "is_np": col(pc.fill_null(t.column("is_np"), False), pa.bool_()).astype(bool)})
    del t
    if f.duplicated(["root_id", "group_id"]).any():
        raise SystemExit(f"FATAL: {flags} repeats (root_id, group_id) within these neurons")
    rows = pd.DataFrame({"root_id": np.asarray(root).astype(np.uint64), "group_id": np.asarray(gid).astype(np.uint64)})
    n_dup = int(rows.duplicated().sum())
    if n_dup:
        print(f"WARNING: {n_dup:,} measured rows repeat a (root_id, group_id); each takes that DCV's call", flush=True)
    m = rows.merge(f.assign(called=True), on=["root_id", "group_id"], how="left", validate="m:1")
    called = m.called.notna().to_numpy()
    is_np = m.is_np.fillna(False).to_numpy().astype(bool)
    hit = m.loc[called, ["root_id", "group_id", "is_np"]].drop_duplicates(["root_id", "group_id"])   # flag rows with a measured DCV
    n = dict(rows=int(len(rows)), neurons=int(len(uroot)), called=int(called.sum()), uncalled=int((~called).sum()),
             np=int(is_np.sum()), flag_rows=int(len(f)), flag_np=int(f.is_np.sum()),
             flag_rows_unmeasured=int(len(f) - len(hit)), flag_np_unmeasured=int(f.is_np.sum() - hit.is_np.sum()))
    print(f"NP-DCV call, {vintage} ({flags}): {n['rows']:,} measured DCVs of {n['neurons']:,} neurons; {n['called']:,} carry a call, "
          f"{n['uncalled']:,} do not (counted as not NP); {n['np']:,} NP ({n['np'] / max(n['rows'], 1):.3f}). The flags hold "
          f"{n['flag_rows']:,} DCVs of these neurons, {n['flag_np']:,} NP; {n['flag_rows_unmeasured']:,} of them ({n['flag_np_unmeasured']:,} NP) "
          "have no measured row and are absent from the output", flush=True)
    if n["uncalled"] > 0.02 * max(n["rows"], 1):
        print(f"WARNING: {n['uncalled'] / n['rows']:.1%} of measured DCVs carry no NP-DCV call: check that the space table's "
              "group_id is the flags' group_id", flush=True)
    if n["called"] == 0:
        raise SystemExit("FATAL: no measured DCV matched the flags on (root_id, group_id)")
    return is_np, n


def np_dcv_a5_cache():
    """the a5 cache of NP-DCVs (FAFB) built on the active source's NP table"""
    return os.path.join(np_dcv_run_dir("fafb"), "a5_cache.parquet")


def np_dcv_vintage():
    return f"np_dcv_source={np_dcv_source()}"


def np_dcv_check_table(ds, table=None):
    """STOP unless the NP-only table was cut from the active source's flag file as it is now: same file (resolved path),
    same row count and, where the counts json records them, same modification time and size"""
    table = table or np_dcv_table(ds)
    js = table + ".counts.json"
    if not os.path.exists(js):
        raise SystemExit(f"STOP: {js} absent; rebuild the NP tables (O2 script npdcv/np_tables.sh)")
    rec = json.load(open(js)); fl = rec["flags"]; now = np_dcv_flags(ds)
    stop = lambda why: SystemExit(f"STOP: {table} was cut from {fl}, not the active NP-DCV call {now} as it is now ({why}); "
                                  "rebuild the NP tables (O2 script npdcv/np_tables.sh)")
    if os.path.realpath(fl) != os.path.realpath(now):
        if os.path.exists(fl) or os.path.exists(now) or os.path.basename(fl) != os.path.basename(now):
            raise stop("another file")
        print(f"WARNING: neither flag file is on this machine ({fl}; {now}): {table} checked by flag file NAME only", flush=True)
        return js
    if not os.path.exists(now):
        raise stop("flag file absent")
    import pyarrow.parquet as pq
    n = pq.ParquetFile(now).metadata.num_rows
    if rec.get("flag_rows") != n:
        raise stop(f"flag rows {rec.get('flag_rows')} then, {n} now")
    st = os.stat(now)
    if "flags_mtime" in rec and (abs(rec["flags_mtime"] - st.st_mtime) > 1 or rec.get("flags_size") != st.st_size):
        raise stop(f"flag file modified since: mtime {rec['flags_mtime']:.0f} then, {st.st_mtime:.0f} now")
    return js


if __name__ == "__main__":
    what, ds = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else None)
    print(dict(flags=lambda: np_dcv_flags(ds), table=lambda: np_dcv_table(ds), run_dir=lambda: np_dcv_run_dir(ds),
               source=np_dcv_source, a5=np_dcv_a5_cache)[what]())
