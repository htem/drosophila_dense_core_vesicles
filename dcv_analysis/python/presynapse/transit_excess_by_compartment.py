#!/usr/bin/env python3
"""Through-traffic excess per neuron, per COMPARTMENT -- the producer for figure 3(e) and (k).

Rebuilds data/derived/fig4_transit_per_neuron.csv by the method of data/derived/review_fig4_transit.md section 1.1,
and extends that table: the trunk is split into soma (perisomatic), primary neurite
and linker, and per-compartment own-presynapse counts and cable are added (for axon/dendrite only).

Method, per neuron (SWC rooted at the soma): each edge's through-traffic = fraction of the
neuron's OWN presynapses distal to it. A DCV takes the traffic fraction of the edge it sits on,
minus the cable-VOLUME-weighted expectation (pi r^2 l) within its geodesic-distance stratum
(N_STRATA equal-cable strata). Stratifying matters: DCV density and traffic both fall with soma
distance, so an unstratified comparison re-measures that gradient.
Stage `compare` checks the rebuilt table reproduces the committed one's headline medians; if not,
report, do not tune. It does (r = 0.97-1.00 on the 4,111-neuron cohort). When
fig4_transit_per_neuron.csv is absent `compare` warns and exits without comparing, and no
other stage reads it.

Traps:
  * `connector_id` in fafb_783_synapses.parquet is NOT a site id; dedup presynapses on COORDINATE.
  * DCVs are v2 detections, one row per 3-D object; the v1 feather is one row per 2-D section.

Stages (run in order; pre/dcv cache compact arrays in data/cache/transit, compute writes OUT):
  uv run --with pyarrow --with numpy --with scipy python/presynapse/transit_excess_by_compartment.py --stage pre
  uv run --with pyarrow --with numpy --with scipy python/presynapse/transit_excess_by_compartment.py --stage dcv
  uv run --with pyarrow --with numpy --with scipy python/presynapse/transit_excess_by_compartment.py --stage compute
  uv run --with pyarrow --with numpy --with scipy python/presynapse/transit_excess_by_compartment.py --stage compare
"""
import argparse, os, sys
import numpy as np
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

# DCV_REPO: read inputs from another checkout (e.g. a run worktree) without writing into it.
REPO   = os.environ.get("DCV_REPO") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
COHORT = os.path.join(REPO, "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv")
SWCDIR = os.path.join(REPO, "data/fafb/swc_cache")
SYN    = os.path.join(REPO, "data/fafb/fafb_783_synapses.parquet")
DCV    = os.path.join(REPO, "data/fafb/fafb_783_cell_dcv_v2_detections.parquet")
CACHE  = os.path.join(REPO, "data/cache/transit")
META   = os.path.join(REPO, "data/fafb/fafb_783_meta.feather")
COMMIT = os.path.join(REPO, "data/derived/fig4_transit_per_neuron.csv")
OUT    = os.path.join(REPO, "data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv")

UM          = 1000.0   # SWC and both detection tables are in NANOMETRES
SOMA_UM     = 5.0      # perisomatic: within this geodesic distance of the SWC root
FAR_UM      = 3.0      # a detection further than this from any node is unplaceable
EXTRA_UM    = 1.0      # extrasynaptic: further than this from any of the neuron's own presynapses
N_STRATA    = 8        # equal-CABLE strata by geodesic distance from the soma
MIN_PRE     = 20       # cohort gate: own presynapses
MIN_OBJ     = 100      # cohort gate: assignable DCV objects

# SWC label -> arm. 'peri' is not a label: any node within SOMA_UM geodesic of the root is
# perisomatic, overriding its label (the soma is not skeletonised; its cable has a neurite label).
ARMS = ["ax", "de", "li", "pn", "peri"]
LABEL_ARM = {2: "ax", 3: "de", 4: "li", 7: "pn"}


def cohort_ids():
    """Cohort root ids (from the extrasynaptic per-neuron table) that have a cached SWC."""
    import csv
    with open(COHORT) as fh:
        ids = [r["root_783"] for r in csv.DictReader(fh)]
    have = [i for i in ids if os.path.exists(os.path.join(SWCDIR, f"{i}.swc"))]
    print(f"  cohort {len(ids):,} -> with a cached SWC {len(have):,}", flush=True)
    return have


# --------------------------------------------------------------------------------------- #
#  Extraction. Both source tables are far too large to hold, so each stage makes ONE
#  filtered pass and stores a compact per-neuron-sorted .npy set. int32 is safe: the
#  largest FAFB coordinate is ~1e6 nm.
# --------------------------------------------------------------------------------------- #
def _store(tag, root_codes, xyz, ids):
    """Save xyz sorted by cohort index, plus each neuron's start offset, to CACHE/<tag>_*.npy."""
    os.makedirs(CACHE, exist_ok=True)
    order = np.argsort(root_codes, kind="stable")
    root_codes, xyz = root_codes[order], xyz[order]
    # start offset of each cohort member in the sorted arrays
    off = np.searchsorted(root_codes, np.arange(len(ids) + 1))
    np.save(os.path.join(CACHE, f"{tag}_xyz.npy"), xyz)
    np.save(os.path.join(CACHE, f"{tag}_off.npy"), off)
    mb = xyz.nbytes / 1048576
    print(f"  wrote {tag}: {len(xyz):,} rows, {mb:.0f} MB, "
          f"{int((off[1:] > off[:-1]).sum()):,} of {len(ids):,} neurons non-empty", flush=True)


def stage_pre(ids):
    """The neuron's OWN presynapses, deduplicated on the COORDINATE (see the header trap)."""
    import pyarrow.dataset as ds, pyarrow.compute as pc
    # id columns are STRING here: match on the string, never on a numeric cast
    code = {str(v): i for i, v in enumerate(ids)}
    want = pc.field("pre").isin(list(code))
    rc, xyz = [], []
    for b in ds.dataset(pinned_input(SYN)).to_batches(columns=["pre", "x", "y", "z"], filter=want):
        if b.num_rows == 0:
            continue
        c = np.array([code[v] for v in b.column("pre").to_pylist()], dtype=np.int32)
        p = np.stack([b.column(k).to_numpy(zero_copy_only=False).astype(np.int32)
                      for k in ("x", "y", "z")], axis=1)
        rc.append(c); xyz.append(p)
    rc, xyz = np.concatenate(rc), np.concatenate(xyz)
    # dedup on (neuron, coordinate): one row per release SITE, not per synapse
    key = np.concatenate([rc[:, None].astype(np.int64), xyz.astype(np.int64)], axis=1)
    _, keep = np.unique(key, axis=0, return_index=True)
    print(f"  presynapse rows {len(rc):,} -> distinct release sites {len(keep):,} "
          f"(dedup on COORDINATE, not connector_id)", flush=True)
    _store("pre", rc[keep], xyz[keep], ids)


def stage_dcv(ids, flags=None):
    """The cohort's v2 DCV detections (one row per 3-D object); with `flags`, only is_np detections."""
    import pyarrow as pa, pyarrow.dataset as ds, pyarrow.compute as pc
    code = {str(v): i for i, v in enumerate(ids)}
    want = pc.field("root_783").isin(list(code))
    keep_g = None
    if flags:
        sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        from presynapse.arbour_enrichment_decay import np_group_ids      # one implementation of the is_np filter
        keep_g = np_group_ids(flags)
    print(f"  detections: {DCV}" + (f", restricted to is_np of {flags}" if flags else ", NO NP filter"), flush=True)
    rc, xyz, n, n_seen = [], [], 0, 0
    cols = ["root_783", "x", "y", "z"] + (["group_id"] if flags else [])
    for b in ds.dataset(DCV).to_batches(columns=cols, filter=want):
        if b.num_rows == 0:
            continue
        n_seen += b.num_rows
        if keep_g is not None:
            gid = pc.cast(b.column("group_id"), "uint64").to_numpy(zero_copy_only=False)
            j = np.searchsorted(keep_g, gid); j[j == len(keep_g)] = 0
            b = b.filter(pa.array(keep_g[j] == gid))
            if b.num_rows == 0:
                continue
        c = np.array([code[v] for v in b.column("root_783").to_pylist()], dtype=np.int32)
        p = np.stack([b.column(k).to_numpy(zero_copy_only=False).astype(np.int32)
                      for k in ("x", "y", "z")], axis=1)
        rc.append(c); xyz.append(p); n += b.num_rows
        if n % 20_000_000 < 200_000:
            print(f"    .. {n:,} rows", flush=True)
    if flags:
        print(f"  NP filter: {n_seen:,} cohort detections -> {n:,} NP ({n / max(n_seen, 1):.1%})", flush=True)
    _store("dcv", np.concatenate(rc), np.concatenate(xyz), ids)


# --------------------------------------------------------------------------------------- #
#  The tree, and the measurement.
# --------------------------------------------------------------------------------------- #
def read_swc(path):
    """SWC -> (labels, xyz nm, radius, parent row index or -1); None if fewer than 2 nodes."""
    a = np.loadtxt(path, comments="#", ndmin=2)
    import os as _o, sys as _s
    _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))), "python"))
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    a = prune_table(a)
    if a.shape[0] < 2:
        return None
    nid = a[:, 0].astype(np.int64)
    rank = {v: i for i, v in enumerate(nid)}
    lab = a[:, 1].astype(np.int32)
    xyz = a[:, 2:5].astype(np.float64)
    rad = a[:, 5].astype(np.float64)
    par = np.array([rank.get(int(v), -1) for v in a[:, 6].astype(np.int64)], dtype=np.int64)
    return lab, xyz, rad, par


def neuron_metrics(lab, xyz, rad, par, pre_xyz, dcv_xyz):
    """Per-arm through-traffic excess, cable and own-presynapse counts for one neuron.

    Returns None when the neuron fails a cohort gate, so the caller can count exclusions.
    """
    from scipy.spatial import cKDTree
    n = len(par)
    roots = np.flatnonzero(par < 0)
    if len(roots) == 0:
        return None
    root = int(roots[0])

    # ---- edges. Edge i is (i -> par[i]); its label is the DISTAL node's, which is what a
    # compartment label means on a rooted tree (the parent may already be the next arm).
    is_e = par >= 0
    elen = np.zeros(n); erad = np.zeros(n)
    elen[is_e] = np.linalg.norm(xyz[is_e] - xyz[par[is_e]], axis=1)
    erad[is_e] = 0.5 * (rad[is_e] + rad[par[is_e]])
    evol = np.pi * erad ** 2 * elen

    # ---- geodesic distance from the root, by one pass in topological (parent-first) order.
    order = np.argsort(_depth(par), kind="stable")
    geo = np.zeros(n)
    for i in order:
        if par[i] >= 0:
            geo[i] = geo[par[i]] + elen[i]

    # ---- own presynapses -> nearest node -> through-traffic by post-order accumulation.
    if len(pre_xyz) < MIN_PRE:
        return None
    tree = cKDTree(xyz)
    pre_node = tree.query(pre_xyz, k=1)[1]
    cnt = np.bincount(pre_node, minlength=n).astype(np.float64)
    distal = cnt.copy()
    for i in order[::-1]:                     # children before parents
        if par[i] >= 0:
            distal[par[i]] += distal[i]
    n_pre = len(pre_xyz)
    frac = distal / n_pre                     # traffic fraction of edge i

    # ---- equal-CABLE (not equal-distance) strata by soma distance, as the review specifies
    ei = np.flatnonzero(is_e)
    if len(ei) < N_STRATA:
        return None
    mid = 0.5 * (geo[ei] + geo[par[ei]])
    o = np.argsort(mid)
    cum = np.cumsum(elen[ei][o])
    edges_cut = np.searchsorted(cum, np.linspace(0, cum[-1], N_STRATA + 1)[1:-1])
    stratum = np.zeros(n, dtype=np.int32)
    stratum[ei[o]] = np.searchsorted(edges_cut, np.arange(len(o)), side="right")

    # ---- volume-weighted expected traffic fraction WITHIN each stratum.
    exp_f = np.zeros(N_STRATA)
    for s in range(N_STRATA):
        m = ei[stratum[ei] == s]
        w = evol[m].sum()
        exp_f[s] = (evol[m] * frac[m]).sum() / w if w > 0 else np.nan

    # ---- detections -> nearest node; drop the unplaceable; classify.
    if len(dcv_xyz) == 0:
        return None
    dd, dn = tree.query(dcv_xyz, k=1)
    placeable = dd <= FAR_UM * UM
    if placeable.sum() < MIN_OBJ:
        return None
    dn = dn[placeable]
    d_extra = cKDTree(pre_xyz).query(dcv_xyz[placeable], k=1)[0] > EXTRA_UM * UM

    # A detection snapped to the ROOT has no edge, so it has no traffic fraction; it is
    # perisomatic by construction. Everything else takes its own edge.
    peri = (geo[dn] < SOMA_UM * UM) | (par[dn] < 0)
    arm = np.array([LABEL_ARM.get(int(v), "") for v in lab[dn]], dtype=object)
    arm[peri] = "peri"
    excess = frac[dn] - exp_f[stratum[dn]]
    excess[par[dn] < 0] = np.nan           # no edge: undefined, not zero

    # Several object counts: the committed table's `n_obj` = placeable and non-perisomatic.
    # `frac_extra` matches the tracked cell_dcv_extrasynaptic_per_neuron.csv, not the review table.
    out = {"n_pre": n_pre,
           "n_obj_raw": int(len(dcv_xyz)),
           "n_obj_placed": int(placeable.sum()),
           "n_obj": int((~peri).sum()),
           "frac_dropped_far": float(1 - placeable.mean()),
           "frac_dropped_soma": float(peri.mean()),
           "cable_um": float(elen.sum() / UM),
           "frac_extra": float(d_extra.mean())}
    # all-arm (soma excluded) reproduces the committed `df_ext` / `df_ext_*`
    for tag, sel in [("", ~peri)] + [(f"_{a}", (arm == a)) for a in ARMS]:
        for who, m in [("ext", sel & d_extra), ("syn", sel & ~d_extra)]:
            v = excess[m]
            v = v[np.isfinite(v)]
            out[f"n_{who}{tag}"] = int(len(v))
            out[f"df_{who}{tag}"] = float(np.mean(v)) if len(v) else np.nan
    # per-arm cable and own-presynapse counts -- what (k) needs and the committed table lacks
    for a in ARMS:
        if a == "peri":
            m = is_e & (geo < SOMA_UM * UM)
        else:
            m = is_e & (geo >= SOMA_UM * UM) & np.isin(lab, [k for k, v in LABEL_ARM.items() if v == a])
        out[f"cable_um_{a}"] = float(elen[m].sum() / UM)
        out[f"n_pre_{a}"] = int(cnt[m].sum())
    return out


def _depth(par):
    """Depth of every node, so a parent always sorts before its children."""
    d = np.full(len(par), -1, dtype=np.int64)
    todo = list(np.flatnonzero(par < 0))
    for r in todo:
        d[r] = 0
    kids = {}
    for i, p in enumerate(par):
        if p >= 0:
            kids.setdefault(int(p), []).append(i)
    stack = list(todo)
    while stack:
        i = stack.pop()
        for c in kids.get(int(i), ()):
            d[c] = d[i] + 1
            stack.append(c)
    d[d < 0] = d.max() + 1          # unreachable (a second root's subtree): sort last
    return d


def stage_compute(ids, limit=None):
    """Run neuron_metrics over the cohort (or its first `limit`) and write OUT atomically."""
    import csv
    pre_xyz = np.load(os.path.join(CACHE, "pre_xyz.npy"))
    pre_off = np.load(os.path.join(CACHE, "pre_off.npy"))
    dcv_xyz = np.load(os.path.join(CACHE, "dcv_xyz.npy"))
    dcv_off = np.load(os.path.join(CACHE, "dcv_off.npy"))
    rows, skipped = [], 0
    todo = ids if limit is None else ids[:limit]
    for k, nid in enumerate(todo):
        sw = read_swc(os.path.join(SWCDIR, f"{nid}.swc"))
        if sw is None:
            skipped += 1; continue
        p = pre_xyz[pre_off[k]:pre_off[k + 1]].astype(np.float64)
        d = dcv_xyz[dcv_off[k]:dcv_off[k + 1]].astype(np.float64)
        try:
            m = neuron_metrics(*sw, p, d)
        except Exception as e:                      # one bad skeleton must not kill the run
            print(f"    WARN {nid}: {type(e).__name__}: {e}", flush=True)
            skipped += 1; continue
        if m is None:
            skipped += 1; continue
        m["root_783"] = nid
        rows.append(m)
        if (k + 1) % 250 == 0:
            print(f"    .. {k+1:,}/{len(todo):,} neurons, {len(rows):,} kept", flush=True)
    print(f"  analyzed {len(rows):,}; failed a gate or a skeleton: {skipped:,}", flush=True)
    rows = _attach_meta(rows)
    cols = ["root_783"] + [c for c in rows[0] if c != "root_783"]
    tmp = OUT + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    os.replace(tmp, OUT)
    print(f"  wrote {OUT} ({len(rows):,} rows x {len(cols)} cols)", flush=True)
    return rows


def _num(v):
    """True when `v` is a finite number (note csv.DictWriter writes NaN as lowercase "nan")."""
    if v is None or str(v).strip() == "":
        return False
    try:
        return np.isfinite(float(v))
    except ValueError:
        return False


def _attach_meta(rows):
    """Add side / cell_type / super_class from the meta feather (key `fafb_783_id`, as string).

    Fails loudly if over half the rows miss."""
    import pyarrow.dataset as ds
    want = ["side", "cell_type", "super_class"]
    t = ds.dataset(META, format="feather").to_table(columns=["fafb_783_id"] + want)
    m = {}
    ids = t.column("fafb_783_id").to_pylist()
    cols = {c: t.column(c).to_pylist() for c in want}
    for i, rid in enumerate(ids):
        m[str(rid)] = {c: cols[c][i] for c in want}
    hit = 0
    for r in rows:
        v = m.get(str(r["root_783"]))
        hit += v is not None
        for c in want:
            r[c] = (v or {}).get(c) or ""
    frac = hit / max(1, len(rows))
    print(f"  metadata join: {hit:,} of {len(rows):,} neurons matched ({frac:.1%})", flush=True)
    if frac < 0.5:
        raise SystemExit("metadata join missed over half the rows -- check the id column and its "
                         "dtype before trusting any per-type or per-hemisphere arm")
    return rows


def stage_compare():
    """Compare median excess of the four headline arms, committed vs rebuilt; print OK/DIFFERS."""
    import csv
    def med(path, col, nkey):
        with open(path) as fh:
            r = list(csv.DictReader(fh))
        v = np.array([float(x[col]) for x in r if _num(x.get(col))])
        return np.median(v), len(v)
    if not os.path.exists(OUT):
        sys.exit(f"compare: {OUT} absent -- run --stage compute first")
    if not os.path.exists(COMMIT):
        print(f"WARNING: compare SKIPPED: the reference {COMMIT} is absent (a table committed with no in-repo "
              "producer); the method was checked against it when it was written", file=sys.stderr)
        return
    print(f"\n  {'arm':<12}{'committed':>22}{'rebuilt':>22}   verdict")
    print(f"  {'-'*12}{'-'*22}{'-'*22}   {'-'*7}")
    ok = True
    # `_pn` in the committed table is the TRUNK: linker + primary neurite, soma excluded.
    # The rebuilt table splits those, so the comparison pools them back.
    for lab, c_col, r_cols in [("all", "df_ext", ["df_ext"]),
                               ("axon", "df_ext_ax", ["df_ext_ax"]),
                               ("dendrite", "df_ext_de", ["df_ext_de"]),
                               ("trunk", "df_ext_pn", ["df_ext_li", "df_ext_pn"])]:
        cm, cn = med(COMMIT, c_col, None)
        with open(OUT) as fh:
            rr = list(csv.DictReader(fh))
        if len(r_cols) == 1:
            v = np.array([float(x[r_cols[0]]) for x in rr if _num(x[r_cols[0]])])
        else:                       # pool by own-count weights, which is what one arm would be
            v = []
            for x in rr:
                num = den = 0.0
                for c in r_cols:
                    nn = x["n_ext_" + c.split("df_ext_")[1]]
                    if not _num(x[c]) or not nn:
                        continue
                    num += float(x[c]) * float(nn); den += float(nn)
                if den:
                    v.append(num / den)
            v = np.array(v)
        rm, rn = (np.median(v), len(v)) if len(v) else (np.nan, 0)
        good = np.isfinite(rm) and abs(rm - cm) <= max(0.02, 0.25 * abs(cm))
        ok &= bool(good)
        print(f"  {lab:<12}{cm:>+13.4f} (n={cn:>5}){rm:>+13.4f} (n={rn:>5})   "
              f"{'OK' if good else 'DIFFERS'}")
    print(f"\n  {'REPRODUCED' if ok else 'DOES NOT REPRODUCE -- do not tune towards the committed values;'}")
    if not ok:
        print("  report the difference and let ASB decide (a producer written after")
        print("  its artefact must regenerate on today's data, not be fitted to yesterday's).")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True,
                    choices=["pre", "dcv", "compute", "compare"])
    ap.add_argument("--limit", type=int, default=None,
                    help="compute: stop after N cohort members (a smoke test)")
    ap.add_argument("--det", help="detection table (default data/fafb/fafb_783_cell_dcv_v2_detections.parquet)")
    ap.add_argument("--flags", help="dcv: per-detection flag parquet (group_id, is_np); restricts to is_np")
    ap.add_argument("--cache", help="directory for the compact pre/dcv arrays (default data/cache/transit)")
    ap.add_argument("--out", help="compute/compare: the table to write/compare (default the committed path)")
    a = ap.parse_args()
    DCV, CACHE, OUT = a.det or DCV, a.cache or CACHE, a.out or OUT
    if a.stage == "compare":
        stage_compare()
    else:
        ids = cohort_ids()
        {"pre": stage_pre, "dcv": lambda i: stage_dcv(i, a.flags),
         "compute": lambda i: stage_compute(i, a.limit)}[a.stage](ids)
