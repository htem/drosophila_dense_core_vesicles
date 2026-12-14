#!/usr/bin/env python3
"""Step 2 of 2: degree-preserving and proximity-preserving nulls for the Figure 6a
DCV-percentile x DCV-percentile wiring matrix (BANC intrinsic neurons).

Input: the per-synapse table written by python/connectivity/dcv_assortativity_extract_synapses.py.
Every null keeps the observed synapses' pre-synaptic side fixed and re-draws only WHICH
post-synaptic partner each connection lands on, within a constraint set. Nulls:

  region      the published Figure 6a expectation (neuropil composition), analytic:
              E[i,j] = sum_k C[k,i] P[k,j] / S_k.  It is EXACTLY the mean of 'syn_neuropil'.
  syn_neuropil  synapse-level configuration model per neuropil: post-synaptic sites permuted
              among all synapses of the same neuropil. Preserves every neuron's out- and
              in-SYNAPSE total in every neuropil; synapses move one at a time.
  edge_neuropil  (MAIN) connection-level, degree-preserving: a connection = (neuropil, pre,
              post) with its synapse count w; targets permuted among connections of the SAME
              neuropil AND the SAME w. Preserves every neuron's out- and in-degree AND out- and
              in-synapse totals in every neuropil (indeed its whole weight sequence), and moves
              a connection's synapses together, so synapses of one pair are no longer treated
              as independent. This is a bipartite configuration model per (neuropil, weight)
              class; it permits a small number of duplicated pairs and autapses (counted).
  edge_neuropil_wbin  sensitivity: as edge_neuropil but weights pooled in ~1.5x log bins
              (1,2,3,4,5-6,7-9,10-14,...): in/out degree exact, out-synapse totals exact,
              in-synapse totals approximate (deviation reported).
  syn_cube10 / syn_cube50  proximity-preserving (Zheng et al. 2026 Nat Neurosci radius models,
              10 and 50 um): post-synaptic sites permuted among synapses lying in the same
              L-um cube (L = 10, 50), grid offset re-drawn uniformly per draw. Preserves every
              neuron's in- and out-synapse totals; a synapse may only be re-partnered locally.
  edge_cube10  degree- AND proximity-preserving: connections defined per 10-um cube, targets
              permuted within (cube, w).
  syn_cube<L>  for L in SWEEP: a smaller sensitivity sweep (n_draws/10 draws, min 16).
  global      analytic, no neuropil: E = row total x column total / N.
The edge_* and syn_cube* nulls repair autapses created by the shuffle (the data has none); unfixable ones are dropped
and counted. Neuron indices are packed into 17-bit fields of int64 sort keys.

Output: data/derived/connectivity/assortativity_matrix_nulls.csv (8x8 per null), data/derived/assortativity_null_
diagnostics.csv, and <work>/null_draws.npz (every draw's 8x8 matrix). With n_draws < 100 (a smoke test)
the two tables go to <work> instead, with a warning.

    python python/connectivity/dcv_assortativity_nulls.py <work_dir> [n_draws=1000] [n_proc=8]
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import os, sys, json, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import multiprocessing as mp
import numpy as np, pandas as pd, pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ORDER = ["<1st", "1-5", "5-25", "25-50", "50-75", "75-95", "95-99", ">99"]
NB = len(ORDER)
G = {}

def wbin(w):
    """Synapse count -> log-bin index (1,2,3,4,5-6,7-9, then x1.5 bins)."""
    edges = [1, 2, 3, 4, 5, 7, 10]
    while edges[-1] < 100000: edges.append(int(np.ceil(edges[-1] * 1.5)))
    return np.searchsorted(np.array(edges), w, side="right") - 1

def build_edges(key, pre, post):
    """Collapse synapses to connections (key, pre, post) -> w."""
    k = (key.astype(np.int64) << 34) | (pre.astype(np.int64) << 17) | post.astype(np.int64)
    u, w = np.unique(k, return_counts=True)
    return (u >> 34), ((u >> 17) & 0x1FFFF).astype(np.int32), (u & 0x1FFFF).astype(np.int32), w

def class_sorted(cls, *arrs):
    """Stable-sort cls and every array alongside it."""
    o = np.argsort(cls, kind="stable")
    return (cls[o],) + tuple(a[o] for a in arrs)

def dense_rank(cls_sorted):
    """Dense integer rank of a sorted class vector (0, 0, 1, 2, 2, ...)."""
    r = np.zeros(len(cls_sorted), np.int64)
    r[1:] = np.cumsum(cls_sorted[1:] != cls_sorted[:-1])
    return r

def perm_within(rank_sorted, rng):
    """Random permutation of positions that only moves items within runs of equal rank
    (rank_sorted is a non-decreasing dense integer rank, so +U[0,1) keeps runs apart)."""
    return np.argsort(rank_sorted + rng.random(len(rank_sorted)))

def blocks(cls_sorted):
    """Per item: start index and length of its run of equal class."""
    st = np.r_[0, np.flatnonzero(cls_sorted[1:] != cls_sorted[:-1]) + 1]
    ln = np.diff(np.r_[st, len(cls_sorted)]); b = np.repeat(np.arange(len(st)), ln)
    return dict(bstart=st[b], blen=ln[b])

def cube_ids(xyz, L, off):
    """Integer id of the L-um grid cube (offset by `off`) each point falls in."""
    c = np.floor((xyz + off) / L).astype(np.int64)
    c -= c.min(0)
    m1 = c[:, 1].max() + 1; m2 = c[:, 2].max() + 1
    return (c[:, 0] * m1 + c[:, 1]) * m2 + c[:, 2]

def draw(args):
    """One null draw for null `name` -> (8x8 bracket matrix, autapses left). Reads global G."""
    name, seed = args
    rng = np.random.default_rng(seed)
    g = G[name]
    if g["kind"] == "edge":
        # shuffle post targets within each class: sort by (class rank, random key)
        n = len(g["rank"])
        key = (g["rank"] << 37) | (rng.integers(0, 1 << 20, n, dtype=np.int64) << 17) | g["post"]
        newpost = np.sort(key) & 0x1FFFF
        newpost, resid = repair_autapses(g["pre"], newpost, g["bstart"], g["blen"], rng)
        keep = g["pre"] != newpost
        bq = G["bcode"][newpost]
        M = np.bincount((g["bpre"] * NB + bq)[keep], weights=g["w"][keep], minlength=NB * NB).reshape(NB, NB)
        return M, resid
    # synapse-level within jittered cubes
    L = g["L"]; off = rng.random(3) * L
    cid = cube_ids(G["xyz"], L, off)
    # pre-side neuron ids grouped by cube; post-side neuron ids grouped by cube in random order.
    # Pairing the two sorted streams position by position = a uniform random matching of the
    # cube's post-synaptic sites to its pre-synaptic sites.
    kp = np.sort((cid << 17) | G["pre_syn"])
    cs = kp >> 17; pre_s = kp & 0x1FFFF
    post_s = np.sort((cid << 37) | (rng.integers(0, 1 << 20, len(cid), dtype=np.int64) << 17) | G["post_syn"]) & 0x1FFFF
    starts = np.r_[0, np.flatnonzero(cs[1:] != cs[:-1]) + 1]
    lens = np.diff(np.r_[starts, len(cs)])
    bid = np.repeat(np.arange(len(starts)), lens)
    post_s, resid = repair_autapses(pre_s, post_s, starts[bid], lens[bid], rng)
    keep = pre_s != post_s
    M = np.bincount((G["bcode"][pre_s] * NB + G["bcode"][post_s])[keep], minlength=NB * NB).reshape(NB, NB).astype(float)
    return M, resid

def repair_autapses(pre, post, bstart, blen, rng, rounds=60):
    """The data contain no autapses, so a null must not create them. Each autapse a random
    matching creates is swapped with a random partner in the SAME constraint block, accepted only
    if neither position becomes an autapse; repeated. Returns the repaired targets and the number
    of autapses left (blocks that cannot be fixed, e.g. one neuron only) -- those are DROPPED from
    the null matrix and reported."""
    post = post.copy()
    for _ in range(rounds):
        bad = np.flatnonzero(pre == post)
        if len(bad) == 0: break
        q = bstart[bad] + (rng.random(len(bad)) * blen[bad]).astype(np.int64)
        ok = (q != bad) & (pre[bad] != post[q]) & (pre[q] != post[bad])
        bad, q = bad[ok], q[ok]
        # no position may take part in two swaps in one round
        _, iu = np.unique(q, return_index=True); bad, q = bad[iu], q[iu]
        m = ~np.isin(q, bad); bad, q = bad[m], q[m]
        post[bad], post[q] = post[q], post[bad].copy()
    return post, int((pre == post).sum())

def draw_syn_neuropil(C, P, rng):
    """Bracket-level exact sample of a per-neuropil stub permutation: for each neuropil, a
    random 8x8 contingency table with margins C[k,:], P[k,:] (sequential multivariate
    hypergeometric) -- identical in distribution to permuting the post sites."""
    M = np.zeros((NB, NB))
    for k in range(C.shape[0]):
        col = P[k].copy()
        for i in range(NB):
            if C[k, i] == 0: continue
            x = rng.multivariate_hypergeometric(col, C[k, i]); M[i] += x; col -= x
    return M

def main(work, n_draws=1000, n_proc=8):
    t0 = time.time()
    syn = pq.read_table(os.path.join(work, "banc_intrinsic_synapses.parquet")).to_pandas()
    bi = pd.read_csv(os.path.join(work, "bracket_index.csv"), dtype={"root_id": str})
    bcode = bi["bracket"].map({b: i for i, b in enumerate(ORDER)}).to_numpy()
    assert not np.isnan(bcode.astype(float)).any()
    pre = syn["pre"].to_numpy(); post = syn["post"].to_numpy(); npl = syn["neuropil"].to_numpy().astype(np.int64)
    bpre = bcode[pre]; bpost = bcode[post]
    N = len(pre)
    O = np.bincount(bpre * NB + bpost, minlength=NB * NB).reshape(NB, NB).astype(float)
    K = npl.max() + 1
    C = np.zeros((K, NB), np.int64); P = np.zeros((K, NB), np.int64)
    np.add.at(C, (npl, bpre), 1); np.add.at(P, (npl, bpost), 1)
    S = C.sum(1)
    E_region = sum(np.outer(C[k], P[k] / S[k]) for k in range(K) if S[k] > 0)
    E_global = np.outer(O.sum(1), O.sum(0)) / O.sum()
    diag = []
    print(f"{N:,} synapses; O read in {time.time()-t0:.0f}s", flush=True)

    # ---- connection-level classes -------------------------------------------------------
    G["xyz"] = syn[["x", "y", "z"]].to_numpy().astype(np.float64) / 1000.0     # nm -> um
    G["pre_syn"] = pre.astype(np.int64); G["post_syn"] = post.astype(np.int64); G["bcode"] = bcode.astype(np.int64)
    ek, epre, epost, ew = build_edges(npl, pre, post)
    # With degree preserved (edge_neuropil), no observed / expected value of the matrix differs by more than 13% from that under 'region', the drawn one.
    for name, cls_key in (("edge_neuropil", ek * 200000 + ew),
                          ("edge_neuropil_wbin", ek * 200000 + wbin(ew))):
        cls, a, b, w = class_sorted(cls_key, epre, epost, ew)
        G[name] = dict(kind="edge", cls=cls, rank=dense_rank(cls), **blocks(cls), bpre=bcode[a].astype(np.int64), bpost=bcode[b].astype(np.int64),
                       w=w.astype(float), pre=a.astype(np.int64), post=b.astype(np.int64))
        # mixability: a class can change the bracket matrix only if it holds >1 distinct post
        # bracket AND >1 distinct pre bracket
        df = pd.DataFrame({"c": cls, "bp": bcode[a], "bq": bcode[b], "w": w})
        agg = df.groupby("c").agg(n=("w", "size"), syn=("w", "sum"), npre=("bp", "nunique"), npost=("bq", "nunique"))
        mix = (agg.n > 1) & (agg.npre > 1) & (agg.npost > 1)
        diag.append(dict(null=name, n_units=len(cls), unit="connection (neuropil, pre, post)",
                         n_classes=len(agg), frac_syn_in_singleton_classes=float(agg.syn[agg.n == 1].sum() / N),
                         frac_syn_in_mixable_classes=float(agg.syn[mix].sum() / N)))
    # 10-um cube connections (fixed grid; offset 0) for the degree+proximity null
    c10 = np.floor(G["xyz"] / 10.0).astype(np.int64); c10 -= c10.min(0)
    cube = (c10[:, 0] * (c10[:, 1].max() + 1) + c10[:, 1]) * (c10[:, 2].max() + 1) + c10[:, 2]
    _, cube_c = np.unique(cube, return_inverse=True)
    ck, cpre, cpost, cw = build_edges(cube_c, pre, post)
    cls, a, b, w = class_sorted(ck * 200000 + cw, cpre, cpost, cw)
    G["edge_cube10"] = dict(kind="edge", cls=cls, rank=dense_rank(cls), **blocks(cls), bpre=bcode[a].astype(np.int64), bpost=bcode[b].astype(np.int64),
                            w=w.astype(float), pre=a.astype(np.int64), post=b.astype(np.int64))
    df = pd.DataFrame({"c": cls, "bp": bcode[a], "bq": bcode[b], "w": w})
    agg = df.groupby("c").agg(n=("w", "size"), syn=("w", "sum"), npre=("bp", "nunique"), npost=("bq", "nunique"))
    mix = (agg.n > 1) & (agg.npre > 1) & (agg.npost > 1)
    diag.append(dict(null="edge_cube10", n_units=len(cls), unit="connection (10-um cube, pre, post)",
                     n_classes=len(agg), frac_syn_in_singleton_classes=float(agg.syn[agg.n == 1].sum() / N),
                     frac_syn_in_mixable_classes=float(agg.syn[mix].sum() / N)))
    SWEEP = [2.5, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0]
    for L in SWEEP:
        G[f"syn_cube{L:g}"] = dict(kind="syn", L=L)
        cid = cube_ids(G["xyz"], L, np.zeros(3))
        df = pd.DataFrame({"c": cid, "a": pre, "b": post, "bp": bpre, "bq": bpost})
        agg = df.groupby("c").agg(n=("a", "size"), npre=("a", "nunique"), npost=("b", "nunique"),
                                  nbp=("bp", "nunique"), nbq=("bq", "nunique"))
        wts = agg.n.to_numpy()
        def wmed(x):
            o = np.argsort(x); cw_ = np.cumsum(wts[o]); return float(x[o][np.searchsorted(cw_, cw_[-1] / 2)])
        mix = (agg.n > 1) & (agg.nbp > 1) & (agg.nbq > 1)
        diag.append(dict(null=f"syn_cube{L:g}", n_units=N, unit=f"synapse ({L:g}-um cube, offset 0 for diagnostics)",
                         n_classes=len(agg), syn_weighted_median_pre_neurons_per_cube=wmed(agg.npre.to_numpy()),
                         syn_weighted_median_post_neurons_per_cube=wmed(agg.npost.to_numpy()),
                         frac_syn_in_mixable_classes=float(wts[mix.to_numpy()].sum() / N)))
    print(f"classes built {time.time()-t0:.0f}s; {len(ew):,} neuropil connections; {len(cw):,} cube connections", flush=True)

    # ---- constraint checks on one draw at NEURON level ---------------------------------
    rng = np.random.default_rng(1)
    for name in ("edge_neuropil", "edge_neuropil_wbin", "edge_cube10"):
        g = G[name]; n = len(g["rank"])
        key = (g["rank"] << 37) | (rng.integers(0, 1 << 20, n, dtype=np.int64) << 17) | g["post"]
        raw = np.sort(key) & 0x1FFFF
        newpost, resid = repair_autapses(g["pre"], raw, g["bstart"], g["blen"], rng)
        nn = int(max(g["post"].max(), g["pre"].max())) + 1
        din0 = np.bincount(g["post"], minlength=nn); din1 = np.bincount(newpost, minlength=nn)
        sin0 = np.bincount(g["post"], weights=g["w"], minlength=nn); sin1 = np.bincount(newpost, weights=g["w"], minlength=nn)
        dout_ok = True   # pre side never moves
        dup = pd.DataFrame({"k": g["cls"] // 200000, "a": g["pre"], "b": newpost}).duplicated().sum()
        d = next(x for x in diag if x["null"] == name)
        d.update(outdegree_outstrength_preserved_exactly=dout_ok,
                 indegree_preserved_exactly=bool((din0 == din1).all()),
                 instrength_preserved_exactly=bool(np.allclose(sin0, sin1)),
                 instrength_median_abs_rel_dev=float(np.median(np.abs(sin1 - sin0)[sin0 > 0] / sin0[sin0 > 0])),
                 autapse_conn_frac_before_repair=float((g["pre"] == raw).mean()),
                 autapse_conn_left_after_repair=int(resid),
                 duplicated_pair_conn_frac=float(dup / n))
    # analytic self-pair (autapse) content of the region expectation, per diagonal cell
    selfE = np.zeros(NB)
    dfp = pd.DataFrame({"k": npl, "n": pre}).value_counts().rename("a")
    dfq = pd.DataFrame({"k": npl, "n": post}).value_counts().rename("b")
    j = pd.concat([dfp, dfq], axis=1, join="inner").reset_index()
    j["e"] = j.a * j.b / S[j.k.to_numpy()]
    for i, v in j.groupby(bcode[j.n.to_numpy()]).e.sum().items(): selfE[i] = v
    diag += [dict(null="syn_neuropil", n_units=N, unit="synapse", n_classes=int((S > 0).sum()))]

    # ---- draws -------------------------------------------------------------------------
    draws = {}; resid_left = {}
    names = ["edge_neuropil", "edge_neuropil_wbin", "edge_cube10", "syn_cube10", "syn_cube50"]
    sweep_names = [f"syn_cube{L:g}" for L in SWEEP if f"syn_cube{L:g}" not in names]
    n_sweep = max(n_draws // 10, 16)
    with fork_pool(n_proc) as pool:
        for j, name in enumerate(names):
            t1 = time.time()
            out = pool.map(draw, [(name, 1000003 * (j + 1) + s) for s in range(n_draws)], chunksize=8)
            draws[name] = np.array([o[0] for o in out]); resid_left[name] = [o[1] for o in out]
            print(f"  {name}: {n_draws} draws in {time.time()-t1:.0f}s", flush=True)
        for j, name in enumerate(sweep_names):
            t1 = time.time()
            out = pool.map(draw, [(name, 7000003 * (j + 1) + s) for s in range(n_sweep)], chunksize=2)
            draws[name] = np.array([o[0] for o in out]); resid_left[name] = [o[1] for o in out]
            print(f"  {name}: {n_sweep} draws in {time.time()-t1:.0f}s", flush=True)
    rng = np.random.default_rng(7)
    t1 = time.time()
    draws["syn_neuropil"] = np.array([draw_syn_neuropil(C, P, rng) for _ in range(n_draws)])
    print(f"  syn_neuropil: {n_draws} draws in {time.time()-t1:.0f}s", flush=True)
    np.savez_compressed(os.path.join(work, "null_draws.npz"), O=O, E_region=E_region, **draws)

    # ---- summarise ---------------------------------------------------------------------
    def bh(p):
        """Benjamini-Hochberg q-values."""
        p = np.asarray(p); m = len(p); o = np.argsort(p)
        q = p[o] * m / np.arange(1, m + 1); q = np.minimum.accumulate(q[::-1])[::-1]
        out = np.empty(m); out[o] = np.minimum(q, 1); return out
    from scipy.stats import norm
    rows = []
    for name in ["region", "global"] + ["syn_neuropil"] + names + sweep_names:
        if name in ("region", "global"):
            E = E_region if name == "region" else E_global
            for i in range(NB):
                for j in range(NB):
                    rows.append(dict(null=name, pre_bracket=ORDER[i], post_bracket=ORDER[j], observed=O[i, j],
                                     expected=E[i, j], oe=O[i, j] / E[i, j], n_null=0))
            continue
        D = draws[name]; E = D.mean(0); sd = D.std(0, ddof=1)
        dev = np.abs(D - E); odev = np.abs(O - E)
        p_emp = (1 + (dev >= odev[None] - 1e-9).sum(0)) / (len(D) + 1)
        z = (O - E) / np.where(sd > 0, sd, np.nan)
        p_z = 2 * norm.sf(np.abs(z))
        lo, hi = np.quantile(D, [0.025, 0.975], axis=0)
        for i in range(NB):
            for j in range(NB):
                rows.append(dict(null=name, pre_bracket=ORDER[i], post_bracket=ORDER[j], observed=O[i, j],
                                 expected=E[i, j], oe=O[i, j] / E[i, j],
                                 null_oe_lo=lo[i, j] / E[i, j], null_oe_hi=hi[i, j] / E[i, j],
                                 oe_lo=O[i, j] / hi[i, j] if hi[i, j] > 0 else np.nan,
                                 oe_hi=O[i, j] / lo[i, j] if lo[i, j] > 0 else np.nan,
                                 null_sd=sd[i, j], z=z[i, j], p_emp=p_emp[i, j], p_z=p_z[i, j], n_null=len(D)))
    res = pd.DataFrame(rows)
    for name, g in res.groupby("null"):
        if g["n_null"].iloc[0] > 0:
            res.loc[g.index, "q_emp_bh"] = bh(g["p_emp"].to_numpy())
            res.loc[g.index, "q_z_bh"] = bh(g["p_z"].to_numpy())
    # a smoke test (< 100 draws) writes into <work>, never into the tracked data/derived/ tables, so a partial
    # result cannot be committed by a missed restore
    out_dir = os.path.join(REPO, "data/derived/connectivity") if n_draws >= 100 else work
    if out_dir == work:
        print(f"WARNING: {n_draws} draws < 100 -- treated as a SMOKE TEST; tables go to {work}, "
              "NOT data/derived/", flush=True)
    res.to_csv(os.path.join(out_dir, "assortativity_matrix_nulls.csv"), index=False)
    for d in diag:
        if d["null"] in resid_left:
            d["autapses_dropped_per_draw_mean"] = float(np.mean(resid_left[d["null"]]))
            d["autapses_dropped_frac_of_synapses"] = float(np.mean(resid_left[d["null"]]) / N) if d["unit"].startswith("synapse") else np.nan
    diag.append(dict(null="region", unit="analytic", self_pair_expected_diag=";".join(f"{ORDER[i]}:{selfE[i]:.1f}" for i in range(NB)),
                     self_pair_share_of_diag_expectation=";".join(f"{ORDER[i]}:{selfE[i]/E_region[i,i]:.4f}" for i in range(NB))))
    pd.DataFrame(diag).to_csv(os.path.join(out_dir, "assortativity_null_diagnostics.csv"), index=False)
    json.dump(dict(n_synapses=int(N), n_draws=n_draws, n_neuropil_connections=int(len(ew)),
                   n_cube10_connections=int(len(cw)), n_neuropils=int((S > 0).sum())),
              open(os.path.join(work, "null_run.json"), "w"), indent=1)
    print(f"done {time.time()-t0:.0f}s")

if __name__ == "__main__":
    a = sys.argv
    main(a[1], int(a[2]) if len(a) > 2 else 1000, int(a[3]) if len(a) > 3 else 8)
