"""Figure 7h: the DCV-rich cell-type screen on the UNSIGNED whole-brain FAFB operator, and the shared builder.

build() reproduces the signed screen's objects (originally an uncommitted session cell): FAFB 783 edges at
count >= 3, W[post, pre] = sign(pre) * count / total_input(post) (GABA / glutamate / histamine inhibitory,
neurotransmitter_verified then FAFB_top_nt), scaled so every row with input sums to 0.99, hence rho(|W|) =
0.99 by construction. Channels: the most numerous sensory type of each of the 13 sensory cell_class values.
Readout: central_brain_intrinsic neurons. Effect: sum|x' - x0| / sum|x0| over readout x channels.
Unsigned operator = |W|. Manipulation: row gain on the type's direct postsynaptic partners (own neurons
excluded; ASB decision D1). |W| has 1% headroom and its radius rises with any gain (Perron), so `--rho`
measures rho(|W'|) per type at x1.8 (ARPACK, warm-started; checked against the Perron bound and a
first-order estimate) and walks rejected types down the ladder [1.5, 1.35, 1.2, 1.1, 1.05]. `--solve` solves
at x1.8 for stable types and at the largest ladder gain stable for >= 95% of types, writing
data/derived/neuromod_screen_celltypes_unsigned.csv (signed schema plus gain_used). Stability is checked BEFORE every
solve: BiCGSTAB returns an artefact on a divergent operator without flagging it.
Run: python python/influence/neuromod_screen_unsigned.py --probe | --rho | --solve
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import sys, time, json, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import bicgstab, LinearOperator, eigs
from scipy.stats import spearmanr

from common.dcv_paths import REPO
B = REPO + "/"
RHO_TOL = 1e-3                       # house rule: rho - rho0 <= 1e-3, never a strict < vs 0.99
GAIN_TOP = 1.8
LADDER = [1.5, 1.35, 1.2, 1.1, 1.05]
RHO_CSV = B + "handoff/screen_unsigned_rho.csv"
OUT_CSV = B + "data/derived/neuromod_screen_celltypes_unsigned.csv"
BASE_NPY = B + "handoff/screen_unsigned_baseline.npy"
N_THREADS = int(os.environ.get("SCREEN_THREADS", "8"))


def build():
    """The signed screen's graph, channels, readout and type list (its original code, reproduced), plus |W|."""
    E = pd.read_feather(B + "data/fafb/fafb_783_simple_edgelist.feather", columns=["pre", "post", "count"])
    E = E[E["count"] >= 3]
    # O2 cannot read the laptop's fafb_783_meta_np.csv: O2's copy of that name is an older schema with no fafb_id and no sensory rows.
    # The six columns below, extracted, are all the screen needs and are what travels.
    _ext = B + "data/fafb/fafb_783_meta_np_screen.csv.gz"
    M = pd.read_csv(_ext if os.path.exists(_ext) else B + "data/fafb/fafb_783_meta_np.csv", low_memory=False,
                    usecols=["fafb_id", "cell_class", "super_class", "cell_type", "FAFB_top_nt",
                             "neurotransmitter_verified"])
    M = M.dropna(subset=["fafb_id"]).copy(); M["rid"] = M.fafb_id.astype("int64").astype(str)
    M = M.drop_duplicates("rid")
    nodes = sorted(set(E.pre) | set(E.post)); pos = {r: i for i, r in enumerate(nodes)}; N = len(nodes)
    ann = M.set_index("rid").reindex(nodes)
    INH = {"gaba", "glutamate", "histamine"}

    def simp(s):
        s = str(s).lower()
        if s in ("nan", ""): return None
        for k in ["gaba", "glutamate", "histamine", "acetylcholine", "serotonin", "dopamine", "octopamine"]:
            if s.startswith(k): return k
        for k in ["gaba", "glutamate", "histamine"]:
            if k in s and "negative" not in s.split(k)[0][-14:]: return k
        return None
    pred = ann.FAFB_top_nt.astype(str).str.lower().values
    ver = np.array([simp(x) for x in ann.neurotransmitter_verified.values])
    sign = np.where(np.isin(np.where(pd.isna(ver), pred, ver), list(INH)), -1.0, 1.0)
    pi = E.pre.map(pos).values; po = E.post.map(pos).values; cn = E["count"].values.astype(float)
    tot = np.zeros(N); np.add.at(tot, po, cn)
    Wp = (sp.csr_matrix((cn / np.maximum(tot[po], 1e-12) * sign[pi], (po, pi)), shape=(N, N)) * 0.99).tocsr()
    cls = ann.cell_class.astype(str).values; sup = ann.super_class.astype(str).values
    ct = ann.cell_type.astype(str).values
    is_sens = pd.Series(sup).str.contains("sensory", na=False).values
    rep = []
    for c in sorted(set(cls[is_sens]) - {"nan"}):
        v = pd.Series(ct[is_sens & (cls == c)]).value_counts(); v = v[v.index != "nan"]
        if len(v): rep.append((v.index[0], c))
    CH = [r[0] for r in rep]; CHC = [r[1] for r in rep]
    S = np.zeros((N, len(CH)))
    for j, t in enumerate(CH): S[np.flatnonzero(is_sens & (ct == t)), j] = 1.0
    ro = np.flatnonzero(sup == "central_brain_intrinsic")
    # the CURRENT DCV-rich list (ASB 2026-10-20), written by R/analysis/celltype_rich_current.R fafb from the
    # paper's rule (type median soma density > threshold)
    R = pd.read_csv(B + "data/derived/dcv_appearance/fafb_celltype_rich_current.csv")
    rich = set(R[R.rich.astype(str).str.lower().isin(["true", "1", "yes"])].cell_type.astype(str))
    # modulator labels are the paper's (fafb.meta, written by the same R script); the 13 sensory channels
    # keep the meta_np labels they were chosen with
    L = pd.read_csv(B + "data/derived/dcv_appearance/fafb_neuron_celltype_paper.csv", dtype={"root_783": str})
    # fillna BEFORE astype: under pandas >= 3 astype(str) keeps NaN as a float, which breaks string joins
    ct = np.asarray(L.set_index("root_783").cell_type.reindex(nodes).fillna("nan").astype(str).to_numpy(dtype=object), dtype=object)
    TYPES = sorted(t for t in rich if t != "nan" and (ct == t).sum() > 0)
    # Efferent rule: an efferent neuron's own postsynaptic partners are
    # incomplete (its axon leaves the volume), so partners() never uses one as a source. flow comes from
    # fafb_783_meta.feather, the table the R loader (fafb.meta) takes flow from; the six-column screen extract
    # carries no flow, so a missing feather STOPS rather than skipping the rule.
    _fm = B + "data/fafb/fafb_783_meta.feather"
    if not os.path.exists(_fm):
        raise SystemExit(f"efferent rule: {_fm} not found; the screen cannot run without flow")
    _f = pd.read_feather(_fm, columns=["fafb_783_id", "flow"])
    _eff = set(_f.loc[_f.flow.astype(str) == "efferent", "fafb_783_id"].astype("int64").astype(str))
    is_eff = np.isin(np.asarray(nodes).astype(str), list(_eff))
    assert 100 < is_eff.sum() <= len(_eff), ("efferent neurons in the graph", int(is_eff.sum()), len(_eff))
    # SCREEN_ONLY="typeA,typeB": solve only these types; the outputs then hold only these rows and must be
    # merged into the full tables
    only = [x for x in os.environ.get("SCREEN_ONLY", "").split(",") if x]
    if only:
        TYPES = [t for t in TYPES if t in set(only)]
        assert len(CH) == 13 and len(ro) == 32369 and len(TYPES) == len(set(only)), (len(TYPES), only)
    else:
        assert len(CH) == 13 and len(ro) == 32369 and len(TYPES) > 1000, (len(CH), len(ro), len(TYPES))
    Wu = abs(Wp).tocsr()                                   # THE UNSIGNED OPERATOR
    rs = np.asarray(Wu.sum(1)).ravel()
    assert abs(rs.max() - 0.99) < 1e-9 and (abs(rs[rs > 0] - 0.99) < 1e-9).all(), "rows are not 0.99"
    return dict(N=N, Wp=Wp, Wu=Wu, ct=ct, CH=CH, CHC=CHC, S=S, ro=ro, TYPES=TYPES, is_sens=is_sens, sup=sup,
                is_eff=is_eff)


def partners(G, t):
    """Direct postsynaptic partners of type t's NON-EFFERENT neurons, the type's own neurons excluded (the signed
    screen's rule, with efferent neurons never sources). Partner sets are identical signed and unsigned: |W| has the same sparsity pattern
    as W. A wholly efferent type returns two empty arrays; efferent_excluded(G, t) tells it from "no partners"."""
    own = np.flatnonzero(G["ct"] == t)
    src = own[~G["is_eff"][own]]
    d1 = np.unique((G["Wu"][:, src] != 0).nonzero()[0])
    return src, d1[~np.isin(d1, own)]


def efferent_excluded(G, t):
    """Number of type t's neurons dropped as sources (efferent neurons)."""
    return int(G["is_eff"][G["ct"] == t].sum())


def gained(G, ps, g):
    """|W| with the partners' ROWS scaled by g: a gain on their INPUTS (D_g @ W; ASB decision D1). D_g W
    and W D_g are similar, so radii measured under the older column gain are unchanged."""
    d = np.ones(G["N"]); d[ps] = g
    return (sp.diags(d) @ G["Wu"]).tocsr()


def rho_eigs(A, v0=None, tol=1e-7):  # leading |eigenvalue| by ARPACK, optionally warm-started
    return float(np.abs(eigs(A, k=1, which="LM", return_eigenvectors=False, maxiter=6000, tol=tol, v0=v0)[0]))


def perron_vectors(G):  # leading eigenvalue of |W| with its right (v) and left (u) Perron vectors
    lam, V = eigs(G["Wu"].tocsc(), k=1, which="LM", maxiter=6000, tol=1e-10)
    lam2, U = eigs(G["Wu"].T.tocsc(), k=1, which="LM", maxiter=6000, tol=1e-10)
    v = np.abs(V[:, 0].real); u = np.abs(U[:, 0].real)
    return float(abs(lam[0])), v, u


def solve(G, Wm, X0=None):
    """BiCGSTAB on (I - W) with a Neumann fallback, warm start, and the explicit residual returned
    (max over channels of max|(I-W)x - s| / max|s|)."""
    N, S = G["N"], G["S"]
    A = LinearOperator((N, N), matvec=lambda z: z - Wm @ z, dtype=np.float64)
    X = np.zeros_like(S); res = np.zeros(S.shape[1])
    for j in range(S.shape[1]):
        x0 = None if X0 is None else X0[:, j]
        x, info = bicgstab(A, S[:, j], x0=x0, rtol=1e-9, maxiter=4000)
        r = S[:, j] - A.matvec(x)
        if info != 0 or np.abs(r).max() > 1e-7:
            y = S[:, j].copy(); r2 = y.copy()
            for _ in range(3000):
                r2 = Wm @ r2; y += r2
                if np.abs(r2).max() < 1e-13: break
            x = y; r = S[:, j] - A.matvec(x)
        X[:, j] = x; res[j] = np.abs(r).max()
    return X, float(res.max())


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "--probe"
    t0 = time.time()
    G = build()
    N, Wu, ro, CH, CHC = G["N"], G["Wu"], G["ro"], G["CH"], G["CHC"]
    print(f"[setup] N={N} nnz={Wu.nnz} channels={len(CH)} readout={len(ro)} types={len(G['TYPES'])} "
          f"({time.time()-t0:.0f}s)", flush=True)
    rho0, v, u = perron_vectors(G)
    uv = u * v; uvs = uv.sum()
    print(f"[pin  ] rho(|W|)={rho0:.9f} by eigs; Perron bound (max row sum)=0.990000; "
          f"v>0 on {(v > 1e-9*v.max()).mean():.3f} of nodes, u>0 on {(u > 1e-9*u.max()).mean():.3f} "
          f"({time.time()-t0:.0f}s)", flush=True)

    if mode == "--structure":
        from scipy.sparse.csgraph import connected_components
        ncc, lab = connected_components(Wu, directed=True, connection="strong")
        sizes = np.bincount(lab); order = np.argsort(-sizes)
        giant = order[0]; gi = np.flatnonzero(lab == giant)
        print(f"[scc  ] {ncc} strong components; largest {sizes[order[:6]].tolist()}", flush=True)
        # closed classes: components receiving no input from outside themselves
        C = sp.csr_matrix((np.ones(Wu.nnz), Wu.nonzero()), shape=Wu.shape)
        src_lab = lab[C.nonzero()[1]]; dst_lab = lab[C.nonzero()[0]]
        ext = np.bincount(dst_lab[src_lab != dst_lab], minlength=ncc)
        closed = np.flatnonzero((ext == 0) & (sizes > 1))
        print(f"[scc  ] closed classes with >1 node: {len(closed)}, sizes {sorted(sizes[closed].tolist(), reverse=True)[:10]}; "
              f"left Perron support: {np.unique(lab[u > 1e-9*u.max()]).tolist()[:5]} sizes {sizes[np.unique(lab[u > 1e-9*u.max()])].tolist()[:5]}", flush=True)
        Wg = Wu[gi][:, gi].tocsc()
        rg = rho_eigs(Wg, tol=1e-9)
        lam = eigs(Wu.tocsc(), k=8, which="LM", return_eigenvectors=False, maxiter=6000, tol=1e-8)
        print(f"[scc  ] giant SCC n={len(gi)} rho(|W|_giant)={rg:.6f}; top-8 |eig| of |W|: "
              f"{np.round(np.sort(np.abs(lam))[::-1], 6).tolist()} ({time.time()-t0:.0f}s)", flush=True)
        rgs = rho_eigs(G["Wp"][gi][:, gi].tocsc(), tol=1e-7)
        print(f"[scc  ] giant SCC rho(W_signed_giant)={rgs:.6f}; readout in giant {np.isin(ro, gi).mean():.3f}", flush=True)
        json.dump(dict(n_scc=int(ncc), giant_n=int(len(gi)), rho_unsigned_giant=rg, rho_signed_giant=rgs,
                       closed_class_sizes=sorted(sizes[closed].tolist(), reverse=True),
                       top8_abs_eig_unsigned=np.sort(np.abs(lam))[::-1].tolist()),
                  open(B + "handoff/screen_unsigned_structure.json", "w"), indent=1)
        sys.exit(0)

    # ---- shared state for the forked workers (fork inherits globals; nothing is pickled) ------
    from scipy.sparse.csgraph import connected_components
    ncc, lab = connected_components(Wu, directed=True, connection="strong")
    sizes = np.bincount(lab); giant = int(np.argmax(sizes)); gi = np.flatnonzero(lab == giant)
    Wg = Wu[gi][:, gi].tocsr()
    lam_g, Vg = eigs(Wg, k=1, which="LM", maxiter=6000, tol=1e-10)
    lam_g2, Ug = eigs(Wg.T.tocsr(), k=1, which="LM", maxiter=6000, tol=1e-10)
    rho0_g = float(abs(lam_g[0])); vg = np.abs(Vg[:, 0].real); ug = np.abs(Ug[:, 0].real)
    uvg = ug * vg / (ug @ vg)
    gpos = -np.ones(N, dtype=int); gpos[gi] = np.arange(len(gi))
    print(f"[giant] n={len(gi)} rho0(|W|_giant)={rho0_g:.6f}; gate is rho(|W'|) <= {rho0 + RHO_TOL:.4f} "
          f"on the FULL operator, as in the signed screen ({time.time()-t0:.0f}s)", flush=True)
    import multiprocessing as mp

    def rho_small_blocks(ps, g):
        """Exact dense radius of every small (non-giant) strong component touched by a gained
        column; the full-operator radius is the max over blocks, so this plus the giant block
        reproduces eigs on the full operator without the cost."""
        worst, touched_closed = 0.0, False
        for b in np.unique(lab[ps]):
            if b == giant: continue
            bi = np.flatnonzero(lab == b)
            if len(bi) == 1:
                continue
            d = np.where(np.isin(bi, ps), g, 1.0)
            A = Wu[bi][:, bi].toarray() * d[:, None]      # row gain (ASB D1)
            r = float(np.abs(np.linalg.eigvals(A)).max())
            if r > worst: worst = r
            if r > 0.99 + 1e-9: touched_closed = True
        return worst, touched_closed

    def rho_giant(ps, g):
        pg = gpos[ps]; pg = pg[pg >= 0]
        d = np.ones(len(gi)); d[pg] = g
        return rho_eigs((sp.diags(d) @ Wg).tocsr(), v0=vg, tol=1e-8)   # row gain (ASB D1)

    def one_rho(t):
        src, ps = partners(G, t)
        row = dict(cell_type=t, n_src=len(src), n_part=len(ps))
        if not len(ps):
            row.update(status="no partners"); return row
        pg = gpos[ps]; pg = pg[pg >= 0]
        row["n_part_giant"] = int(len(pg))
        row["first_order_rho_giant_x1.8"] = rho0_g + (GAIN_TOP - 1) * rho0_g * uvg[pg].sum()
        Wm = gained(G, ps, GAIN_TOP)
        row["perron_bound_x1.8"] = float(np.asarray(Wm.sum(1)).max())
        row["rho_full_eigs_x1.8"] = rho_eigs(Wm, v0=v, tol=1e-7)
        rg = rho_giant(ps, GAIN_TOP); rsb, tc = rho_small_blocks(ps, GAIN_TOP)
        row.update({"rho_giant_x1.8": rg, "rho_smallblocks_x1.8": rsb, "touches_closed_class": tc,
                    "rho_blockmax_x1.8": max(rg, rsb, 0.99)})
        assert row["rho_full_eigs_x1.8"] <= row["perron_bound_x1.8"] + 1e-6, (t, row)
        stable18 = row["rho_full_eigs_x1.8"] <= rho0 + RHO_TOL
        row["stable_x1.8"] = bool(stable18)
        if stable18:
            row["critical_gain"] = np.inf; row["largest_ladder_gain"] = GAIN_TOP
        else:
            # monotone in g on a non-negative operator: bisect on log gain for rho_blockmax = gate
            lo, hi = 1.0, GAIN_TOP
            for _ in range(10):
                mid = float(np.sqrt(lo * hi))
                r = max(rho_giant(ps, mid), rho_small_blocks(ps, mid)[0], 0.99)
                if r <= rho0 + RHO_TOL: lo = mid
                else: hi = mid
            row["critical_gain"] = lo
            lad = [g for g in LADDER if g <= lo]
            row["largest_ladder_gain"] = max(lad) if lad else np.nan
        row["status"] = "ok" if stable18 else "unstable"
        return row

    if mode == "--rho":
        TY = G["TYPES"]
        out = []
        with fork_pool(N_THREADS) as pool:
            for k, r in enumerate(pool.imap(one_rho, TY, chunksize=2)):
                out.append(r)
                if (k + 1) % 100 == 0:
                    print(f"  rho {k+1}/{len(TY)} rejected so far {sum(1 for o in out if o.get('status') == 'unstable')} "
                          f"({time.time()-t0:.0f}s)", flush=True)
                    pd.DataFrame(out).to_csv(RHO_CSV, index=False)
        D = pd.DataFrame(out); D.to_csv(RHO_CSV, index=False)
        ok = D[D.status != "no partners"]
        print(f"[rho  ] x1.8: stable {int((ok.status == 'ok').sum())} rejected {int((ok.status == 'unstable').sum())} "
              f"no partners {int((D.status == 'no partners').sum())} ({time.time()-t0:.0f}s)", flush=True)
        cg = ok.critical_gain.values
        for g in [GAIN_TOP] + LADDER:
            print(f"    gain x{g:<5} stable for {(cg >= g).mean()*100:.1f}% of types with partners", flush=True)
        print(f"    5th percentile of critical gain = {np.percentile(cg, 5):.4f}; "
              f"eigs-vs-blockmax max |diff| = {np.abs(ok['rho_full_eigs_x1.8'] - ok['rho_blockmax_x1.8']).max():.2e}; "
              f"first-order vs giant eigs Spearman = {spearmanr(ok['first_order_rho_giant_x1.8'], ok['rho_giant_x1.8']).statistic:.3f}", flush=True)
        sys.exit(0)

    if mode == "--solve":
        D = pd.read_csv(RHO_CSV)
        ok = D[D.status != "no partners"]
        cg = ok.critical_gain.values
        g95 = max(g for g in [GAIN_TOP] + LADDER if (cg >= g).mean() >= 0.95)
        gains = [GAIN_TOP] if g95 == GAIN_TOP else [GAIN_TOP, g95]
        if len(sys.argv) > 2: gains = [float(x) for x in sys.argv[2:]]
        print(f"[solve] gains to run {gains}; x{g95} is the largest ladder gain stable for >= 95% "
              f"({(cg >= g95).mean()*100:.1f}%)", flush=True)
        if os.path.exists(BASE_NPY):
            xb = np.load(BASE_NPY); XB = None
        else:
            XB, res0 = solve(G, Wu); xb = XB[ro]; np.save(BASE_NPY, xb)
            print(f"[solve] unsigned baseline res={res0:.1e} ({time.time()-t0:.0f}s)", flush=True)
        sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum()
        iolf = CHC.index("olfactory_receptor_neuron")
        crit = dict(zip(D.cell_type, D.critical_gain)); npart = dict(zip(D.cell_type, D.n_part))
        nsrc = dict(zip(D.cell_type, D.n_src)); stat = dict(zip(D.cell_type, D.status))

        def one_solve(args):
            t, g = args
            base = dict(cell_type=t, n_src=nsrc[t], n_part=npart[t], gain_used=g)
            if stat[t] == "no partners":
                return dict(base, status="no partners")
            if not (crit[t] >= g):            # critical_gain inf => stable at every gain tried
                return dict(base, status="unstable", rho=np.nan)
            src, ps = partners(G, t)
            Wm = gained(G, ps, g)
            r = rho_eigs(Wm, v0=v, tol=1e-7)   # re-measured BEFORE the solve, never trusted from cache
            if not (r <= rho0 + RHO_TOL):
                return dict(base, status="unstable", rho=r)
            X, res = solve(G, Wm); x = X[ro]
            sa = np.abs(x).sum(0); sa = 100 * sa / sa.sum()
            return dict(base, status="ok", rho=r, max_residual=res,
                        sum_abs_pp=float(np.abs(sa - sb).sum()),
                        rel_change=float(np.abs(x - xb).sum() / np.abs(xb).sum()),
                        olf_pp=float(sa[iolf] - sb[iolf]),
                        reorder=float(1 - spearmanr(sb, sa).statistic))

        TY = list(G["TYPES"])
        jobs = [(t, g) for g in gains for t in TY]
        out = []
        with fork_pool(N_THREADS) as pool:
            for k, r in enumerate(pool.imap(one_solve, jobs, chunksize=1)):
                out.append(r)
                if (k + 1) % 50 == 0:
                    print(f"  solve {k+1}/{len(jobs)} ({time.time()-t0:.0f}s)", flush=True)
                    pd.DataFrame(out).to_csv(OUT_CSV, index=False)
        O = pd.DataFrame(out); O.to_csv(OUT_CSV, index=False)
        for g in gains:
            o = O[(O.gain_used == g) & (O.status == "ok")]
            print(f"[done ] x{g}: ok {len(o)} unstable {int(((O.gain_used == g) & (O.status == 'unstable')).sum())} "
                  f"max residual {o.max_residual.max():.1e}; rel_change median {o.rel_change.median():.5f} "
                  f"max {o.rel_change.max():.4f}; top 10: {', '.join(o.nlargest(10, 'rel_change').cell_type)}", flush=True)
        print(f"[done ] {(time.time()-t0)/60:.0f} min", flush=True)
        sys.exit(0)

    if mode == "--probe":
        for t in ["lLN2X03", "m_NSC_DILP", "APDN3"]:
            src, ps = partners(G, t)
            Wm = gained(G, ps, GAIN_TOP)
            bound = float(np.asarray(Wm.sum(1)).max())
            fo = rho0 + (GAIN_TOP - 1) * rho0 * uv[ps].sum() / uvs
            t1 = time.time(); r_cold = rho_eigs(Wm); tc = time.time() - t1
            t1 = time.time(); r_warm = rho_eigs(Wm, v0=v); tw = time.time() - t1
            print(f"  {t:12s} n_part {len(ps):5d} rho cold {r_cold:.6f} ({tc:.1f}s) warm {r_warm:.6f} "
                  f"({tw:.1f}s) first-order {fo:.6f} bound {bound:.4f}", flush=True)
        # threading: do 4 warm eigs concurrently
        src, ps = partners(G, "APDN3"); Wm = gained(G, ps, GAIN_TOP)
        t1 = time.time()
        with ThreadPoolExecutor(4) as ex:
            list(ex.map(lambda _: rho_eigs(Wm, v0=v), range(4)))
        print(f"  4 warm eigs on 4 threads: {time.time()-t1:.1f}s", flush=True)
        t1 = time.time(); X0, res0 = solve(G, Wu); print(f"  baseline solve res={res0:.1e} ({time.time()-t1:.1f}s)", flush=True)
        t1 = time.time(); X1, res1 = solve(G, Wm, X0=X0); print(f"  warm solve res={res1:.1e} ({time.time()-t1:.1f}s)", flush=True)
        sys.exit(0)
