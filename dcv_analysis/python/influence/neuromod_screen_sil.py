"""Figure 7 screen of DCV-rich cell types under the SILENCING RULE, signed and unsigned operators.

Every DCV-rich type perturbed alone (row gain on its partners), 13 modality-representative channels in, each
channel on its own operator with every other sensory neuron deleted (influence_common.channel_operator),
central-brain intrinsic readout. Effect = sum_k sum|x'_k - x*_k| / sum_k sum|x*_k|, baseline x*_k solved on
the same channel operator. Graph, channels, readout, type list and gain are neuromod_screen_unsigned.build()'s.
Stability per channel operator and manipulation, BEFORE any solve:
  unsigned  deleting nodes cannot raise the Perron root, so a type whose full operator passed at x1.8
            (handoff/screen_unsigned_rho.csv) passes on all channels (bound recorded, not re-measured).
            Rejected types get all 13 channel radii measured, and a critical gain bisected (min over
            failing channels) with the binding channel named.
  signed    no such bound, so all 13 channel radii are measured for every type.
Gate: rho <= 0.99 + RHO_TOL (silencing leaves rho0 = 0.99 on every channel operator).
Outputs (suffix _sil: never compare with unsilenced tables)
  handoff/screen_rho_<op>_sil.csv           per type x channel radii, status, critical gain
  handoff/screen_baseline_<op>_sil.npy      readout x 13 channel baselines, each on its W_k
  data/derived/influence/neuromod_screen_celltypes_sil.csv      signed / ..._unsigned_sil.csv unsigned (signed-screen schema
                                            + gain_used + max_residual)
Run:  python python/influence/neuromod_screen_sil.py --operator unsigned --rho
      python python/influence/neuromod_screen_sil.py --operator unsigned --solve [gain ...] [--reuse-radii]
      (same with --operator signed; default gains: signed x1.8, unsigned x1.8 and the largest
       ladder gain stable for >= 95% of types)
"""
from __future__ import annotations

from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import sys, os, time, json
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import eigs
from scipy.stats import spearmanr
import multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as IC
from neuromod_screen_unsigned import build, partners, B

GAIN_TOP = 1.8
LADDER = [1.5, 1.35, 1.2, 1.1, 1.05]
N_PROC = int(os.environ.get("SCREEN_THREADS", "9"))
RHO_UNSIGNED_FULL = B + "handoff/screen_unsigned_rho.csv"      # unsilenced full-operator radii (bound)


def paths(op):  # output paths for operator `op` ("signed" | "unsigned")
    return dict(rho=B + f"handoff/screen_rho_{op}_sil.csv",
                base=B + f"handoff/screen_baseline_{op}_sil.npy",
                out=B + ("data/derived/influence/neuromod_screen_celltypes_sil.csv" if op == "signed" else "data/derived/neuromod_screen_celltypes_unsigned_sil.csv"))


if __name__ == "__main__":
    args = sys.argv[1:]
    op = args[args.index("--operator") + 1]; assert op in ("signed", "unsigned")
    mode = "--rho" if "--rho" in args else "--solve"
    P = paths(op)
    t0 = time.time()
    G = build()
    N, ro, CH, CHC, S, ct = G["N"], G["ro"], G["CH"], G["CHC"], G["S"], G["ct"]
    W = G["Wu"] if op == "unsigned" else G["Wp"]
    is_sens = G["is_sens"]                      # the signed screen's rule: super_class contains 'sensory'
    chan_rows = [np.flatnonzero(S[:, j] > 0) for j in range(len(CH))]
    Wk = [IC.channel_operator(W, is_sens, r) for r in chan_rows]
    rho0 = IC.spectral_radius(W.tocsr(), tol=1e-9)
    rho0_k = [IC.spectral_radius(Wk[j], tol=1e-9) for j in range(len(CH))]
    assert abs(rho0 - 0.99) < 1e-6 and all(abs(r - 0.99) < 1e-6 for r in rho0_k), (rho0, rho0_k)
    lam, V = eigs(G["Wu"].tocsr(), k=1, which="LM", maxiter=6000, tol=1e-10); v0 = np.abs(V[:, 0].real)
    print(f"[setup] op={op} N={N} nnz(W)={W.nnz} sensory={int(is_sens.sum())} channels={len(CH)} "
          f"nnz(W_k) {min(w.nnz for w in Wk)}-{max(w.nnz for w in Wk)} rho0={rho0:.6f} rho0_k all 0.99 "
          f"({time.time()-t0:.0f}s)", flush=True)

    def chan_gained(j, ps, g):
        """D_k (D_g W) D_k from the cached channel operator: ROWS scaled, a gain on the partners' INPUTS
        (ASB decision D1). Radii are identical under a row or column gain (D W ~ W D); solved states differ."""
        return IC.scale_rows(Wk[j], ps, g)

    def rho_k(j, ps, g):  # radius of gained channel operator j (unsigned: checked against the Perron bound)
        A = chan_gained(j, ps, g)
        r = IC.spectral_radius(A, v0=v0, tol=1e-6)   # gate tolerance is 1e-3; 1e-6 is ample
        if op == "unsigned":
            assert r <= IC.perron_bound(A) + 1e-6, (j, r)
        return r

    # ------------------------------------------------------------------ rho phase ----------
    if mode == "--rho":
        full = pd.read_csv(RHO_UNSIGNED_FULL).set_index("cell_type") if op == "unsigned" else None

        def one(t):
            src, ps = partners(G, t)
            row = dict(cell_type=t, n_src=len(src), n_part=len(ps))
            if not len(ps):
                row["status"] = "no partners"; return row
            if op == "unsigned" and bool(full.loc[t, "stable_x1.8"]):
                # Perron monotonicity: every channel operator's radius <= the full operator's
                row.update({f"rho_x1.8_{c}": np.nan for c in CH})
                row.update({"rho_max_x1.8": float(full.loc[t, "rho_full_eigs_x1.8"]), "rho_source": "bound: full-operator eigs (Perron monotone)",
                            "stable_x1.8": True, "status": "ok", "critical_gain": np.inf, "binding_channel": "", "largest_ladder_gain": GAIN_TOP})
                return row
            rk = np.array([rho_k(j, ps, GAIN_TOP) for j in range(len(CH))])
            row.update({f"rho_x1.8_{c}": float(r) for c, r in zip(CH, rk)})
            row.update({"rho_max_x1.8": float(rk.max()), "rho_source": "measured per channel", "binding_channel": CH[int(rk.argmax())]})
            stable = bool(rk.max() <= rho0 + IC.RHO_TOL)
            row.update({"stable_x1.8": stable, "status": "ok" if stable else "unstable"})
            if op == "unsigned":
                row["rho_full_unsilenced_x1.8"] = float(full.loc[t, "rho_full_eigs_x1.8"])
                row["bound_holds"] = bool(rk.max() <= full.loc[t, "rho_full_eigs_x1.8"] + 1e-6)
                if stable:
                    row.update(critical_gain=np.inf, largest_ladder_gain=GAIN_TOP)
                else:
                    failing = [j for j in range(len(CH)) if rk[j] > rho0 + IC.RHO_TOL]
                    lo, hi = 1.0, GAIN_TOP
                    for _ in range(10):
                        mid = float(np.sqrt(lo * hi)); still = []
                        for j in failing:
                            if rho_k(j, ps, mid) > rho0 + IC.RHO_TOL: still.append(j)
                        if still: hi = mid; failing = still     # channels passing at mid pass below it
                        else: lo = mid
                    row["critical_gain"] = lo
                    lad = [g for g in LADDER if g <= lo]
                    row["largest_ladder_gain"] = max(lad) if lad else np.nan
            return row

        TY = G["TYPES"]; out = []
        with fork_pool(N_PROC) as pool:
            for k, r in enumerate(pool.imap(one, TY, chunksize=2)):
                out.append(r)
                if (k + 1) % 100 == 0:
                    print(f"  rho {k+1}/{len(TY)} rejected so far {sum(1 for o in out if o.get('status') == 'unstable')} "
                          f"({time.time()-t0:.0f}s)", flush=True)
                    pd.DataFrame(out).to_csv(P["rho"], index=False)
        D = pd.DataFrame(out); D.to_csv(P["rho"], index=False)
        ok = D[D.status != "no partners"]
        print(f"[rho  ] {op} silenced x1.8: stable {int((ok.status == 'ok').sum())} rejected "
              f"{int((ok.status == 'unstable').sum())} no partners {int((D.status == 'no partners').sum())} "
              f"({time.time()-t0:.0f}s)", flush=True)
        if op == "unsigned":
            cg = ok.critical_gain.values
            for g in [GAIN_TOP] + LADDER:
                print(f"    gain x{g:<5} stable for {(cg >= g).mean()*100:.1f}% of types with partners", flush=True)
            print(f"    bound_holds on measured types: {ok.bound_holds.dropna().all()}; binding channels: "
                  f"{ok.loc[ok.status == 'unstable', 'binding_channel'].value_counts().to_dict()}", flush=True)
        sys.exit(0)

    # ------------------------------------------------------------------ solve phase --------
    D = pd.read_csv(P["rho"])
    ok = D[D.status != "no partners"]
    # --reuse-radii: take a type's signed per-channel max radius at a non-top gain from the existing output
    # table instead of re-measuring (~10 h). Valid because D_g W and W D_g are similar, so radii do not
    # depend on the gain axis. Types with no stored radius are measured. Off by default.
    reuse = "--reuse-radii" in args
    stored_rho = {}
    if reuse and os.path.exists(P["out"]):
        _o = pd.read_csv(P["out"])
        stored_rho = {(t, round(float(g), 6)): r for t, g, r in zip(_o.cell_type, _o.gain_used, _o.rho) if np.isfinite(r)}
        print(f"[solve] WARNING --reuse-radii: {len(stored_rho)} stored radii reused (similarity-invariant under the "
              f"row/column gain switch), not re-measured", flush=True)
    rest = [a for a in args if a not in ("--operator", op, "--solve", "--reuse-radii")]
    if rest:
        gains = [float(x) for x in rest]
    elif op == "signed":
        gains = [GAIN_TOP]
    else:
        cg = ok.critical_gain.values
        g95 = max(g for g in [GAIN_TOP] + LADDER if (cg >= g).mean() >= 0.95)
        gains = [GAIN_TOP] if g95 == GAIN_TOP else [GAIN_TOP, g95]
    print(f"[solve] op={op} gains {gains}", flush=True)
    if os.path.exists(P["base"]):
        xb = np.load(P["base"])
    else:
        xb = np.zeros((len(ro), len(CH))); res0 = []
        for j in range(len(CH)):
            x, r = IC.solve_channel_iterative(Wk[j], S[:, j]); xb[:, j] = x[ro]; res0.append(r)
        np.save(P["base"], xb)
        print(f"[solve] baselines on 13 channel operators, max residual {max(res0):.1e} ({time.time()-t0:.0f}s)", flush=True)
    sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum()
    iolf = CHC.index("olfactory_receptor_neuron")
    stat = dict(zip(D.cell_type, D.status)); npart = dict(zip(D.cell_type, D.n_part)); nsrc = dict(zip(D.cell_type, D.n_src))
    crit = dict(zip(D.cell_type, D.get("critical_gain", pd.Series(np.nan, index=D.index))))

    def one_solve(a):
        t, g = a
        base = dict(cell_type=t, n_src=nsrc[t], n_part=npart[t], gain_used=g, gain_axis="row")
        if stat[t] == "no partners":
            return dict(base, status="no partners")
        src, ps = partners(G, t)
        if op == "unsigned":
            if not (crit[t] >= g):
                return dict(base, status="unstable", rho=np.nan)
            rmax = np.nan                      # gated by the rho phase (measured or Perron-bounded)
        else:
            if g == GAIN_TOP:
                if stat[t] != "ok":
                    return dict(base, status="unstable", rho=np.nan)
                rmax = np.nan
            else:                              # signed at another gain: measure all 13 now, before solving
                key = (t, round(float(g), 6))
                if key in stored_rho:
                    rmax = float(stored_rho[key])
                else:
                    rk = [rho_k(j, ps, g) for j in range(len(CH))]; rmax = float(max(rk))
                if rmax > rho0 + IC.RHO_TOL:
                    return dict(base, status="unstable", rho=rmax)
        X = np.zeros_like(xb); res = []
        for j in range(len(CH)):
            x, r = IC.solve_channel_iterative(chan_gained(j, ps, g), S[:, j]); X[:, j] = x[ro]; res.append(r)
        sa = np.abs(X).sum(0); sa = 100 * sa / sa.sum()
        return dict(base, status="ok", rho=rmax, max_residual=float(max(res)),
                    sum_abs_pp=float(np.abs(sa - sb).sum()),
                    rel_change=float(np.abs(X - xb).sum() / np.abs(xb).sum()),
                    olf_pp=float(sa[iolf] - sb[iolf]),
                    reorder=float(1 - spearmanr(sb, sa).statistic))

    TY = list(G["TYPES"]); jobs = [(t, g) for g in gains for t in TY]; out = []
    # rows for OTHER gains already in the table are kept (read once, before any checkpoint write)
    prev = pd.read_csv(P["out"]) if os.path.exists(P["out"]) else pd.DataFrame()
    if len(prev): prev = prev[~prev.gain_used.isin(gains)]
    def write(rows):
        pd.concat([prev, pd.DataFrame(rows)], ignore_index=True).to_csv(P["out"], index=False)
    with fork_pool(N_PROC) as pool:
        for k, r in enumerate(pool.imap(one_solve, jobs, chunksize=1)):
            out.append(r)
            if (k + 1) % 50 == 0:
                print(f"  solve {k+1}/{len(jobs)} ({time.time()-t0:.0f}s)", flush=True)
                write(out)
    O = pd.DataFrame(out); write(out)
    for g in gains:
        o = O[(O.gain_used == g) & (O.status == "ok")]
        print(f"[done ] {op} x{g}: ok {len(o)} unstable {int(((O.gain_used == g) & (O.status == 'unstable')).sum())} "
              f"max residual {o.max_residual.max():.1e}; rel_change median {o.rel_change.median():.5f} "
              f"max {o.rel_change.max():.4f}; top 10: {', '.join(o.nlargest(10, 'rel_change').cell_type)}", flush=True)
    print(f"[done ] {(time.time()-t0)/60:.0f} min", flush=True)
