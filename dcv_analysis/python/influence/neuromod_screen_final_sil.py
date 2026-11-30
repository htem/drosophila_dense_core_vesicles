"""Figure 7h: the DCV-rich cell-type screen (FAFB) under the paper-wide convention (settings/influence_convention.csv).

  basis     unsigned |W|
  silenced  every sensory neuron outside channel k removed for that channel's solve; baseline re-solved on W_k
  pin       rho(|W|) = 0.851677 (the signed operator's radius), applied as one scalar: W = (pin / 0.99) |W_0.99|
  gain      the convention's gain_top, x1.3416, as a ROW gain on the partners' inputs (D_g @ W_k; ASB D1)
  gate      rho(W_k') < 1 for every channel, measured BEFORE any solve (Arnoldi, checked against the Perron
            bound); the older relative gate rho <= rho0 + 1e-3 is still recorded (status_relative_gate)
Graph, channels, readout, DCV-rich list and partner rule come from neuromod_screen_unsigned.build().
Efferent rule (an efferent neuron's axon leaves the volume): partners() takes no efferent neuron as a source, so a wholly
efferent type has status 'efferent excluded' (not gated, solved or drawn); n_src_efferent_excluded counts them.
Stability: a gain >= 1 cannot lower a non-negative operator's radius and every channel operator is a
principal submatrix, so types bounded at x1.8, pin 0.99 (handoff/screen_unsigned_rho.csv) are stable on
every channel here (recorded, not re-measured). The rest have all 13 channel radii measured at gain_top and
x1.8; failing channels are bisected for the type's critical gain (binding channel named).
Effect per type: sum_k sum|x'_k - x*_k| / sum_k sum|x*_k| over the central-brain intrinsic readout, by
BiCGSTAB warm-started from the channel baseline (explicit residual returned).
Outputs
  handoff/screen_final_unsigned_sil_rho.csv          measured types, both gates (bounded types too)
  handoff/screen_final_unsigned_sil_baseline_full.npy per-channel baselines (N x 13), the warm start
  data/derived/influence/neuromod_screen_rejections_unsigned_sil.csv     the supplement table: critical gains, binding channel
  data/derived/influence/neuromod_screen_final_unsigned_sil.csv          the main-figure table (gain_used, pin columns)
Run:  python python/influence/neuromod_screen_final_sil.py --rho
      python python/influence/neuromod_screen_final_sil.py --solve [gain ...]      (default: the convention's gain_top)
      SCREEN_REFRESH=1 ... --solve   keeps the prior table's row for every type whose n_src, n_part and gate
      status are unchanged in the new radius record, re-solves the rest, and first RE-SOLVES SCREEN_RECHECK
      (default 8) kept ok types, stopping unless each matches its prior row (rel. tol 1e-4). Exact for the same
      reason as the BANC screen's refresh: each row perturbs a fixed operator against a fixed baseline.
"""
from __future__ import annotations

from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import sys, os, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import eigs
from scipy.stats import spearmanr
import multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as IC
from neuromod_screen_unsigned import build, partners, efferent_excluded, B

CONVENTION = B + "settings/influence_convention.csv"
RHO_UNSIGNED_FULL = B + "handoff/screen_unsigned_rho.csv"        # pin 0.99 full-operator radii at x1.8
RHO_SIL_099 = B + "handoff/screen_rho_unsigned_sil.csv"          # pin 0.99 per-channel radii, relative gate
OUT_RHO = B + "handoff/screen_final_unsigned_sil_rho.csv"
OUT_BASE = B + "handoff/screen_final_unsigned_sil_baseline_full.npy"
OUT_REJ = B + "data/derived/influence/neuromod_screen_rejections_unsigned_sil.csv"
OUT_MAIN = B + "data/derived/influence/neuromod_screen_final_unsigned_sil.csv"
GAIN_PROBE = 1.8
N_PROC = int(os.environ.get("SCREEN_THREADS", "8"))
GATE_ABS = 1.0


def convention():  # (pin, gain_top, gain ladder) from settings/influence_convention.csv; asserts unsigned + silenced
    cv = pd.read_csv(CONVENTION).set_index("key")["value"]
    assert cv["basis"] == "unsigned" and str(cv["silenced"]).upper() == "TRUE", cv.to_dict()
    pin = float(cv["pin"]); gain_top = float(cv["gain_top"])
    ladder = [float(x) for x in str(cv["gain_ladder"]).split(";")]
    return pin, gain_top, ladder


if __name__ == "__main__":
    args = sys.argv[1:]
    mode = "--rho" if "--rho" in args else "--solve"
    pin, gain_top, ladder = convention()
    t0 = time.time()
    G = build()
    N, ro, CH, CHC, S, ct = G["N"], G["ro"], G["CH"], G["CHC"], G["S"], G["ct"]
    W = (G["Wu"] * (pin / 0.99)).tocsr()                     # THE CONVENTION'S OPERATOR
    rs = np.asarray(W.sum(1)).ravel()
    assert abs(rs.max() - pin) < 1e-9 and (abs(rs[rs > 0] - pin) < 1e-9).all()
    is_sens = G["is_sens"]
    chan_rows = [np.flatnonzero(S[:, j] > 0) for j in range(len(CH))]
    Wk = [IC.channel_operator(W, is_sens, r) for r in chan_rows]
    rho0 = IC.spectral_radius(W, tol=1e-9)
    rho0_k = [IC.spectral_radius(Wk[j], tol=1e-9) for j in range(len(CH))]
    assert abs(rho0 - pin) < 1e-6 and all(abs(r - pin) < 1e-6 for r in rho0_k), (rho0, rho0_k)
    lam, V = eigs(W, k=1, which="LM", maxiter=6000, tol=1e-10); v0 = np.abs(V[:, 0].real)
    print(f"[setup] pin={pin} gain_top={gain_top} N={N} nnz(W)={W.nnz} channels={len(CH)} "
          f"rho0={rho0:.6f} rho0_k all pin ({time.time()-t0:.0f}s)", flush=True)

    def chan_gained(j, ps, g):
        # ROW gain on the partners' INPUTS (D_g @ W_k; ASB decision D1). Radii are identical under a row
        # or column gain (D W ~ W D), so the Perron-bound inheritance and the rescale check against the
        # older column-gain pin-0.99 radii still hold; the solved states differ.
        return IC.scale_rows(Wk[j], ps, g)

    def rho_k(j, ps, g):  # radius of gained channel operator j, checked against the Perron bound
        A = chan_gained(j, ps, g)
        r = IC.spectral_radius(A, v0=v0, tol=1e-6)
        assert r <= IC.perron_bound(A) + 1e-6, (j, r)
        return r

    full = pd.read_csv(RHO_UNSIGNED_FULL).set_index("cell_type")
    sil99 = pd.read_csv(RHO_SIL_099).set_index("cell_type")
    assert set(G["TYPES"]) == set(full.index) == set(sil99.index)
    bounded = {t: bool(full.loc[t, "stable_x1.8"]) for t in G["TYPES"]}
    scale = pin / 0.99

    # ------------------------------------------------------------------ rho phase ----------
    if mode == "--rho":
        def one(t):
            src, ps = partners(G, t)
            row = dict(cell_type=t, n_src=len(src), n_part=len(ps), n_src_efferent_excluded=efferent_excluded(G, t), pin=pin)
            if not len(src):
                row["status"] = "efferent excluded"; return row
            if not len(ps):
                row["status"] = "no partners"; return row
            if bounded[t]:
                r18 = float(full.loc[t, "rho_full_eigs_x1.8"]) * scale
                row.update(rho_source="bound: full-operator eigs at pin 0.99, rescaled (Perron monotone)",
                           rho_max_gain_top=r18, rho_max_x18=r18, status="ok", status_relative_gate="ok",
                           critical_gain_abs=np.inf, critical_gain_rel=np.inf, binding_channel="")
                return row
            r_top = np.array([rho_k(j, ps, gain_top) for j in range(len(CH))])
            r_18 = np.array([rho_k(j, ps, GAIN_PROBE) for j in range(len(CH))])
            row.update({f"rho_top_{c}": float(r) for c, r in zip(CH, r_top)})
            row.update({f"rho_x1.8_{c}": float(r) for c, r in zip(CH, r_18)})
            row.update(rho_source="measured per channel", rho_max_gain_top=float(r_top.max()),
                       rho_max_x18=float(r_18.max()), binding_channel=CH[int(r_18.argmax())])
            row["status"] = "ok" if r_top.max() < GATE_ABS else "unstable"
            row["status_relative_gate"] = "ok" if r_top.max() <= rho0 + IC.RHO_TOL * scale else "unstable"
            row["critical_gain_rel"] = float(sil99.loc[t, "critical_gain"])
            # the pin-0.99 pass measured these same channels at x1.8: the rescaled radii must agree
            chk = np.array([float(sil99.loc[t, f"rho_x1.8_{c}"]) for c in CH]) * scale
            row["rescale_check_maxabs"] = float(np.abs(chk - r_18).max())
            failing = [j for j in range(len(CH)) if r_18[j] >= GATE_ABS]
            if not failing:
                row["critical_gain_abs"] = np.inf
            else:
                lo, hi = 1.0, GAIN_PROBE
                for _ in range(12):
                    mid = float(np.sqrt(lo * hi)); still = []
                    for j in failing:
                        if rho_k(j, ps, mid) >= GATE_ABS: still.append(j)
                    if still: hi = mid; failing = still
                    else: lo = mid
                row["critical_gain_abs"] = lo
            return row

        TY = list(G["TYPES"]); out = []
        with fork_pool(N_PROC) as pool:
            for k, r in enumerate(pool.imap(one, TY, chunksize=4)):
                out.append(r)
                if (k + 1) % 200 == 0:
                    print(f"  rho {k+1}/{len(TY)} ({time.time()-t0:.0f}s)", flush=True)
        D = pd.DataFrame(out); D.to_csv(OUT_RHO, index=False)
        m = D[D.rho_source == "measured per channel"]
        print(f"[rho  ] measured {len(m)} types; at x{gain_top}: stable {int((D.status == 'ok').sum())} "
              f"rejected {int((D.status == 'unstable').sum())} no partners {int((D.status == 'no partners').sum())} "
              f"efferent excluded {int((D.status == 'efferent excluded').sum())} "
              f"({int(D.n_src_efferent_excluded.sum())} neurons); "
              f"relative-gate would reject {int((D.status_relative_gate == 'unstable').sum())}; "
              f"rejected at x1.8: {int((m['rho_max_x18'] >= GATE_ABS).sum())}; "
              f"rescale check max |diff| {m.rescale_check_maxabs.max():.2e} ({time.time()-t0:.0f}s)", flush=True)
        m = m.copy(); m["is_alln"] = m.cell_type.str.match(r"^(l|v)[0-9]?LN")
        m["rejected_x18"] = m["rho_max_x18"] >= GATE_ABS
        m["rejected_gain_top"] = m.status == "unstable"
        m["gain_top"] = gain_top
        cols = ["cell_type", "n_src", "n_part", "is_alln", "pin", "gain_top", "rho_max_gain_top", "rho_max_x18",
                "rejected_gain_top", "rejected_x18", "critical_gain_abs", "critical_gain_rel", "binding_channel",
                "status_relative_gate", "rescale_check_maxabs"]
        m.sort_values("critical_gain_abs")[cols].to_csv(OUT_REJ, index=False)
        print("  rejected at x1.8 under the convention gate:",
              ", ".join(f"{r.cell_type} ({r['rho_max_x18']:.3f}, g*={r.critical_gain_abs:.3f})"
                        for _, r in m[m["rejected_x18"]].sort_values("critical_gain_abs").iterrows()), flush=True)
        sys.exit(0)

    # ------------------------------------------------------------------ solve phase --------
    D = pd.read_csv(OUT_RHO)
    rest = [a for a in args if a != "--solve"]
    gains = [float(x) for x in rest] if rest else [gain_top]
    print(f"[solve] gains {gains}", flush=True)
    if os.path.exists(OUT_BASE):
        xb_full = np.load(OUT_BASE)
    else:
        xb_full = np.zeros((N, len(CH))); res0 = []
        for j in range(len(CH)):
            x, r = IC.solve_channel_iterative(Wk[j], S[:, j]); xb_full[:, j] = x; res0.append(r)
        np.save(OUT_BASE, xb_full)
        print(f"[solve] baselines on 13 channel operators, max residual {max(res0):.1e} ({time.time()-t0:.0f}s)", flush=True)
    xb = xb_full[ro]
    sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum()
    iolf = CHC.index("olfactory_receptor_neuron")
    stat = dict(zip(D.cell_type, D.status)); npart = dict(zip(D.cell_type, D.n_part)); nsrc = dict(zip(D.cell_type, D.n_src))
    neff = dict(zip(D.cell_type, D.n_src_efferent_excluded))
    cga = dict(zip(D.cell_type, D.critical_gain_abs)); rmax_top = dict(zip(D.cell_type, D.rho_max_gain_top))

    def one_solve(a):
        t, g = a
        base = dict(cell_type=t, n_src=nsrc[t], n_part=npart[t], n_src_efferent_excluded=int(neff[t]), gain_used=g,
                    pin=pin, gain_axis="row")
        if stat[t] == "efferent excluded":
            return dict(base, status="efferent excluded")
        if stat[t] == "no partners":
            return dict(base, status="no partners")
        src, ps = partners(G, t)
        if g <= gain_top:
            if stat[t] != "ok":
                return dict(base, status="unstable", rho=rmax_top[t])
            rmax = rmax_top[t] if abs(g - gain_top) < 1e-9 else np.nan
        else:
            if not (cga[t] > g):                 # gated by the critical gain under the convention gate
                return dict(base, status="unstable", rho=np.nan)
            rmax = np.nan
        X = np.zeros_like(xb); res = []
        for j in range(len(CH)):
            x, r = IC.solve_channel_iterative(chan_gained(j, ps, g), S[:, j], x0=xb_full[:, j])
            X[:, j] = x[ro]; res.append(r)
        sa = np.abs(X).sum(0); sa = 100 * sa / sa.sum()
        return dict(base, status="ok", rho=rmax, max_residual=float(max(res)),
                    sum_abs_pp=float(np.abs(sa - sb).sum()),
                    rel_change=float(np.abs(X - xb).sum() / np.abs(xb).sum()),
                    olf_pp=float(sa[iolf] - sb[iolf]),
                    reorder=float(1 - spearmanr(sb, sa).statistic))

    TY = list(G["TYPES"]); jobs = [(t, g) for g in gains for t in TY]; out = []
    prev = pd.read_csv(OUT_MAIN) if os.path.exists(OUT_MAIN) else pd.DataFrame()
    REFRESH = os.environ.get("SCREEN_REFRESH", "") == "1"
    RECHECK, PRIOR = [], pd.DataFrame()
    if REFRESH:
        # carry a prior row only when nothing that defines it moved: same gain, n_src, n_part and gate status
        PRIOR = prev[prev.gain_used.isin(gains)].copy()
        key = PRIOR.cell_type.map(nsrc).eq(PRIOR.n_src) & PRIOR.cell_type.map(npart).eq(PRIOR.n_part) \
            & PRIOR.cell_type.map(stat).eq(PRIOR.status) & PRIOR.cell_type.isin(TY)
        moved = sorted(set(PRIOR.cell_type[~key]))
        PRIOR = PRIOR[key].drop(columns=[c for c in ("log_rel", "resid") if c in PRIOR.columns])
        okk = sorted(PRIOR.loc[PRIOR.status == "ok", "cell_type"].astype(str))
        n_chk = int(os.environ.get("SCREEN_RECHECK", "8"))
        RECHECK = [okk[i] for i in np.linspace(0, len(okk) - 1, n_chk).astype(int)] if n_chk else []
        have = set(zip(PRIOR.cell_type, PRIOR.gain_used))
        jobs = [(t, g) for (t, g) in jobs if (t, g) not in have or t in set(RECHECK)]
        print(f"[refresh] prior rows kept {len(PRIOR)}; re-derived {len(moved)} types whose n_src/n_part/status moved "
              f"({', '.join(moved[:40])}); {len(RECHECK)} re-checked; {len(jobs)} jobs", flush=True)
    if len(prev): prev = prev[~prev.gain_used.isin(gains)]

    def finish(rows):
        O = pd.concat([prev, pd.DataFrame(rows)], ignore_index=True)
        O["n_src_efferent_excluded"] = O.cell_type.map(neff).fillna(0).astype(int)
        O["is_alln"] = O.cell_type.str.match(r"^(l|v)[0-9]?LN")
        O["critical_gain_abs"] = O.cell_type.map(cga)
        # size-residualised effect per gain (log-log on partner count, floor 1e-6), as the signed screen did
        O["log_rel"] = np.nan; O["resid"] = np.nan
        for g in O.gain_used.unique():
            m = (O.gain_used == g) & (O.status == "ok")
            y = np.log10(np.maximum(O.loc[m, "rel_change"].values, 1e-6)); x = np.log10(np.maximum(O.loc[m, "n_part"].values, 1))
            b = np.polyfit(x, y, 1)
            O.loc[m, "log_rel"] = y; O.loc[m, "resid"] = y - np.polyval(b, x)
        O.to_csv(OUT_MAIN, index=False)
        return O

    with fork_pool(N_PROC) as pool:
        for k, r in enumerate(pool.imap(one_solve, jobs, chunksize=1)):
            out.append(r)
            if (k + 1) % 50 == 0 and not REFRESH:     # a partial refresh write would drop the carried rows
                print(f"  solve {k+1}/{len(jobs)} ({time.time()-t0:.0f}s)", flush=True)
                finish(out)
    if REFRESH:
        chk = pd.DataFrame([r for r in out if r["cell_type"] in set(RECHECK)]).set_index(["cell_type", "gain_used"])
        pri = PRIOR.set_index(["cell_type", "gain_used"]).loc[chk.index]
        for c in ("n_src", "n_part", "rel_change", "sum_abs_pp", "reorder"):
            dev = np.abs(chk[c].astype(float) - pri[c].astype(float)) / np.maximum(np.abs(pri[c].astype(float)), 1e-12)
            print(f"[check] {c}: max rel. deviation {dev.max():.2e} over {len(chk)} re-solved types", flush=True)
            if not (dev <= 1e-4).all():
                sys.exit(f"REFRESH ABORTED: re-solved {c} differs from the prior table (max {dev.max():.2e}); "
                         "re-run the whole screen instead.")
        out = [r for r in PRIOR.to_dict("records")] + [r for r in out if r["cell_type"] not in set(RECHECK)]
    O = finish(out)
    print(f"[done ] efferent excluded {int((O.status == 'efferent excluded').sum())} types "
          f"({int(O.n_src_efferent_excluded.fillna(0).sum())} neurons)", flush=True)
    for g in gains:
        o = O[(O.gain_used == g) & (O.status == "ok")]
        print(f"[done ] unsigned silenced pin {pin} x{g}: ok {len(o)} unstable {int(((O.gain_used == g) & (O.status == 'unstable')).sum())} "
              f"max residual {o.max_residual.max():.1e}; rel_change median {o.rel_change.median():.5f} "
              f"max {o.rel_change.max():.4f}; top 10: {', '.join(o.nlargest(10, 'rel_change').cell_type)}", flush=True)
    print(f"[done ] {(time.time()-t0)/60:.0f} min", flush=True)
