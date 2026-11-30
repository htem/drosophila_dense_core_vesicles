"""Figure S15 sensitivity sweep, screen arm (Figure 7h): how much the DCV-rich cell-type ranking depends
on the pin and the gain.

Everything except PIN and GAIN is imported from the production screen (neuromod_screen_unsigned.build /
partners, influence_common's silencing and row gain), not re-typed. Statistic: sum_abs_pp, summed |change|
in the 13 modality shares of the readout's drive (panel h draws sum_abs_pp / 2). No matched null (not wanted).
Grid: pin {0.75, 0.851677, 0.95, 0.99} x gain {1.1583, 1.3416, 1.5540} (1.1583^k); the main setting is read
from data/derived/influence/neuromod_screen_final_unsigned_sil.csv, not re-solved.
Stability before any solve: radii scale linearly with the pin. Types BOUNDED in the production radius record
(rho <= 0.991 at x1.8, pin 0.99) are stable everywhere on the grid (principal submatrices, Perron
monotonicity). For MEASURED types all 13 channel radii are measured at the main pin per gain and scaled;
max >= 1 is written status=unstable, not solved. A residual above 1e-6 is flagged status=residual.

Efferent rule (an efferent neuron's axon leaves the volume, so its own partners are incomplete): partners() takes no
efferent neuron as a source, so a wholly
efferent type is 'efferent excluded' at every setting (read from the production radius record). --merge applies the
same status to any per-pin row solved before the rule: exact, because every such type is wholly efferent (asserted)
and each row perturbs a fixed operator, so no other row depends on it.

Run:  python python/influence/neuromod_sensitivity_screen.py --rho
      python python/influence/neuromod_sensitivity_screen.py --solve PIN       (one pin, every gain; one pin per call)
      python python/influence/neuromod_sensitivity_screen.py --merge
Outputs:  handoff/fig6_sens_screen_rho.csv                (measured types x 3 gains, max channel radius at the main pin)
          handoff/fig6_sens_screen_pin<PIN>.csv           (per-pin solves)
          data/derived/influence/neuromod_sensitivity_screen_unsigned_sil.csv (merged grid incl. the production main setting)
"""
from __future__ import annotations
from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import sys, os, time
import numpy as np, pandas as pd
import multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as IC
from neuromod_screen_unsigned import build, partners, B

PIN_MAIN = 0.851677
GAIN_MAIN = 1.3416
PINS = [0.75, PIN_MAIN, 0.95, 0.99]
GAINS = [1.1583, GAIN_MAIN, 1.5540]
GATE = 1.0
RHO_REC = B + "handoff/screen_final_unsigned_sil_rho.csv"
MAIN_TABLE = B + "data/derived/influence/neuromod_screen_final_unsigned_sil.csv"
BASE_MAIN = B + "handoff/screen_final_unsigned_sil_baseline_full.npy"
OUT_RHO = B + "handoff/fig6_sens_screen_rho.csv"
OUT_PIN = B + "handoff/fig6_sens_screen_pin{:.4f}.csv"
OUT = B + "data/derived/influence/neuromod_sensitivity_screen_unsigned_sil.csv"
N_PROC = int(os.environ.get("SCREEN_THREADS", "8"))

STATE = {}


def setup(pin):  # build the production graph, scale to `pin`, and cache channel operators in STATE
    cv = pd.read_csv(B + "settings/influence_convention.csv").set_index("key")["value"]
    assert cv["basis"] == "unsigned" and abs(float(cv["pin"]) - PIN_MAIN) < 1e-9 and abs(float(cv["gain_top"]) - GAIN_MAIN) < 1e-9
    G = build()
    W = (G["Wu"] * (pin / 0.99)).tocsr()
    rs = np.asarray(W.sum(1)).ravel()
    assert abs(rs.max() - pin) < 1e-9 and (abs(rs[rs > 0] - pin) < 1e-9).all()
    S = G["S"]; CH = G["CH"]
    chan_rows = [np.flatnonzero(S[:, j] > 0) for j in range(len(CH))]
    Wk = [IC.channel_operator(W, G["is_sens"], r) for r in chan_rows]
    STATE.update(G=G, W=W, Wk=Wk, S=S, CH=CH, ro=G["ro"], pin=pin)


def rho_one(a):  # (type, gain) -> max channel-operator radius at the main pin (checked against Perron bound)
    t, g = a
    G, Wk = STATE["G"], STATE["Wk"]
    _, ps = partners(G, t)
    r = []
    for j in range(len(Wk)):
        A = IC.scale_rows(Wk[j], ps, g)
        rj = IC.spectral_radius(A, v0=STATE["v0"], tol=1e-7)
        assert rj <= IC.perron_bound(A) + 1e-6, (t, g, j, rj)
        r.append(rj)
    return dict(cell_type=t, gain=g, rho_max_main_pin=float(max(r)), binding_channel=STATE["CH"][int(np.argmax(r))])


def solve_one(a):  # (type, gain) -> shift in modality shares and rel_change at the pin set up in STATE
    t, g = a
    G, Wk, S, ro, xb_full = STATE["G"], STATE["Wk"], STATE["S"], STATE["ro"], STATE["xb_full"]
    _, ps = partners(G, t)
    X = np.zeros((len(ro), len(Wk))); res = []
    for j in range(len(Wk)):
        x, r = IC.solve_channel_iterative(IC.scale_rows(Wk[j], ps, g), S[:, j], x0=xb_full[:, j])
        X[:, j] = x[ro]; res.append(r)
    xb = xb_full[ro]
    sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum()
    sa = np.abs(X).sum(0); sa = 100 * sa / sa.sum()
    return dict(cell_type=t, gain_used=g, status="ok", max_residual=float(max(res)),
                sum_abs_pp=float(np.abs(sa - sb).sum()), rel_change=float(np.abs(X - xb).sum() / np.abs(xb).sum()))


if __name__ == "__main__":
    args = sys.argv[1:]; t0 = time.time()
    rec = pd.read_csv(RHO_REC)
    measured = rec.loc[rec.rho_source == "measured per channel", "cell_type"].tolist()
    assert "n_src_efferent_excluded" in rec.columns, "radius record predates the efferent rule: re-run neuromod_screen_final_sil.py --rho"
    effx = set(rec.loc[rec.status == "efferent excluded", "cell_type"])
    assert (rec.loc[rec.status == "efferent excluded", "n_src"] == 0).all(), "a partly efferent type: per-pin rows are not exact"
    print(f"[efferent] {len(effx)} wholly efferent types excluded ({int(rec.n_src_efferent_excluded.sum())} neurons)", flush=True)
    if "--rho" in args:
        setup(PIN_MAIN)
        from scipy.sparse.linalg import eigs
        lam, V = eigs(STATE["W"], k=1, which="LM", maxiter=6000, tol=1e-10); STATE["v0"] = np.abs(V[:, 0].real)
        jobs = [(t, g) for g in GAINS for t in measured]
        with fork_pool(N_PROC) as pool:
            out = pool.map(rho_one, jobs, chunksize=1)
        R = pd.DataFrame(out)
        # cross-check the production record at the main gain
        chk = R[R.gain == GAIN_MAIN].merge(rec[["cell_type", "rho_max_gain_top"]], on="cell_type")
        R.attrs["check"] = float((chk.rho_max_main_pin - chk.rho_max_gain_top).abs().max())
        R.to_csv(OUT_RHO, index=False)
        print(f"[rho] {len(measured)} measured types x {len(GAINS)} gains; max |diff| vs production record at x{GAIN_MAIN}: "
              f"{R.attrs['check']:.2e} ({time.time()-t0:.0f}s)", flush=True)
        sys.exit(0)

    if "--solve" in args:
        pin = float(args[args.index("--solve") + 1])
        setup(pin)
        R = pd.read_csv(OUT_RHO)
        rmax = {(r.cell_type, round(r.gain, 4)): r.rho_max_main_pin * pin / PIN_MAIN for r in R.itertuples()}
        TY = list(STATE["G"]["TYPES"]); nopart = set(rec.loc[rec.status == "no partners", "cell_type"])
        # A type missing from the radius record would get NaN from rmax.get() and be treated as bounded
        # (stable) without a check. If build()'s DCV-rich list changes, re-run the radius chain first:
        # neuromod_screen_unsigned.py --rho, neuromod_screen_sil.py, neuromod_screen_final_sil.py --rho, then --rho here.
        assert set(TY) == set(rec.cell_type), ("type list and radius record differ", len(set(TY) ^ set(rec.cell_type)))
        # baselines on the 13 channel operators at this pin (cold for a new pin; the production file at the main pin)
        if abs(pin - PIN_MAIN) < 1e-9:
            xb_full = np.load(BASE_MAIN)
        else:
            xb_full = np.zeros((STATE["G"]["N"], len(STATE["CH"]))); r0 = []
            for j in range(len(STATE["CH"])):
                x, r = IC.solve_channel_iterative(STATE["Wk"][j], STATE["S"][:, j]); xb_full[:, j] = x; r0.append(r)
            assert max(r0) < 1e-6, r0
            print(f"[base] pin {pin}: 13 baselines, max residual {max(r0):.1e} ({time.time()-t0:.0f}s)", flush=True)
        STATE["xb_full"] = xb_full
        gains = [g for g in GAINS if not (abs(pin - PIN_MAIN) < 1e-9 and abs(g - GAIN_MAIN) < 1e-9)]
        rows, jobs = [], []
        for g in gains:
            for t in TY:
                base = dict(cell_type=t, pin=pin, gain_used=g)
                if t in effx:
                    rows.append(dict(base, status="efferent excluded")); continue
                if t in nopart:
                    rows.append(dict(base, status="no partners")); continue
                rk = rmax.get((t, round(g, 4)), np.nan)          # NaN = bounded type, stable by the Perron bound
                if np.isfinite(rk) and rk >= GATE:
                    rows.append(dict(base, status="unstable", rho_max=rk)); continue
                jobs.append((t, g))
        with fork_pool(N_PROC) as pool:
            for k, r in enumerate(pool.imap(solve_one, jobs, chunksize=2)):
                rk = rmax.get((r["cell_type"], round(r["gain_used"], 4)), np.nan)
                rows.append(dict(r, pin=pin, rho_max=rk))
                if (k + 1) % 200 == 0:
                    print(f"  pin {pin}: {k+1}/{len(jobs)} ({time.time()-t0:.0f}s)", flush=True)
        D = pd.DataFrame(rows)
        D.loc[(D.status == "ok") & (D.max_residual > 1e-6), "status"] = "residual"
        D.to_csv(OUT_PIN.format(pin), index=False)
        print(f"[done] pin {pin}: " + "; ".join(f"x{g}: ok {int(((D.gain_used == g) & (D.status == 'ok')).sum())} "
              f"unstable {int(((D.gain_used == g) & (D.status == 'unstable')).sum())}" for g in gains)
              + f"; max residual {D.max_residual.max():.1e} ({(time.time()-t0)/60:.1f} min)", flush=True)
        sys.exit(0)

    if "--merge" in args:
        M = pd.read_csv(MAIN_TABLE)
        M = M[["cell_type", "pin", "gain_used", "status", "rho", "max_residual", "sum_abs_pp", "rel_change"]].rename(columns={"rho": "rho_max"})
        parts = [M.assign(source="production table")]
        for p in PINS:
            f = OUT_PIN.format(p)
            assert os.path.exists(f), f
            parts.append(pd.read_csv(f).assign(source="sensitivity sweep"))
        D = pd.concat(parts, ignore_index=True)
        stale = D.cell_type.isin(effx) & (D.status != "efferent excluded")
        print(f"[efferent] {int(stale.sum())} per-pin rows of {D.loc[stale, 'cell_type'].nunique()} efferent types solved "
              "before the rule -> status 'efferent excluded', effects cleared", flush=True)
        D.loc[stale, "status"] = "efferent excluded"
        D.loc[stale, ["rho_max", "max_residual", "sum_abs_pp", "rel_change"]] = np.nan
        D["n_part"] = D.cell_type.map(dict(zip(rec.cell_type, rec.n_part)))
        D["is_alln"] = D.cell_type.str.match(r"^(l|v)[0-9]?LN")
        D["realloc_pct"] = D.sum_abs_pp / 2
        assert not D.duplicated(["cell_type", "pin", "gain_used"]).any()
        assert len(D) == len(rec) * len(PINS) * len(GAINS), len(D)
        D.to_csv(OUT, index=False)
        print(D.groupby(["pin", "gain_used"]).status.value_counts().unstack(fill_value=0).to_string())
