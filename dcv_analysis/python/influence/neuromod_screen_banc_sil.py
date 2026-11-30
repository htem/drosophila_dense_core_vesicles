"""Figure 7h on BANC: the DCV-rich cell-type screen, one type at a time.

The FAFB screen (neuromod_screen_final_sil.py) ported to the BANC operator panels (i) and (j) use, under
settings/influence_convention.csv:
  operator  unsigned |W| from neuromod_function_shifts_banc.build(), scaled to rho = pin
  channels  the sensory body parts of (i) and (j) (canon(), >= SENS_MIN neurons each)
  silenced  every sensory neuron outside channel k removed for channel k's solve, baseline re-solved on W_k
  readout   every central_brain_intrinsic neuron
  types     data/derived/dcv_appearance/banc_celltype_rich_current.csv: cell types, connectivity suffix `_[a-z]` pooled
  partners  direct postsynaptic partners of the type, its own neurons excluded
  efferent  efferent neurons (flow == "efferent" in the same annotation) are
            not sources: their axons leave the volume, so their own postsynaptic partners are incomplete. A type
            with no non-efferent neuron gets status 'efferent excluded' and is not solved or drawn; efferents stay
            as targets and as partners of other types
  gain      x gain_top on the partners' inputs, D_g @ W_k (ASB decision D1)
  gate      rho(W_k') < 1 for every channel; one radius on the unsilenced gained operator bounds them all
            (non-negative principal submatrices), so only types failing it are measured per channel; any
            channel >= 1 marks the type 'unstable' (not solved, still listed)
Effect: rel_change = sum_k sum|x'_k - x*_k| / sum_k sum|x*_k| over the readout; sum_abs_pp = sum_k |share'_k -
share*_k| in percentage points, share_k = channel k's fraction of the readout's drive.
Out: data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv (FAFB schema; olf_pp is the antenna channel).
Run: python3 python/influence/neuromod_screen_banc_sil.py   (env: SCREEN_THREADS default 6; SCREEN_OUT, SCREEN_ONLY for trials)

REFRESH after the DCV-rich list moves (SCREEN_REFRESH=1; filter + solve-the-missing; FAFB re-solves in full):
every row is one type's perturbation of a FIXED operator against a FIXED baseline, so no row depends on which
other types are listed. The prior table (SCREEN_PRIOR, default the committed table) is filtered to the current list, only types
it lacks are solved, and log_rel/resid (the one cross-row quantity, a fit over the ok rows) are re-fitted on the
merged table. That exactness rests on the operator being the one the prior rows were solved on, so the run first
RE-SOLVES SCREEN_RECHECK (default 8) kept ok types and stops unless every effect agrees with the prior row
(rel. tol 1e-4); a changed graph, annotation or convention therefore fails loudly instead of mixing vintages.
"""
from __future__ import annotations

from common.fork_safe import fork_pool   # stops on macOS unless BLAS is single-threaded (Accelerate + fork deadlocks)
import os, sys, time
# One BLAS thread, set BEFORE numpy loads: forking after BLAS has started its threads leaves pool workers
# deadlocked on an inherited lock.
for _v in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import spearmanr
import multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as IC
import neuromod_function_shifts_banc as FB
from neuromod_cluster_sensory_effector_flow import canon, SENS_MIN

from common.dcv_paths import REPO
B = REPO + "/"
RICH = B + "data/derived/dcv_appearance/banc_celltype_rich_current.csv"
TABLE = B + "data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv"
OUT = os.environ.get("SCREEN_OUT", TABLE)   # override for a trial
N_PROC = int(os.environ.get("SCREEN_THREADS", "6"))
GATE_ABS = 1.0
pool_ct = lambda s: s.str.replace(r"_[a-z]$", "", regex=True)

cv = pd.read_csv(B + "settings/influence_convention.csv").set_index("key")["value"]
assert cv["basis"] == "unsigned" and str(cv["silenced"]).upper() == "TRUE", cv.to_dict()
PIN, GAIN = float(cv["pin"]), float(cv["gain_top"])

t0 = time.time()
G = FB.build()
mg, idx, N = G["meta"], G["idx"], G["n"]
Wraw = G["Wabs"].tocsr()
W = (Wraw * (PIN / IC.spectral_radius(Wraw, tol=1e-10))).tocsr()
rho0 = IC.spectral_radius(W, tol=1e-10)
assert abs(rho0 - PIN) < 1e-6, rho0

# channels: the sensory body parts of panels (i), (j)
sens = mg[mg.super_class.astype(str).str.startswith("sensory") & mg.body_part_sensory.notna()].copy()
sens["bp"] = sens.body_part_sensory.map(canon)
sc = sens.bp.value_counts(); CH = sorted(sc[sc >= SENS_MIN].index)
is_sens = np.zeros(N, dtype=bool)
is_sens[[idx[f] for f in mg.loc[mg.super_class.astype(str).str.startswith("sensory"), "fid"]]] = True
chan_rows = [np.array([idx[f] for f in sens.loc[sens.bp == c, "fid"]], dtype=int) for c in CH]
S = np.zeros((N, len(CH)))
for j, r in enumerate(chan_rows): S[r, j] = 1.0
Wk = [IC.channel_operator(W, is_sens, r) for r in chan_rows]
ro = np.array([idx[f] for f in mg.loc[mg.super_class.astype(str) == "central_brain_intrinsic", "fid"]], dtype=int)
assert len(CH) >= 10 and len(ro) > 30000, (len(CH), len(ro))
iant = CH.index("antenna") if "antenna" in CH else None

# node labels: pooled cell types
ct = np.full(N, "nan", dtype=object)
ct[[idx[f] for f in mg.fid]] = pool_ct(mg.cell_type.fillna("nan").astype(str)).to_numpy()
# efferent neurons (never sources), node-aligned, from the annotation build() read
assert "flow" in mg.columns, "annotation has no flow column: cannot apply the efferent rule"
is_eff = np.zeros(N, dtype=bool)
is_eff[[idx[f] for f in mg.loc[mg.flow.astype(str) == "efferent", "fid"]]] = True
assert is_eff.sum() > 500, ("too few efferent neurons in the annotation", int(is_eff.sum()))
R = pd.read_csv(RICH)
rich = set(R.loc[R.rich == 1, "cell_type"].astype(str))
TYPES = sorted(t for t in rich if t != "nan" and (ct == t).any())
only = [x for x in os.environ.get("SCREEN_ONLY", "").split(",") if x]   # trial: solve only these
if only: TYPES = [t for t in TYPES if t in set(only)]
REFRESH = os.environ.get("SCREEN_REFRESH", "") == "1"
PRIOR = pd.DataFrame()
if REFRESH:
    PRIOR = pd.read_csv(os.environ.get("SCREEN_PRIOR", TABLE))
    PRIOR = PRIOR.drop(columns=[c for c in ("log_rel", "resid") if c in PRIOR.columns])
    n0 = PRIOR.cell_type.nunique()
    gone = sorted(set(PRIOR.cell_type.astype(str)) - set(TYPES))
    PRIOR = PRIOR[PRIOR.cell_type.astype(str).isin(TYPES)].copy()
    # a type with any efferent neuron has a different source set (efferent neurons are not sources): never carried from the prior
    eff_types = {t for t in TYPES if is_eff[ct == t].any()}
    PRIOR = PRIOR[~PRIOR.cell_type.astype(str).isin(eff_types)].copy()
    ok_kept = sorted(PRIOR.loc[PRIOR.status == "ok", "cell_type"].astype(str))
    n_chk = int(os.environ.get("SCREEN_RECHECK", "8"))
    RECHECK = [ok_kept[i] for i in np.linspace(0, len(ok_kept) - 1, n_chk).astype(int)] if n_chk else []
    NEW = [t for t in TYPES if t not in set(PRIOR.cell_type.astype(str))]
    print(f"[refresh] prior {n0} types: {len(gone)} no longer DCV-rich dropped, {len(eff_types)} with efferent "
          f"neurons re-derived, {len(PRIOR)} kept, "
          f"{len(NEW)} to solve, {len(RECHECK)} re-checked against the prior rows", flush=True)
    TYPES = RECHECK + NEW
print(f"[setup] N={N} nnz={W.nnz} rho0={rho0:.6f} channels={len(CH)} readout={len(ro)} "
      f"types {len(TYPES)} of {len(rich)} DCV-rich in the graph ({time.time()-t0:.0f}s)", flush=True)

Wc = W.tocsc()
def partners(t):  # (the type's own non-efferent nodes, their direct postsynaptic partners excluding the type)
    own = np.flatnonzero(ct == t)
    src = own[~is_eff[own]]                      # an efferent's own outputs are not a partner set
    d1 = np.unique(Wc[:, src].nonzero()[0])
    return src, d1[~np.isin(d1, own)]

xb_full = np.zeros((N, len(CH))); res0 = []
for j in range(len(CH)):
    x, r = IC.solve_channel_iterative(Wk[j], S[:, j]); xb_full[:, j] = x; res0.append(r)
xb = xb_full[ro]
sb = np.abs(xb).sum(0); sb = 100 * sb / sb.sum()
print(f"[base ] {len(CH)} silenced baselines, max residual {max(res0):.1e} ({time.time()-t0:.0f}s)", flush=True)


def one(t):  # screen one type: gate on stability, then rel_change, share shift (pp) and re-ordering
    src, ps = partners(t)
    n_eff = int(is_eff[ct == t].sum())
    row = dict(cell_type=t, n_src=len(src), n_part=len(ps), n_src_efferent_excluded=n_eff, gain_used=GAIN, pin=PIN,
               gain_axis="row")
    if not len(src):
        return dict(row, status="efferent excluded")
    if not len(ps):
        return dict(row, status="no partners")
    Wg = IC.scale_rows(W, ps, GAIN)
    r_full = IC.spectral_radius(Wg, tol=1e-6)
    if r_full >= GATE_ABS:                           # the bound fails: measure each channel
        rk = [IC.spectral_radius(IC.scale_rows(Wk[j], ps, GAIN), tol=1e-6) for j in range(len(CH))]
        if max(rk) >= GATE_ABS:
            return dict(row, status="unstable", rho=float(max(rk)), binding_channel=CH[int(np.argmax(rk))])
        r_full = max(rk)
    X = np.zeros_like(xb); res = []
    for j in range(len(CH)):
        x, r = IC.solve_channel_iterative(IC.scale_rows(Wk[j], ps, GAIN), S[:, j], x0=xb_full[:, j])
        X[:, j] = x[ro]; res.append(r)
    sa = np.abs(X).sum(0); sa = 100 * sa / sa.sum()
    return dict(row, status="ok", rho=float(r_full), max_residual=float(max(res)),
                sum_abs_pp=float(np.abs(sa - sb).sum()),
                rel_change=float(np.abs(X - xb).sum() / np.abs(xb).sum()),
                olf_pp=float(sa[iant] - sb[iant]) if iant is not None else np.nan,
                reorder=float(1 - spearmanr(sb, sa).statistic))


def finish(rows):  # rows -> table with the FAFB schema (plus residual of log rel_change on log n_part); writes OUT
    O = pd.DataFrame(rows)
    O["n_src_efferent_excluded"] = O["n_src_efferent_excluded"].fillna(0).astype(int)   # rows carried from a prior table: 0 by construction (efferent types are re-derived)
    O["is_alln"] = O.cell_type.str.match(r"^(l|v)[0-9]?LN")
    O["critical_gain_abs"] = np.where(O.status == "unstable", np.nan, np.inf)
    O["log_rel"] = np.nan; O["resid"] = np.nan
    m = O.status == "ok"
    if m.sum() > 2:
        y = np.log10(np.maximum(O.loc[m, "rel_change"].values, 1e-6)); x = np.log10(np.maximum(O.loc[m, "n_part"].values, 1))
        b = np.polyfit(x, y, 1); O.loc[m, "log_rel"] = y; O.loc[m, "resid"] = y - np.polyval(b, x)
    O["dataset"] = "banc"; O["channels"] = "sensory body part"; O["n_channels"] = len(CH); O["n_readout"] = len(ro)
    O.to_csv(OUT, index=False)
    return O


if __name__ == "__main__":
    out = []
    pool = fork_pool(N_PROC) if N_PROC > 1 else None
    it = pool.imap_unordered(one, TYPES, chunksize=2) if pool else map(one, TYPES)
    try:
        for k, r in enumerate(it):
            out.append(r)
            if (k + 1) % 100 == 0 and not REFRESH:   # a partial refresh write would overwrite the prior table
                print(f"  solve {k+1}/{len(TYPES)} ({time.time()-t0:.0f}s)", flush=True)
                finish(out)
    finally:
        if pool: pool.close(); pool.join()
    if REFRESH:
        chk = pd.DataFrame([r for r in out if r["cell_type"] in set(RECHECK)]).set_index("cell_type")
        pri = PRIOR.set_index("cell_type").loc[chk.index]
        for c in ("n_src", "n_part", "rel_change", "sum_abs_pp", "reorder", "rho"):
            dev = np.abs(chk[c].astype(float) - pri[c].astype(float)) / np.maximum(np.abs(pri[c].astype(float)), 1e-12)
            print(f"[check] {c}: max rel. deviation {dev.max():.2e} over {len(chk)} re-solved types", flush=True)
            if not (dev <= 1e-4).all():
                sys.exit(f"REFRESH ABORTED: re-solved {c} differs from the prior table (max {dev.max():.2e}) -- the "
                         "operator is not the one the prior rows were solved on; re-run the whole screen instead.")
        out = PRIOR.to_dict("records") + [r for r in out if r["cell_type"] not in set(RECHECK)]
    O = finish(out)
    o = O[O.status == "ok"]
    print(f"[done ] ok {len(o)} unstable {int((O.status == 'unstable').sum())} no partners "
          f"{int((O.status == 'no partners').sum())} efferent excluded {int((O.status == 'efferent excluded').sum())} "
          f"({int(O.n_src_efferent_excluded.fillna(0).sum())} efferent neurons); max residual {o.max_residual.max():.1e}; "
          f"rel_change median {o.rel_change.median():.5f}; top 10: {', '.join(o.nlargest(10, 'rel_change').cell_type)} "
          f"({(time.time()-t0)/60:.0f} min)", flush=True)
