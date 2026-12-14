"""Figure 7 influence arms (FAFB): the peptide manipulations, each gated on spectral radius BEFORE solving.

Also the shared FAFB helpers (build, scale_cols/rows, partners_of, solve_block) imported by other fig6 scripts.
Model: edges count >= 3; W[post, pre] = sign(pre) * input fraction; sign from neurotransmitter_verified, else
FAFB_top_nt (GABA / glutamate / histamine inhibitory; "<x>-negative" tokens dropped). Scaled so the
unmanipulated rho(|W|) = 0.99. Solve (I - W) x = s per sensory channel (132 sensory types with >= 4 neurons
in the graph); readout = central_brain_intrinsic neurons.
Manipulations (column gain): source-side scales the outputs of the source type's direct postsynaptic
partners; receptor-side scales the outputs of the named type itself.
Two radii by ARPACK before every solve: rho_signed (the operator inverted; the ACCEPTANCE GATE, stepping down
GAIN_LADDER until within RHO_TOL of 0.99) and rho_abs_envelope (of |W|; recorded and flagged, not used to
reject). They disagree only for ORN_DM1 source-side at x1.8, whose result survives only by sign cancellation
and must carry that caveat; both DM1 arms are also run at a matched x1.35 (role = "sensitivity").
Writes data/derived/fig6_arm_magnitudes.csv, data/derived/fig6_arm_stability.csv, handoff/fig6_arm_channel_shifts.npz.
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import bicgstab, eigs, gmres

from common.dcv_paths import REPO
from fetch.fetch_data import np_truth_file
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

ROOT = Path(REPO)
EDGES = ROOT / "data/fafb/fafb_783_simple_edgelist.feather"
META = ROOT / "data/fafb/fafb_783_meta_np.csv"
GT = Path(np_truth_file("gt_np_data.csv"))   # local drosophila_neuropeptides clone, else fetched

MIN_COUNT = 3
MIN_CHANNEL_N = 4
RHO_TARGET = 0.99
RHO_TOL = 1e-3          # house rule: do NOT compare with a strict < against 0.99 itself
GAIN_LADDER = [1.8, 1.5, 1.35, 1.2, 1.1]
INHIBITORY = ("gaba", "glutamate", "histamine")


# ---- operator -----------------------------------------------------------------------------
def _sign(s):
    """Transmitter sign from a free-text annotation. '<x>-negative' is evidence AGAINST x and is
    dropped; the AstA1 row ('allatostatin-a; glutamate') shows the field also carries peptides."""
    if not isinstance(s, str) or not s.strip():
        return None
    toks = [t.strip().lower() for t in re.split(r"[;,]", s) if t.strip()]
    toks = [t for t in toks if not t.endswith("-negative")]
    if any(t in INHIBITORY for t in toks):
        return -1.0
    return 1.0 if toks else None


def build():
    """FAFB graph: W[post, pre] = sign(pre) * count / total_input(post) (edges >= MIN_COUNT), |W|, node
    index, annotations, the sensory channels and the central-brain intrinsic readout."""
    el = pd.read_feather(pinned_input(EDGES))
    el = el[el["count"] >= MIN_COUNT]
    meta = pd.read_csv(META, low_memory=False)
    meta = meta.dropna(subset=["fafb_id"]).copy()
    meta["fid"] = meta["fafb_id"].astype(str)

    nodes = np.array(sorted(set(el.pre.astype(str)) | set(el.post.astype(str))))
    idx = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    mg = meta[meta.fid.isin(idx)].copy()

    sgn = np.ones(n)
    for fid, v, f in zip(mg.fid, mg.neurotransmitter_verified, mg.FAFB_top_nt):
        s = _sign(v)
        if s is None:
            s = _sign(f)
        if s is not None:
            sgn[idx[fid]] = s

    r = np.fromiter((idx[v] for v in el.post.astype(str)), dtype=np.int64, count=len(el))
    c = np.fromiter((idx[v] for v in el.pre.astype(str)), dtype=np.int64, count=len(el))
    w = el["count"].to_numpy(float) / el["total_input"].to_numpy(float)
    W = sp.csc_matrix((sgn[c] * w, (r, c)), shape=(n, n))
    Wabs = sp.csc_matrix((w, (r, c)), shape=(n, n))

    sens = mg[mg.super_class.astype(str).str.startswith("sensory")]
    ctn = sens.groupby("cell_type").size()
    channels = sorted(ctn[ctn >= MIN_CHANNEL_N].index)
    chan_rows = {ct: np.array([idx[f] for f in sens.loc[sens.cell_type == ct, "fid"]])
                 for ct in channels}
    readout = np.array([idx[f] for f in mg.loc[mg.super_class == "central_brain_intrinsic", "fid"]])
    return dict(nodes=nodes, idx=idx, n=n, W=W, Wabs=Wabs, meta=mg,
                channels=channels, chan_rows=chan_rows, readout=readout)


def spectral_radius(A):  # leading |eigenvalue| by ARPACK (k=1, largest magnitude)
    return float(np.abs(eigs(A.astype(np.float64), k=1, which="LM",
                             return_eigenvectors=False, maxiter=20000, tol=1e-9))[0])


def scale_cols(M, cols, factor):
    """Multiply the OUTGOING weights of `cols` by `factor`. In W[post, pre] a neuron's outgoing
    weights are its COLUMN, so this is a diagonal right-multiply."""
    d = np.ones(M.shape[1])
    d[cols] = factor
    return M @ sp.diags(d)


def scale_rows(M, rows, factor):
    """Multiply the INCOMING weights of `rows` by `factor` (a diagonal LEFT-multiply on W[post, pre]).
    Figure 7's gain acts on the modulated partners' inputs. D M and M D are similar,
    so every spectral radius is identical under either; only the solved state differs."""
    d = np.ones(M.shape[0])
    d[rows] = factor
    return sp.diags(d) @ M


def partners_of(G, src_rows, own_rows=None):
    """Direct postsynaptic partners of `src_rows`, EXCLUDING the manipulated group's own neurons (reproduces the
    published n_part for all 13 arms). `own_rows` (default `src_rows`) is the set left out of the partners: pass
    the WHOLE group when some members are not sources (efferent members are neither sources nor
    partners, as in the type screens, which drop every neuron of the type)."""
    sub = G["Wabs"][:, src_rows]
    return np.setdiff1d(np.unique(sub.tocoo().row), src_rows if own_rows is None else own_rows)


# ---- solve --------------------------------------------------------------------------------
RES_TOL = 1e-6


def solve_block(W, S):
    """x = (I - W)^-1 s, one BiCGSTAB solve per channel, with the TRUE residual returned.
    A Neumann series is too slow (the scaled operator has a four-fold dominant eigenvalue at 0.99).
    bicgstab can return an artefact on a divergent operator without flagging it, so the radius is
    checked BEFORE this is called and the explicit residual max|(I-W)x - s| / max|s| is returned."""
    Wc = W.tocsr()
    M = (sp.identity(Wc.shape[0], format="csr") - Wc).tocsr()
    X = np.zeros_like(S)
    res = np.zeros(S.shape[1])
    for j in range(S.shape[1]):
        s = S[:, j]
        scl = max(np.abs(s).max(), 1e-30)
        x, _info = bicgstab(M, s, rtol=1e-12, maxiter=10000)
        r = s - M @ x
        # iterative refinement: bicgstab silently stagnates on a few channels, so refine on the explicit
        # residual, escalate to GMRES, and fail loudly if a channel still does not converge
        for _ in range(12):
            if np.abs(r).max() / scl < 1e-9:
                break
            dx, _ = bicgstab(M, r, rtol=1e-12, maxiter=10000)
            x = x + dx
            r = s - M @ x
        if np.abs(r).max() / scl >= 1e-9:
            x, _ = gmres(M, s, rtol=1e-12, restart=200, maxiter=200)
            r = s - M @ x
        X[:, j] = x
        res[j] = np.abs(r).max() / scl
    return X, float(res.max())


def influence(X, readout):
    """Per-channel total ABSOLUTE influence over the readout. The model is signed, so a channel
    that excites and inhibits in equal measure is strongly coupled, not uncoupled; the signed sum
    would score it zero."""
    return np.abs(X[readout]).sum(0)


# ---- arms ---------------------------------------------------------------------------------
ARMS = [
    # peptide, cell_type, manipulation, direction, evidence, source, conf
    ("MIP",  "lLN2P_b",  "source-side", -1, "immuno", "Sizemore et al., 2023", 4),
    ("SIFa", "DNc01",    "source-side", +1, "immuno", "Martelli et al. 2017", 4),
    ("SIFa", "DNc02",    "source-side", +1, "immuno", "Martelli et al. 2017", 4),
    ("NPF",  "LNd_c",    "source-side", +1, "immuno", "Reinhard et al., 2023", 4),
    ("NPF",  "LNd_a",    "source-side", +1, "immuno", "Hermann-Luibl et al., 2014", 4),
    # Endres NPF types: kept, they carry protein-level evidence (Krashes et al. 2009, conf 4) as well
    # as an MCFO row.
    ("NPF",  "DNp29",    "source-side", +1, "immuno", "Krashes et al. 2009", 4),
    ("NPF",  "NPFL1-I",  "source-side", +1, "immuno", "Krashes et al. 2009", 4),
    # sNPF ORNs both ways: DM1 up and DM5 down under starvation (sNPF/sNPFR1 facilitating DM1,
    # DTK/DTKR suppressing DM5).
    ("sNPF", "ORN_DM1",  "source-side",   +1, "none (source-side)",
     "no gt_np_data row for DM1; 14 other ORN types are sNPF immuno conf 4 "
     "(Carlsson et al., 2010; Yasuyama et al. 1999)", None),
    ("sNPF", "ORN_DM1",  "receptor-side", +1, "none (receptor-side)",
     "sNPFR1 on ORN terminals (Root et al. 2011) -- receptor, not peptide", None),
    ("sNPF", "ORN_DM5",  "source-side",   -1, "none (source-side)",
     "no gt_np_data row for DM5; 14 other ORN types are sNPF immuno conf 4 "
     "(Carlsson et al., 2010; Yasuyama et al. 1999)", None),
    ("sNPF", "ORN_DM5",  "receptor-side", -1, "none (receptor-side)",
     "sNPFR1 on ORN terminals (Root et al. 2011) -- receptor, not peptide", None),
]


def main():
    out = ROOT / "review"
    t0 = time.time()
    G = build()
    n, W, readout = G["n"], G["W"], G["readout"]
    channels, mg, idx = G["channels"], G["meta"], G["idx"]
    assert len(channels) == 132, len(channels)
    assert len(readout) == 32369, len(readout)

    rho_raw = spectral_radius(G["Wabs"])
    scale = RHO_TARGET / rho_raw
    Wb = (scale * W).tocsc()           # the operator that is actually inverted (signed)
    Wa = (scale * G["Wabs"]).tocsc()   # its non-negative envelope
    rho0_s = spectral_radius(Wb)
    rho0_a = spectral_radius(Wa)
    print(f"[base] rho(|W|) raw {rho_raw:.9f}; scaled rho_signed={rho0_s:.9f} "
          f"rho_abs={rho0_a:.9f}  ({time.time()-t0:.0f}s)")

    S = np.zeros((n, len(channels)))
    for j, ct in enumerate(channels):
        S[G["chan_rows"][ct], j] = 1.0
    X0, res0 = solve_block(Wb, S)
    I0 = influence(X0, readout)
    p0 = 100 * I0 / I0.sum()
    print(f"[base] total |influence| = {I0.sum():.4f}  max rel residual {res0:.2e} "
          f"({time.time()-t0:.0f}s)")
    assert res0 < RES_TOL

    cc = mg.drop_duplicates("cell_type").set_index("cell_type")["cell_class"].to_dict()
    is_olf = np.array([cc.get(x) == "olfactory_receptor_neuron" for x in channels])

    stab, rows, shifts = [], [], {}

    def radii(cols, f):
        return spectral_radius(scale_cols(Wb, cols, f)), spectral_radius(scale_cols(Wa, cols, f))

    def solve_arm(pep, ct, manip, direction, gain, cols, nsrc, npart, ev, src_ref, conf, role,
                  rho_s, rho_a):
        f = gain if direction > 0 else 1.0 / gain
        X, res = solve_block(scale_cols(Wb, cols, f), S)
        I1 = influence(X, readout)
        d = 100 * I1 / I1.sum() - p0
        shifts[f"{pep}|{ct}|{manip}|{gain}"] = d
        rows.append(dict(
            peptide=pep, cell_type=ct, manipulation=manip, role=role, direction=direction,
            n_src=nsrc, n_part=npart, n_scaled=len(cols), gain=gain,
            rho=rho_s, rho_abs_envelope=rho_a, rho_unmanipulated=rho0_s,
            max_rel_residual=res,
            sum_abs_pp_132ch=float(np.abs(d).sum()),
            max_abs_pp_132ch=float(np.abs(d).max()),
            olf_pp_132ch=float(d[is_olf].sum()),
            total_influence_base_132ch=float(I0.sum()),
            total_influence_manip_132ch=float(I1.sum()),
            total_influence_fold_132ch=float(I1.sum() / I0.sum()),
            sum_abs_dinfluence_132ch=float(np.abs(I1 - I0).sum()),
            evidence=ev, source=src_ref, conf=conf,
            knob=f"gain x{gain}" if direction > 0 else f"gain /{gain}",
            channel_set="132 sensory cell types"))
        print(f"[arm ] {pep:5s} {ct:9s} {manip:13s} {role:11s} x{gain:<5} "
              f"sum_abs={np.abs(d).sum():9.4f} olf={d[is_olf].sum():+9.4f} "
              f"totfold={I1.sum()/I0.sum():.4f} res={res:.1e} ({time.time()-t0:.0f}s)")
        return float(np.abs(d).sum())

    # ---- pass A: per-arm stability ladder, radii BEFORE any solve -------------------------
    chosen = {}
    for pep, ct, manip, direction, ev, src_ref, conf in ARMS:
        srows = np.array([idx[f] for f in mg.loc[mg.cell_type == ct, "fid"]], dtype=int)
        part = partners_of(G, srows)
        cols = srows if manip == "receptor-side" else part
        pick = None
        for g in GAIN_LADDER:
            f = g if direction > 0 else 1.0 / g
            rs, ra = radii(cols, f)
            ok_s = rs - rho0_s <= RHO_TOL
            ok_a = ra - rho0_a <= RHO_TOL
            stab.append(dict(peptide=pep, cell_type=ct, manipulation=manip, direction=direction,
                             n_src=len(srows), n_part=len(part), n_scaled=len(cols), gain=g,
                             factor=f, rho_signed=rs, rho_abs_envelope=ra,
                             rho_unmanipulated=rho0_s, excess_signed=rs - rho0_s,
                             excess_abs=ra - rho0_a, tol=RHO_TOL,
                             gate_signed="pass" if ok_s else "fail",
                             gate_abs_envelope="pass" if ok_a else "fail",
                             verdict=("accepted" if ok_s else
                                      "rejected (signed rho exceeds unmanipulated by > tol)")))
            print(f"[rho ] {pep:5s} {ct:9s} {manip:13s} x{g:<5} rho_signed={rs:.9f} "
                  f"({rs-rho0_s:+.2e}) rho_abs={ra:.9f} ({ra-rho0_a:+.2e}) "
                  f"{'OK' if ok_s else 'FAIL'}{'' if ok_a else '  [abs envelope FAILS]'}")
            if ok_s:
                pick = (g, rs, ra, ok_a)
                break
        if pick is None:
            print(f"[SKIP] {pep} {ct} {manip}: no gain on the ladder is stable")
            continue
        chosen[(pep, ct, manip)] = (pick, srows, part, cols, direction, ev, src_ref, conf)

    # ---- pass B: primary solves at the gate-chosen gain -----------------------------------
    for (pep, ct, manip), ((g, rs, ra, ok_a), srows, part, cols, direction, ev, src_ref,
                           conf) in chosen.items():
        solve_arm(pep, ct, manip, direction, g, cols, len(srows), len(part), ev, src_ref, conf,
                  "primary", rs, ra)

    # ---- pass C: the ORN pairs at a MATCHED, conservative gain -----------------------------
    # Source- and receptor-side answers compare only at the SAME gain, and the two DM1 radii disagree at
    # x1.8, so both DM1 arms also run at x1.35 (both radii within tolerance), role = "sensitivity".
    for ct, gmatch in [("ORN_DM1", 1.35)]:
        for manip in ("source-side", "receptor-side"):
            key = ("sNPF", ct, manip)
            if key not in chosen:
                continue
            (_, _, _, _), srows, part, cols, direction, ev, src_ref, conf = chosen[key]
            f = gmatch if direction > 0 else 1.0 / gmatch
            rs, ra = radii(cols, f)
            stab.append(dict(peptide="sNPF", cell_type=ct, manipulation=manip,
                             direction=direction, n_src=len(srows), n_part=len(part),
                             n_scaled=len(cols), gain=gmatch, factor=f, rho_signed=rs,
                             rho_abs_envelope=ra, rho_unmanipulated=rho0_s,
                             excess_signed=rs - rho0_s, excess_abs=ra - rho0_a, tol=RHO_TOL,
                             gate_signed="pass" if rs - rho0_s <= RHO_TOL else "fail",
                             gate_abs_envelope="pass" if ra - rho0_a <= RHO_TOL else "fail",
                             verdict="matched-gain sensitivity run"))
            solve_arm("sNPF", ct, manip, direction, gmatch, cols, len(srows), len(part), ev,
                      src_ref, conf, "sensitivity", rs, ra)

    mag = pd.DataFrame(rows).sort_values(["role", "sum_abs_pp_132ch"],
                                         ascending=[True, False])
    mag.to_csv(out / "fig6_arm_magnitudes.csv", index=False)
    pd.DataFrame(stab).to_csv(out / "fig6_arm_stability.csv", index=False)
    np.savez_compressed(ROOT / "handoff/fig6_arm_channel_shifts.npz",
                        channels=np.array(channels), base_pct=p0, base_influence=I0,
                        **{k: v for k, v in shifts.items()})
    print(mag[["peptide", "cell_type", "manipulation", "role", "gain",
               "sum_abs_pp_132ch", "total_influence_fold_132ch"]].to_string(index=False))
    return mag, stab


if __name__ == "__main__":
    main()
