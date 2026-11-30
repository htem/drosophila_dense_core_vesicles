"""Figure 7, BANC: which SENSORY -> EFFECTOR flows does each DCV-rich connectivity cluster alter? (signed)

Also the home of the shared cluster constants and canon() imported by the unsigned production run
(neuromod_cluster_flow_unsigned_sil.py) and other fig6 scripts.
BANC because FAFB's motor neurons are head-only; BANC has body-wide `body_part_effector` and
`body_part_sensory`. Operator from neuromod_function_shifts_banc.build() (edges count >= 3, signed, input share).
Channels are body parts: the model is linear, so the field from a body-part column equals the sum of its
types' fields, at a fraction of the solves. Manipulation: source-side column gain on the cluster's direct
postsynaptic partners (own neurons excluded), every member type pooled, matching the per-type screen.
Efferent rule: efferent members (flow == "efferent" in the annotation) are not
sources, since their own postsynaptic partners are incomplete; efferent_mask() is shared with the unsigned run.
Stability first, per cluster: walk [1.8, 1.5, 1.35, 1.2, 1.1] until both the signed radius and the
|W| envelope are within 1e-3 of 0.99 (rho - rho0 <= 1e-3, never a strict < 0.99); a cluster failing the
ladder is written with gain NA and status `diverged`, not solved. Clusters run C1..C30 in order.
Inputs : data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv  (figure 6's clustering)
         data/banc/banc_888_edgelist_simple_v3.feather, banc_888_annotations_cache.feather
Outputs: data/derived/neuromod_cluster_sensory_effector_flow.csv, handoff/neuromod_cluster_flow_fields.npz
Run    : python python/influence/neuromod_cluster_sensory_effector_flow.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import neuromod_arms as F
import neuromod_function_shifts_banc as B

from common.dcv_paths import REPO

ROOT = Path(REPO)
MEMB = ROOT / "data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv"
OUT = ROOT / "data/derived/neuromod_cluster_sensory_effector_flow.csv"
NPZ = ROOT / "handoff/neuromod_cluster_flow_fields.npz"

GAIN_LADDER = [1.8, 1.5, 1.35, 1.2, 1.1]
RHO_TOL = 1e-3
SENS_MIN = 20          # sensory neurons per body part
EFF_MIN = 6            # effector neurons per body part

# Compound body-part labels are folded onto the parent part they name, so that
# "coxa,front_leg" and "front_leg,trochanter" do not draw as separate columns from "front_leg".
# A label naming none of these is kept verbatim rather than guessed at.
CANON = ["front_leg", "middle_leg", "hind_leg", "wing_margin", "wing_base", "wing_tegula",
         "wing", "haltere", "pharynx", "labellum", "maxillary_palp", "antenna", "abdomen",
         "thorax", "neck", "retina", "interommatidial", "reproductive_tract", "vibrissa"]


def banc_members(memb):
    """BANC rows of the cluster membership table, which holds DCV-rich types only, called by
    cluster_membership_table.R at the table's own vintage (since 2026-10-24: v2 BANC soma and the
    plateau-start cut; minimum 0.01149). No cut is re-applied here, so a refit reaches figure 7 only
    through a re-run of the clustering chain (build_paper.sh stage 1b2-1k)."""
    return memb[memb.dataset == "BANC"]


def efferent_mask(mg, idx, n):
    """Node-aligned boolean: flow == "efferent" in the annotation build() read (efferent neurons are never sources). Stops if the column is
    missing or implausibly sparse, so the rule is never silently skipped."""
    assert "flow" in mg.columns, "annotation has no flow column: cannot apply the efferent rule"
    m = np.zeros(n, dtype=bool)
    m[[idx[f] for f in mg.loc[mg.flow.astype(str) == "efferent", "fid"]]] = True
    assert m.sum() > 500, ("too few efferent neurons in the annotation", int(m.sum()))
    return m


def canon(lbl):  # body-part label -> the parent part in CANON it names (compound labels folded), else verbatim
    toks = [t.strip() for t in str(lbl).split(",")]
    for c in CANON:
        if c in toks:
            return c
    return str(lbl)


# ---- the spectral gate ---------------------------------------------------------------------------
# This script found ARPACK eigs(k=1, "LM") UNDER-REPORTING on this operator: with a degenerate
# eigenvalue at exactly 0.99, Arnoldi can settle in that subspace and report 0.99 for a manipulation
# whose true radius is just above it. (neuromod_function_shifts_banc.py finds ARPACK correct on these
# operators; the conservative gate here is kept.) |W'| is non-negative, so power
# iteration from a non-negative start converges to its true radius, and rho(|W'|) >= |rho(W')| bounds
# the signed radius: the envelope is the BINDING gate, stricter than the arms' signed-only gate. The
# ARPACK signed radius is recorded for comparison.
def power_rho(A, tol=1e-8, max_iter=6000, window=100, seed=0):
    """Spectral radius of a NON-NEGATIVE sparse matrix -> (rho, iterations, converged).

    Power iteration, then ARPACK re-seeded with the power vector (so it starts along the dominant
    direction); the max of the two is returned, the conservative direction for a gate. `converged`
    says whether the power estimate itself settled (close leading eigenvalues converge slowly)."""
    A = A.tocsr()
    rng = np.random.default_rng(seed)
    v = np.abs(rng.standard_normal(A.shape[0]))
    v /= np.linalg.norm(v)
    lam = prev = 0.0
    conv = False
    used = max_iter
    for i in range(max_iter):
        w = A @ v
        lam = float(np.linalg.norm(w))
        if lam == 0.0:
            return 0.0, i + 1, True
        v = w / lam
        if (i + 1) % window == 0:
            if prev > 0 and abs(lam - prev) / lam < tol:
                conv, used = True, i + 1
                break
            prev = lam
    try:
        from scipy.sparse.linalg import eigs
        lam_a = float(np.abs(eigs(A.astype(np.float64), k=1, which="LM", v0=v,
                                  return_eigenvectors=False, maxiter=20000, tol=1e-10))[0])
    except Exception:
        lam_a = 0.0
    return max(lam, lam_a), used, conv


def main():
    t0 = time.time()
    G = B.build()
    mg, idx, n = G["meta"], G["idx"], G["n"]
    Wraw, Waraw = G["W"], G["Wabs"]
    # The pin is taken from the radius measured here by power iteration. Row sums of |W| at count >= 3
    # are well below 1 (`norm` is the input share BEFORE thresholding), so "rho(|W|) = 1 by construction"
    # does not hold, and this script found ARPACK under-reporting the radius (see power_rho).
    rho_raw, it_raw, conv_raw = power_rho(Waraw)
    assert conv_raw, "power iteration on the unmanipulated |W| did not converge"
    scale = 0.99 / rho_raw
    print(f"[pin ] rho(|W|) power={rho_raw:.9f} ({it_raw} it) arpack={F.spectral_radius(Waraw):.9f} "
          f"-> scale={scale:.9f}", flush=True)
    Wb = (scale * Wraw).tocsc()
    Wa = (scale * Waraw).tocsc()
    rho0_s = F.spectral_radius(Wb)
    rho0_a, it0, conv0 = power_rho(Wa)
    assert conv0, "baseline power iteration did not settle"
    print(f"[banc] n={n} nnz={Wb.nnz} rho0_signed(arpack)={rho0_s:.9f} "
          f"rho0_abs(power,{it0} it)={rho0_a:.9f} arpack_abs={F.spectral_radius(Wa):.9f} "
          f"({time.time()-t0:.0f}s)", flush=True)

    # --- channels in, effectors out ---------------------------------------------------------
    sens = mg[mg.super_class.astype(str).str.startswith("sensory")
              & mg.body_part_sensory.notna()].copy()
    sens["bp"] = sens.body_part_sensory.map(canon)
    sc = sens.bp.value_counts()
    sens_bps = sorted(sc[sc >= SENS_MIN].index)
    eff = mg[mg.body_part_effector.notna()].copy()
    eff["bp"] = eff.body_part_effector.astype(str)
    ec = eff.bp.value_counts()
    eff_bps = sorted(ec[(ec >= EFF_MIN) & (ec.index != "unknown")].index)
    eff_rows = {b: np.array([idx[f] for f in eff.loc[eff.bp == b, "fid"]], dtype=int)
                for b in eff_bps}
    S = np.zeros((n, len(sens_bps)))
    for j, b in enumerate(sens_bps):
        S[[idx[f] for f in sens.loc[sens.bp == b, "fid"]], j] = 1.0
    print(f"[chan] {len(sens_bps)} sensory body parts ({int(sc[sens_bps].sum())} neurons), "
          f"{len(eff_bps)} effector body parts ({sum(len(v) for v in eff_rows.values())} neurons)",
          flush=True)

    def flow(X):
        # ABSOLUTE influence (neuromod_arms.influence): a pathway that excites and inhibits equally
        # is strongly coupled, which a signed sum would score as zero
        return np.array([[np.abs(X[eff_rows[e], j]).sum() for e in eff_bps]
                         for j in range(len(sens_bps))])

    X0, res0 = F.solve_block(Wb, S)
    assert res0 < 1e-6, res0
    F0 = flow(X0)
    print(f"[solv] baseline res={res0:.2e} total_flow={F0.sum():.4f} ({time.time()-t0:.0f}s)",
          flush=True)

    # --- cluster membership ------------------------------------------------------------------
    memb = pd.read_csv(MEMB)
    mb = banc_members(memb)
    type_rows = {ct: np.array([idx[f] for f in g.fid], dtype=int)
                 for ct, g in mg.groupby(mg.cell_type.astype(str))}
    clusters = sorted(mb.cluster.unique(), key=lambda c: int(c[1:]))
    cname = mb.drop_duplicates("cluster").set_index("cluster").cluster_name.to_dict()
    is_eff = efferent_mask(mg, idx, n)

    rows, fields = [], {"F_baseline": F0, "sens_bps": np.array(sens_bps),
                        "eff_bps": np.array(eff_bps)}
    for c in clusters:
        ts = sorted(set(mb.loc[mb.cluster == c, "cell_type"].astype(str)))
        present = [t for t in ts if t in type_rows]
        src_all = np.unique(np.concatenate([type_rows[t] for t in present]))
        src = src_all[~is_eff[src_all]]               # efferent members are not sources
        if len(src) == 0:
            rows.append(dict(cluster=c, cluster_name=cname[c], n_member_types=len(ts),
                             n_member_types_in_graph=len(present), n_src_neurons=0,
                             n_src_efferent_excluded=len(src_all), status="efferent excluded"))
            continue
        part = F.partners_of(G, src, own_rows=src_all)   # efferent members are not partners either
        tried = []
        use_gain = None
        for gn in GAIN_LADDER:
            ra, itn, conv = power_rho(F.scale_cols(Wa, part, gn))
            rs = F.spectral_radius(F.scale_cols(Wb, part, gn))
            # the ABSOLUTE ENVELOPE is the binding gate (see power_rho); the ARPACK signed radius is
            # recorded, and a pass on it alone is noted rather than used
            ok = (ra - rho0_a <= RHO_TOL)
            tried.append((gn, rs, ra, ok, conv))
            print(f"[rho ] {c:4s} x{gn:<4} rho_abs({'power' if conv else 'UNSETTLED'},{itn} it)={ra:.9f} "
                  f"({ra-rho0_a:+.2e}) rho_signed(arpack)={rs:.9f} ({rs-rho0_s:+.2e}) "
                  f"{'OK' if ok else 'REJECT'}"
                  f"{'  [signed-only gate would PASS]' if (not ok and rs - rho0_s <= RHO_TOL) else ''}",
                  flush=True)
            if ok:
                use_gain = gn
                break
        base = dict(cluster=c, cluster_name=cname[c], n_member_types=len(ts),
                    n_member_types_in_graph=len(present), n_src_neurons=len(src),
                    n_src_efferent_excluded=len(src_all) - len(src),
                    n_partners_scaled=len(part),
                    rho_unmanipulated_signed=rho0_s, rho_unmanipulated_abs=rho0_a,
                    gain_ladder_tried="; ".join(
                        f"x{g}:rho_abs={a:.6f}({'ok' if o else 'rej'}"
                        f"{'' if cv else ',power-unsettled'})" for g, r, a, o, cv in tried),
                    gate="binding gate is rho(|W'|) by power iteration, tol 1e-9, rejected if it "
                         "exceeds the unmanipulated 0.990000 by more than 1e-3; the ARPACK signed "
                         "radius is recorded but NOT used, it under-reports on this operator")
        if use_gain is None:
            gn, rs, ra, _, _ = tried[-1]
            rows.append(dict(base, status="diverged", gain=np.nan, rho_signed=np.nan,
                             rho_abs_envelope=np.nan, max_rel_residual=np.nan,
                             sensory_body_part=np.nan, effector_body_part=np.nan,
                             flow_baseline=np.nan, flow_perturbed=np.nan, flow_change=np.nan,
                             flow_log2_ratio=np.nan, share_baseline=np.nan,
                             share_perturbed=np.nan, share_change=np.nan,
                             cluster_rel_change=np.nan))
            print(f"[DIVERGED] {c}: whole ladder rejected, lowest tried x{gn} "
                  f"rho_signed={rs:.6f} rho_abs={ra:.6f}", flush=True)
            continue
        rs, ra = [(r, a) for g, r, a, ok, _ in tried if ok][0]
        X, res = F.solve_block(F.scale_cols(Wb, part, use_gain), S)
        assert res < 1e-6, (c, res)
        Fm = flow(X)
        # rel_change on the effector readout only, the BANC analogue of the per-type screen's metric
        base_abs = np.abs(X0[np.concatenate([eff_rows[b] for b in eff_bps]), :])
        man_abs = np.abs(X[np.concatenate([eff_rows[b] for b in eff_bps]), :])
        rel = float(np.abs(man_abs - base_abs).sum() / base_abs.sum())
        fields[f"F__{c}"] = Fm
        # absolute AND share, both: shares alone can "rise" when every absolute value falls. Shares are
        # within the sensory row (how a body part's influence is spread over effectors).
        sb = F0 / F0.sum(1, keepdims=True)
        sm = Fm / Fm.sum(1, keepdims=True)
        for i, sbp in enumerate(sens_bps):
            for k, ebp in enumerate(eff_bps):
                rows.append(dict(base, status="ok", gain=use_gain, rho_signed=rs,
                                 rho_abs_envelope=ra, max_rel_residual=res,
                                 sensory_body_part=sbp, effector_body_part=ebp,
                                 flow_baseline=F0[i, k], flow_perturbed=Fm[i, k],
                                 flow_change=Fm[i, k] - F0[i, k],
                                 flow_log2_ratio=np.log2((Fm[i, k] + 1e-30)
                                                         / (F0[i, k] + 1e-30)),
                                 share_baseline=sb[i, k], share_perturbed=sm[i, k],
                                 share_change=sm[i, k] - sb[i, k],
                                 cluster_rel_change=rel))
        print(f"[solv] {c:4s} x{use_gain} res={res:.2e} rel_change={rel:.4e} "
              f"total_flow {F0.sum():.4f} -> {Fm.sum():.4f} ({time.time()-t0:.0f}s)", flush=True)
        del X

    pd.DataFrame(rows).to_csv(OUT, index=False)
    np.savez_compressed(NPZ, **fields)
    print(f"[done] {OUT} ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
