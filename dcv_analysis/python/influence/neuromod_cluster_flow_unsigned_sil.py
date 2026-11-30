"""Figure 7 panel (j), BANC: gain-only cluster -> readout flow on the unsigned, silenced convention.

For each DCV-rich connectivity cluster of figure 6, how does raising the gain of the cluster's direct
postsynaptic partners change the sensory drive reaching each effector body part and readout pool?
Convention (settings/influence_convention.csv):
  * unsigned: operator |W|, so flow is a plain sum; pinned to rho(|W|) = 0.851677.
  * silenced: for sensory body part k, every sensory neuron outside k is removed (rows and columns); the
    baseline is re-solved on W_k and the gate is per W_k.
  * gain x1.3416 on the partners' INPUTS (D_g @ W_k; ASB decision D1); a cluster whose W_k' has
    rho >= 1 - RHO_MARGIN for a channel is status=unstable there and not solved. tau is not run here.
Efferent rule: efferent member neurons (flow == "efferent" in the annotation
build() reads) are not sources: their axons leave the volume, so their own postsynaptic partners are incomplete.
They stay as targets (readouts) but are not partners: like the type screens, which leave every neuron of the
manipulated type out of its partners, no member of the cluster gets the gain. A cluster with no non-efferent neuron gets status 'efferent excluded'.
Gate cost: two cheap exits before Arnoldi. (1) Perron: a non-negative matrix's radius is at most its max
row sum. (2) Removing nodes cannot raise a non-negative matrix's radius, and W_k' = P (D_g W) P, so a
cluster stable on the unsilenced operator is stable on every W_k'. Arnoldi runs only when both fail.
Outputs: data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv (signed table's schema + basis, pin,
         silenced, gain_used, rho_abs_unsil, n_channels_solved, n_channels_unstable)
         data/derived/neuromod_cluster_flow_stability_unsigned_sil.csv (per cluster x channel gate record)
         handoff/neuromod_cluster_flow_fields_unsigned_sil.npz, handoff/neuromod_cluster_flow_unsigned_sil_run.json
neuromod_sensitivity_banc.py reassigns PIN, GAIN and the output paths and calls main().
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import eigs, bicgstab
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import neuromod_arms as F
import neuromod_function_shifts_banc as B
from neuromod_cluster_sensory_effector_flow import canon, MEMB, SENS_MIN, EFF_MIN, banc_members, efferent_mask

from common.dcv_paths import REPO
ROOT = Path(REPO)
OUT  = ROOT / "data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv"
STAB = ROOT / "data/derived/neuromod_cluster_flow_stability_unsigned_sil.csv"
NPZ  = ROOT / "handoff/neuromod_cluster_flow_fields_unsigned_sil.npz"
RUNJ = ROOT / "handoff/neuromod_cluster_flow_unsigned_sil_run.json"
conv = pd.read_csv(ROOT / "settings/influence_convention.csv").set_index("key").value
PIN, GAIN = float(conv["pin"]), float(conv["gain_top"])
RHO_MARGIN = 1e-3

def rho_arnoldi(A):  # spectral radius by Arnoldi (scipy eigs, k=1, largest magnitude)
    return float(abs(eigs(A, k=1, which="LM", return_eigenvectors=False, maxiter=20000, tol=1e-8)[0]))

def solve(Wk, s, x0=None):  # solve (I - Wk) x = s by BiCGSTAB; returns x and the relative residual
    M = sp.identity(Wk.shape[0], format="csr") - Wk.tocsr()
    x, info = bicgstab(M, s, x0=x0, rtol=1e-10, maxiter=4000)
    res = np.abs(M @ x - s).max() / max(np.abs(s).max(), 1e-300)
    return x, res

def main():
    t0 = time.time()
    G = B.build(); mg, idx, n = G["meta"], G["idx"], G["n"]
    Wa_raw = G["Wabs"].tocsr()
    rho_raw = rho_arnoldi(Wa_raw)
    Wa = (Wa_raw * (PIN / rho_raw)).tocsr()
    rho0 = rho_arnoldi(Wa)
    print(f"[pin ] rho(|W|raw)={rho_raw:.6f} -> scaled rho={rho0:.6f} (target {PIN}) n={n} nnz={Wa.nnz} ({time.time()-t0:.0f}s)", flush=True)
    assert abs(rho0 - PIN) < 1e-3

    sens = mg[mg.super_class.astype(str).str.startswith("sensory") & mg.body_part_sensory.notna()].copy()
    sens["bp"] = sens.body_part_sensory.map(canon)
    sc = sens.bp.value_counts(); sens_bps = sorted(sc[sc >= SENS_MIN].index)
    all_sens_rows = np.array([idx[f] for f in sens.fid], dtype=int)
    chan_rows = {b: np.array([idx[f] for f in sens.loc[sens.bp == b, "fid"]], dtype=int) for b in sens_bps}
    # Effector pools split by kind (ASB 2026-10-13): a body part's motor and visceral_circulatory efferents
    # are pooled separately, e.g. "abdomen (motor)" / "abdomen (visceral)". EFF_MIN applies to each pool.
    eff = mg[mg.body_part_effector.notna() & (mg.body_part_effector.astype(str) != "unknown")].copy()
    _sc = eff.super_class.astype(str)
    eff["kind"] = np.where(_sc == "motor", "motor", np.where(_sc.str.contains("visceral_circulatory"), "visceral_circulatory", "other"))
    eff = eff[eff.kind != "other"]
    eff["bp"] = eff.body_part_effector.astype(str) + np.where(eff.kind == "motor", " (motor)", " (visceral)")
    ec = eff.bp.value_counts(); eff_bps = sorted(ec[ec >= EFF_MIN].index)
    eff_kind = eff.drop_duplicates("bp").set_index("bp").kind.to_dict()
    eff_rows = {b: np.array([idx[f] for f in eff.loc[eff.bp == b, "fid"]], dtype=int) for b in eff_bps}
    print(f"[chan] {len(sens_bps)} sensory body parts, {len(eff_bps)} effector body parts", flush=True)
    # Readout pools beyond effector body parts (ASB 2026-10-12), defined by cell_class or super_class, plus
    # VNC intrinsic neurons by neuromere. Each pool is tagged with the metadata column that defines it, used
    # to group the rows of the panel.
    cls_ = mg.cell_class.astype(str); scl_ = mg.super_class.astype(str); cty_ = mg.cell_type.astype(str)
    nmr_ = mg.neuromere.astype(str) if "neuromere" in mg.columns else pd.Series("nan", index=mg.index)
    POOLS = {
        "Kenyon cells":           (cls_ == "kenyon_cell", "cell_class"),
        "PAM DANs":               ((cls_ == "mushroom_body_dopaminergic_neuron") & cty_.str.startswith("PAM"), "cell_class"),
        "PPL1 DANs":              ((cls_ == "mushroom_body_dopaminergic_neuron") & cty_.str.startswith("PPL1"), "cell_class"),
        "MBONs":                  (cls_ == "mushroom_body_output_neuron", "cell_class"),
        "CX input":               (cls_ == "central_complex_input_neuron", "cell_class"),
        "CX output":              (cls_ == "central_complex_output_neuron", "cell_class"),
        "lateral horn":           (cls_.str.contains("lateral_horn"), "cell_class"),          # output + local + centrifugal
        "descending neurons":     (cls_ == "descending_neuron", "cell_class"),
        "ascending neurons":      (cls_ == "ascending_neuron", "cell_class"),
        "neurosecretory cells":   (cls_.str.contains("neurosecretory"), "cell_class"),
        "circadian neurons":      (cls_ == "circadian_neuron", "cell_class"),
        "visual projection":      (scl_ == "visual_projection", "super_class"),
        "optic lobe intrinsic":   (scl_ == "optic_lobe_intrinsic", "super_class"),
    }
    # VNC intrinsic neurons by neuromere (column 'neuromere'); a neuromere with < 20 neurons is skipped
    for nm in ["T1", "T2", "T3"] + ["A%d" % k for k in range(1, 11)]:
        m_ = scl_.str.startswith("ventral_nerve_cord") & (nmr_ == nm)
        if int(m_.sum()) >= 20: POOLS["VNC " + nm] = (m_, "neuromere")
    pool_rows = {p_: np.array([idx[f] for f in mg.loc[m_, "fid"] if f in idx], dtype=int) for p_, (m_, _) in POOLS.items()}
    pool_class = {p_: c_ for p_, (_, c_) in POOLS.items()}
    pool_names = [p_ for p_ in POOLS if len(pool_rows[p_]) > 0]
    print(f"[pool] " + ", ".join(f"{p_}={len(pool_rows[p_])}" for p_ in pool_names), flush=True)
    readouts = list(eff_bps) + pool_names
    ro_rows = {**eff_rows, **{p_: pool_rows[p_] for p_ in pool_names}}
    ro_kind = {**{e: eff_kind[e] for e in eff_bps}, **{p_: pool_class[p_] for p_ in pool_names}}

    # channel-specific operators: remove every sensory neuron outside channel k (rows and columns)
    def W_k(W, k):
        keep = np.ones(n, dtype=bool); keep[all_sens_rows] = False; keep[chan_rows[k]] = True
        D = sp.diags(keep.astype(float))
        return (D @ W @ D).tocsr()
    Wk = {k: W_k(Wa, k) for k in sens_bps}
    X0, flow0 = {}, {}
    for k in sens_bps:
        s = np.zeros(n); s[chan_rows[k]] = 1.0
        x, res = solve(Wk[k], s); assert res < 1e-6, (k, res)
        X0[k] = x; flow0[k] = np.array([x[ro_rows[e]].sum() for e in readouts])
    F0 = np.vstack([flow0[k] for k in sens_bps])
    print(f"[base] {len(sens_bps)} silenced baselines solved, total flow {F0.sum():.4f} ({time.time()-t0:.0f}s)", flush=True)

    memb = pd.read_csv(MEMB)
    mb = banc_members(memb)
    type_rows = {ct: np.array([idx[f] for f in g.fid], dtype=int) for ct, g in mg.groupby(mg.cell_type.astype(str))}
    clusters = sorted(mb.cluster.unique(), key=lambda c: int(c[1:]))
    cname = mb.drop_duplicates("cluster").set_index("cluster").cluster_name.to_dict()
    is_eff = efferent_mask(mg, idx, n)

    rows, stab, fields = [], [], {"F_baseline": F0, "sens_bps": np.array(sens_bps), "eff_bps": np.array(eff_bps),
                                  "readouts": np.array(readouts), "readout_kind": np.array([ro_kind[e] for e in readouts])}
    for c in clusters:
        ts = sorted(set(mb.loc[mb.cluster == c, "cell_type"].astype(str)))
        present = [t for t in ts if t in type_rows]
        if not present:
            rows.append(dict(cluster=c, cluster_name=cname.get(c), status="no neurons")); continue
        src_all = np.unique(np.concatenate([type_rows[t] for t in present]))
        src = src_all[~is_eff[src_all]]               # efferent members are not sources
        n_eff = len(src_all) - len(src)
        base = dict(cluster=c, cluster_name=cname.get(c), n_types=len(present), n_src=len(src),
                    n_src_efferent_excluded=n_eff, basis="unsigned", pin=PIN, silenced=True, gain_used=GAIN, gain_axis="row")
        if len(src) == 0:
            rows.append(dict(base, n_part=0, status="efferent excluded")); continue
        part = F.partners_of(G, src, own_rows=src_all)   # efferent members are not partners either
        base["n_part"] = len(part)
        if len(part) == 0:
            rows.append(dict(base, status="no partners")); continue
        # gate once on the UNSILENCED gained operator; stable there => stable on every W_k' (principal submatrix)
        Wp = F.scale_rows(Wa, part, GAIN).tocsr()     # row gain: the partners' inputs (ASB D1)
        rs = np.asarray(Wp.sum(1)).ravel().max()
        rho_u = rs if rs < 1 - RHO_MARGIN else rho_arnoldi(Wp)
        base["rho_abs_unsil"] = rho_u; base["unsil_gate_by"] = "perron" if rs < 1 - RHO_MARGIN else "arnoldi"
        Fm = np.full_like(F0, np.nan); n_ok = n_bad = 0
        for j, k in enumerate(sens_bps):
            Wkp = F.scale_rows(Wk[k], part, GAIN).tocsr()
            if rho_u < 1 - RHO_MARGIN:
                rk, how = rho_u, "inherited"
            else:
                rsk = np.asarray(Wkp.sum(1)).ravel().max()
                rk, how = (rsk, "perron") if rsk < 1 - RHO_MARGIN else (rho_arnoldi(Wkp), "arnoldi")
            ok = rk < 1 - RHO_MARGIN
            stab.append(dict(cluster=c, channel=k, rho_abs=rk, gate_by=how, stable=ok))
            if not ok: n_bad += 1; continue
            s = np.zeros(n); s[chan_rows[k]] = 1.0
            x, res = solve(Wkp, s, x0=X0[k])
            if res > 1e-6: stab[-1]["stable"] = False; stab[-1]["gate_by"] += f";res={res:.1e}"; n_bad += 1; continue
            Fm[j] = np.array([x[ro_rows[e]].sum() for e in readouts]); n_ok += 1
        fields[f"F_{c}"] = Fm
        if n_ok == 0:
            rows.append(dict(base, status="unstable", n_channels_solved=0, n_channels_unstable=n_bad)); 
        else:
            for j, k in enumerate(sens_bps):
                if np.isnan(Fm[j]).any(): continue
                for e_i, e in enumerate(readouts):
                    rows.append(dict(base, status="ok", n_channels_solved=n_ok, n_channels_unstable=n_bad,
                                     sensory=k, effector=e, readout_kind=ro_kind[e], flow_base=F0[j, e_i], flow_mod=Fm[j, e_i],
                                     log2_ratio=np.log2((Fm[j, e_i] + 1e-12) / (F0[j, e_i] + 1e-12))))
        print(f"[clus] {c:4s} types={len(present):2d} src={len(src):4d} (efferent excluded {n_eff:3d}) part={len(part):5d} rho_unsil={rho_u:.4f} "
              f"channels ok={n_ok} unstable={n_bad} ({time.time()-t0:.0f}s)", flush=True)
        D = pd.DataFrame(rows)
        # aliases to the signed table's schema, so panels_neuromod_cluster_effector.R reads either table unchanged
        if "sensory" in D:
            D["sensory_body_part"] = D.sensory; D["effector_body_part"] = D.effector
            D["flow_baseline"] = D.flow_base; D["flow_perturbed"] = D.flow_mod; D["flow_log2_ratio"] = D.log2_ratio
            D["flow_change"] = D.flow_mod - D.flow_base; D["gain"] = D.gain_used
            D["n_member_types_in_graph"] = D.n_types; D["n_src_neurons"] = D.n_src; D["n_partners_scaled"] = D.n_part
            # Two share families, named by denominator: share_of_sensor_outflow_* = fraction of a SENSORY
            # body part's outflow landing on each readout; share_in_effector_* = fraction of a READOUT's
            # summed drive coming from each sensory body part (the re-ranking quantity panel (k) draws).
            ts = D.groupby(["cluster","sensory"]).flow_base.transform("sum"); tsm = D.groupby(["cluster","sensory"]).flow_mod.transform("sum")
            D["share_of_sensor_outflow_baseline"] = D.flow_base/ts; D["share_of_sensor_outflow_perturbed"] = D.flow_mod/tsm
            D["share_of_sensor_outflow_change"] = D.share_of_sensor_outflow_perturbed - D.share_of_sensor_outflow_baseline
            te = D.groupby(["cluster","effector"]).flow_base.transform("sum"); tem = D.groupby(["cluster","effector"]).flow_mod.transform("sum")
            D["share_in_effector_baseline"] = D.flow_base/te; D["share_in_effector_perturbed"] = D.flow_mod/tem
            D["share_in_effector_change"] = D.share_in_effector_perturbed - D.share_in_effector_baseline
        D.to_csv(OUT, index=False); pd.DataFrame(stab).to_csv(STAB, index=False)
    np.savez_compressed(NPZ, **fields)
    json.dump(dict(basis="unsigned", silenced=True, pin=PIN, gain=GAIN, rho_raw=rho_raw, rho_scaled=rho0, n=n, nnz=int(Wa.nnz),
                   n_sensory_bps=len(sens_bps), n_effector_bps=len(eff_bps), n_clusters=len(clusters),
                   gain_axis="row (partners' inputs, D_g @ W; ASB D1 2026-10-15)",
                   wall_s=time.time()-t0, knob="gain only; tau left to O2"), open(RUNJ, "w"), indent=1)
    print(f"[done] wrote {OUT.name}, {STAB.name}, {NPZ.name} in {time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main()
