"""Figure 7: sensory channels grouped by cell FUNCTION, read out at four FAFB neuron sets.

Channels are grouped by the connectome_influence_maps recipe (ASB 2026-10-06):
function_label = cell_function_detailed, filled back on cell_function; source_group = function_label +
" [" + body_part_sensory + "]". This is the only column pair that separates food odour from pheromone and
sweet from bitter (the franken_* columns are too coarse and are not back-filled onto it). Source channels
are the 132 sensory types the arm gates were defined on; the 4 orphan types with no function label are
dropped. channel_groups() is also used by neuromod_function_shifts_banc.py.
main(): readouts are row subsets of ONE signed influence field (one solve per arm): PAM/PPL1 DANs, steering
DNs (DNa01, DNa02, MDN, DNg100), Kenyon cells, and FAFB motor neurons (head muscles only). Stability is
checked BEFORE every solve (bicgstab can return an artefact on a divergent operator without flagging it).
Writes handoff/fig6_function_readout_blocks.npz, data/derived/fig6_function_{solve_log,channel_map}.csv.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import neuromod_arms as F

from common.dcv_paths import REPO
ROOT = Path(REPO)
OUT = ROOT / "review"
HAND = ROOT / "handoff"
RHO_TARGET = 0.99
RHO_TOL = 1e-3
STEER_TYPES = ("DNa01", "DNa02", "MDN", "DNg100")


def readout_sets(mg, idx):
    """The four readout row-index blocks, plus a per-neuron target_type label for each."""
    ct = mg["cell_type"].astype(str)
    sc = mg["super_class"].astype(str)
    masks = {
        "dan_pam_ppl1": ct.str.match(r"^(PAM|PPL1)", na=False),
        "steering": ct.str.replace(r"_[a-z]$", "", regex=True).isin(STEER_TYPES),
        "kenyon": ct.str.match(r"^KC", na=False),
        "motor_fafb": sc.eq("motor"),
    }
    out = {}
    for name, msk in masks.items():
        sub = mg.loc[msk & mg.fid.isin(idx)]
        rows = np.array([idx[f] for f in sub.fid], dtype=int)
        # compress cell_type the way the recipe does for DANs (PAM01_a -> PAM01)
        tt = sub["cell_type"].astype(str).str.replace(r"_[a-z]$", "", regex=True).to_numpy()
        out[name] = dict(rows=rows, target_type=tt, n=len(rows))
    return out


def channel_groups(mg, channels):
    """Sensory channels -> recipe source groups, function_label [body_part_sensory]; unlabelled channels dropped."""
    sg = mg[mg.super_class.astype(str).str.startswith("sensory")].copy()
    sg["function_label"] = sg["cell_function_detailed"].fillna(sg["cell_function"])
    recs = []
    for c in channels:
        s = sg[sg.cell_type == c]
        fl = s["function_label"].mode()
        bp = s["body_part_sensory"].mode()
        recs.append(dict(
            channel=c, n_neurons=len(s),
            function_label=(fl.iloc[0] if len(fl) else None),
            body_part_sensory=(bp.iloc[0] if len(bp) else None),
            cell_class=(s["cell_class"].mode().iloc[0] if len(s["cell_class"].mode()) else None)))
    ch = pd.DataFrame(recs)
    ch["dropped_no_function"] = ch["function_label"].isna()
    ch["source_group"] = (ch["function_label"].astype(str) + " ["
                          + ch["body_part_sensory"].fillna("NA").astype(str) + "]")
    ch.loc[ch.dropped_no_function, "source_group"] = None
    return ch



def main():
    """Signed FAFB solve for the baseline and every arm of fig6_arm_magnitudes.csv, kept at the readout rows."""
    t0 = time.time()
    G = F.build()
    n, idx, mg, channels = G["n"], G["idx"], G["meta"], G["channels"]
    assert len(channels) == 132, len(channels)

    rho_raw = F.spectral_radius(G["Wabs"])
    scale = RHO_TARGET / rho_raw
    Wb = (scale * G["W"]).tocsc()
    Wa = (scale * G["Wabs"]).tocsc()
    rho0_s = F.spectral_radius(Wb)
    rho0_a = F.spectral_radius(Wa)
    print(f"[base] rho_raw={rho_raw:.9f} rho0_signed={rho0_s:.9f} rho0_abs={rho0_a:.9f} "
          f"({time.time()-t0:.0f}s)", flush=True)

    ch = channel_groups(mg, channels)
    keep = np.where(~ch.dropped_no_function.to_numpy())[0]
    group_of_col = ch.loc[~ch.dropped_no_function, "source_group"].to_numpy()
    print(f"[chan] {len(keep)}/132 channels carry a function label -> "
          f"{len(set(group_of_col))} source groups; dropped "
          f"{list(ch.loc[ch.dropped_no_function, 'channel'])}", flush=True)

    RO = readout_sets(mg, idx)
    for k, v in RO.items():
        print(f"[read] {k:14s} n={v['n']:5d} types={len(set(v['target_type']))}", flush=True)
    all_rows = np.concatenate([v["rows"] for v in RO.values()])
    row_pos = {r: i for i, r in enumerate(all_rows)}

    S = np.zeros((n, len(channels)))
    for j, c in enumerate(channels):
        S[G["chan_rows"][c], j] = 1.0

    arms = pd.read_csv(OUT / "fig6_arm_magnitudes.csv")
    print(f"[arms] {len(arms)} arms from fig6_arm_magnitudes.csv", flush=True)

    def solve_keep(W):
        X, res = F.solve_block(W, S)
        return X[all_rows, :], res

    blocks, meta_rows = {}, []

    Xb, resb = solve_keep(Wb)
    assert resb < 1e-6, resb
    blocks["baseline"] = Xb
    meta_rows.append(dict(arm="baseline", peptide="", cell_type="", manipulation="",
                          role="baseline", gain=np.nan, rho_signed=rho0_s,
                          rho_abs_envelope=rho0_a, max_rel_residual=resb,
                          abs_envelope_gate="pass", n_scaled=0))
    print(f"[solv] baseline res={resb:.2e} ({time.time()-t0:.0f}s)", flush=True)

    for _, a in arms.iterrows():
        key = f"{a.peptide}|{a.cell_type}|{a.manipulation}|{a.gain}"
        srows = np.array([idx[f] for f in mg.loc[mg.cell_type == a.cell_type, "fid"]], dtype=int)
        part = F.partners_of(G, srows)
        cols = srows if a.manipulation == "receptor-side" else part
        assert len(cols) == a.n_scaled, (key, len(cols), a.n_scaled)
        f = a.gain if a.direction > 0 else 1.0 / a.gain
        # radii BEFORE the solve, never after
        rs = F.spectral_radius(F.scale_cols(Wb, cols, f))
        ra = F.spectral_radius(F.scale_cols(Wa, cols, f))
        ok_s = rs - rho0_s <= RHO_TOL
        ok_a = ra - rho0_a <= RHO_TOL
        print(f"[rho ] {key:42s} rho_signed={rs:.9f} ({rs-rho0_s:+.2e}) "
              f"rho_abs={ra:.9f} ({ra-rho0_a:+.2e}) "
              f"{'OK' if ok_s else 'REJECT'}{'' if ok_a else '  [abs envelope FAILS]'}",
              flush=True)
        if not ok_s:
            print(f"[SKIP] {key}: signed radius exceeds unmanipulated by > {RHO_TOL}", flush=True)
            continue
        X, res = solve_keep(F.scale_cols(Wb, cols, f))
        assert res < 1e-6, (key, res)
        blocks[key] = X
        meta_rows.append(dict(arm=key, peptide=a.peptide, cell_type=a.cell_type,
                              manipulation=a.manipulation, role=a.role, gain=a.gain,
                              rho_signed=rs, rho_abs_envelope=ra, max_rel_residual=res,
                              abs_envelope_gate="pass" if ok_a else "fail",
                              n_scaled=len(cols)))
        print(f"[solv] {key:42s} res={res:.2e} ({time.time()-t0:.0f}s)", flush=True)

    np.savez_compressed(HAND / "fig6_function_readout_blocks.npz",
                        rows=all_rows, channels=np.array(channels),
                        readout_names=np.array(list(RO.keys())),
                        **{f"ro_rows__{k}": v["rows"] for k, v in RO.items()},
                        **{f"ro_tt__{k}": v["target_type"] for k, v in RO.items()},
                        **{f"X__{k}": v for k, v in blocks.items()})
    pd.DataFrame(meta_rows).to_csv(OUT / "fig6_function_solve_log.csv", index=False)
    ch.to_csv(OUT / "fig6_function_channel_map.csv", index=False)
    print(f"[done] {len(blocks)} blocks ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
