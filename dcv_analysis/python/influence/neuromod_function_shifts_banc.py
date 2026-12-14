"""Figure 7, BANC graph builder (build(), imported by the BANC figure-6 scripts) and a motor-neuron readout.

build(): edges data/banc/banc_888_edgelist_simple_v3.feather with count >= 3; W[post, pre] = sign(pre) * norm,
norm = the edge's share of the postsynaptic cell's total input; sign from neurotransmitter_verified, else
_predicted (GABA / glutamate / histamine inhibitory). Thresholding removes input, so row sums are < 1 for
most cells; rho(|W|) <= max row sum (Perron) is what bounds the radius.
main(): FAFB's motor neurons are head-only, so the body-wide motor readout needs BANC. A SEPARATE solve on a
separate graph (partner sets re-derived), so its arms REPLICATE the FAFB manipulations rather than re-read
them. Signed operator scaled to rho(|W|) = 0.99, column gain, rho checked by ARPACK before every solve.
Channels are BANC's own sensory types (a superset of FAFB's), so only shared groups compare across datasets.
Writes handoff/fig6_function_banc_motor.npz, data/derived/fig6_function_{solve_log,channel_map}_banc.csv.
Run: python python/influence/neuromod_function_shifts_banc.py [--probe]
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.feather as ft
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import neuromod_arms as F
import neuromod_function_shifts as FS

from common.dcv_paths import REPO, dcv_path
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

ROOT = Path(REPO)
OUT = ROOT / "review"
HAND = ROOT / "handoff"
EDGES = ROOT / "data/banc/banc_888_edgelist_simple_v3.feather"
ANN = ROOT / "data/banc/banc_888_annotations_cache.feather"
MIN_COUNT = 3
MIN_CHANNEL_N = 4
RHO_TARGET = 0.99
RHO_TOL = 1e-3

def banc_arms():
    """All arms of data/derived/fig6_arm_magnitudes.csv, so the BANC readout carries the FAFB arm set."""
    a = pd.read_csv(OUT / "fig6_arm_magnitudes.csv")
    return [(r.peptide, r.cell_type, r.manipulation, int(r.direction), float(r.gain), r.role)
            for r in a.itertuples()]


def build():
    """BANC graph: W[post, pre] = sign(pre) * input share (edges >= MIN_COUNT), its unsigned |W|, the
    node index, annotations, and sensory channels (sensory cell types with >= MIN_CHANNEL_N neurons)."""
    el = ft.read_feather(pinned_input(EDGES))
    el = el[el["count"] >= MIN_COUNT]
    a = ft.read_feather(ANN)
    a = a.dropna(subset=["root_id"]).copy()
    a["fid"] = a["root_id"].astype(str)

    nodes = np.array(sorted(set(el.pre.astype(str)) | set(el.post.astype(str))))
    idx = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    mg = a[a.fid.isin(idx)].drop_duplicates("fid").copy()

    sgn = np.ones(n)
    for fid, v, p in zip(mg.fid, mg.neurotransmitter_verified, mg.neurotransmitter_predicted):
        s = F._sign(v)
        if s is None:
            s = F._sign(p)
        if s is not None:
            sgn[idx[fid]] = s

    r = np.fromiter((idx[v] for v in el.post.astype(str)), dtype=np.int64, count=len(el))
    c = np.fromiter((idx[v] for v in el.pre.astype(str)), dtype=np.int64, count=len(el))
    w = el["norm"].to_numpy(float)
    W = sp.csc_matrix((sgn[c] * w, (r, c)), shape=(n, n))
    Wabs = sp.csc_matrix((w, (r, c)), shape=(n, n))

    sens = mg[mg.super_class.astype(str).str.startswith("sensory")]
    ctn = sens.groupby("cell_type").size()
    channels = sorted(ctn[ctn >= MIN_CHANNEL_N].index)
    chan_rows = {ct: np.array([idx[f] for f in sens.loc[sens.cell_type == ct, "fid"]])
                 for ct in channels}
    return dict(nodes=nodes, idx=idx, n=n, W=W, Wabs=Wabs, meta=mg,
                channels=channels, chan_rows=chan_rows)


def main(probe_only=False):
    """Signed motor readout: baseline + every arm, each gated on rho BEFORE solving; --probe times 4 channels."""
    t0 = time.time()
    G = build()
    n, idx, mg, channels = G["n"], G["idx"], G["meta"], G["channels"]
    print(f"[banc] n={n} channels={len(channels)} ({time.time()-t0:.0f}s)", flush=True)

    rho_raw = F.spectral_radius(G["Wabs"])
    scale = RHO_TARGET / rho_raw
    Wb = (scale * G["W"]).tocsc()
    Wa = (scale * G["Wabs"]).tocsc()
    rho0_s = F.spectral_radius(Wb)
    rho0_a = F.spectral_radius(Wa)
    print(f"[banc] rho_raw={rho_raw:.9f} rho0_signed={rho0_s:.9f} rho0_abs={rho0_a:.9f} "
          f"({time.time()-t0:.0f}s)", flush=True)

    ch = FS.channel_groups(mg, channels)
    keep = np.where(~ch.dropped_no_function.to_numpy())[0]
    print(f"[banc] {len(keep)}/{len(channels)} channels carry a function label -> "
          f"{ch.loc[~ch.dropped_no_function,'source_group'].nunique()} source groups", flush=True)

    mn = mg[mg.super_class.astype(str).eq("motor")]
    ro_rows = np.array([idx[f] for f in mn.fid], dtype=int)
    ro_tt = mn["cell_type"].astype(str).str.replace(r"_[a-z]$", "", regex=True).to_numpy()
    ro_bp = mn["body_part_effector"].fillna("unknown").astype(str).to_numpy()
    print(f"[banc] motor readout n={len(ro_rows)} types={len(set(ro_tt))}", flush=True)

    S = np.zeros((n, len(channels)))
    for j, c in enumerate(channels):
        S[G["chan_rows"][c], j] = 1.0

    if probe_only:
        t1 = time.time()
        _X, res = F.solve_block(Wb, S[:, :4])
        dt = (time.time() - t1) / 4
        print(f"[probe] {dt:.2f}s per channel; {len(channels)} channels x "
              f"{1+len(banc_arms())} blocks = {dt*len(channels)*(1+len(banc_arms()))/60:.0f} min "
              f"res={res:.1e}", flush=True)
        return

    blocks, meta_rows = {}, []
    Xb, resb = F.solve_block(Wb, S)
    assert resb < 1e-6, resb
    blocks["baseline"] = Xb[ro_rows, :]
    meta_rows.append(dict(arm="baseline", role="baseline", gain=np.nan, rho_signed=rho0_s,
                          rho_abs_envelope=rho0_a, max_rel_residual=resb,
                          abs_envelope_gate="pass", n_src=0, n_part=0, n_scaled=0))
    print(f"[solv] baseline res={resb:.2e} ({time.time()-t0:.0f}s)", flush=True)
    del Xb

    for pep, ct, manip, direction, gain, role in banc_arms():
        key = f"{pep}|{ct}|{manip}|{gain}"
        srows = np.array([idx[f] for f in mg.loc[mg.cell_type == ct, "fid"]], dtype=int)
        part = F.partners_of(G, srows)
        cols = srows if manip == "receptor-side" else part
        f = gain if direction > 0 else 1.0 / gain
        rs = F.spectral_radius(F.scale_cols(Wb, cols, f))
        ra = F.spectral_radius(F.scale_cols(Wa, cols, f))
        ok_s = rs - rho0_s <= RHO_TOL
        ok_a = ra - rho0_a <= RHO_TOL
        print(f"[rho ] {key:38s} n_src={len(srows):4d} n_part={len(part):5d} "
              f"rho_signed={rs:.9f} ({rs-rho0_s:+.2e}) rho_abs={ra:.9f} ({ra-rho0_a:+.2e}) "
              f"{'OK' if ok_s else 'REJECT'}{'' if ok_a else '  [abs envelope FAILS]'}",
              flush=True)
        if not ok_s:
            print(f"[SKIP] {key}", flush=True)
            continue
        X, res = F.solve_block(F.scale_cols(Wb, cols, f), S)
        assert res < 1e-6, (key, res)
        blocks[key] = X[ro_rows, :]
        del X
        meta_rows.append(dict(arm=key, role=role, gain=gain, rho_signed=rs,
                              rho_abs_envelope=ra, max_rel_residual=res,
                              abs_envelope_gate="pass" if ok_a else "fail",
                              n_src=len(srows), n_part=len(part), n_scaled=len(cols)))
        print(f"[solv] {key:38s} res={res:.2e} ({time.time()-t0:.0f}s)", flush=True)

    np.savez_compressed(HAND / "fig6_function_banc_motor.npz",
                        channels=np.array(channels), ro_rows=ro_rows, ro_tt=ro_tt, ro_bp=ro_bp,
                        **{f"X__{k}": v for k, v in blocks.items()})
    pd.DataFrame(meta_rows).to_csv(OUT / "fig6_function_solve_log_banc.csv", index=False)
    ch.to_csv(OUT / "fig6_function_channel_map_banc.csv", index=False)
    print(f"[done] {len(blocks)} blocks ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main(probe_only="--probe" in sys.argv)
