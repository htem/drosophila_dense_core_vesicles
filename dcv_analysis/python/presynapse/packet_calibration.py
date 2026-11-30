#!/usr/bin/env python3
"""packet_calibration.py -- calibrate the whole-cell NP-DCV packet caller (python/presynapse/neurite_trunk_wholecell.py, Figure 3h) against
NP-DCVs shuffled along each neuron's own cable (ASB 2026-11-24: "The packet analysis isn't calibrated").

CALLER   neurite_trunk_wholecell.call_packets() as the producer runs it (its defaults SOMA_EXCLUDE and CAP_UM): the Poisson scan on
         the kept piece tree (window +-0.5 um geodesic, baseline = median window density within 10 um floored at 0.5 x the neuron
         mean, P < 1e-4, >= 5 NP-DCVs), each component split into packets of <= 1 um of cable (greedy growth from the
         highest-count piece, >= 5 NP-DCVs), its packet radius R, its feature flags
         (own presynapse within 1 um, mitochondrion within 0.5 um, nat branch point after 5 um twig pruning, bouton k 1.5,
         nucleus within 10 um) and its local chance (K = 20 pieces within 10 um geodesic of the peak, same R; same-caliber =
         the null pieces in the packet window's radius tercile). The helpers balls() and nat_branchpoints() are imported.
INPUT    the observed NP-DCVs per neuron as the producer uses them: soma-zone NP-DCVs removed (neurite_trunk_wholecell.soma_zone(),
         a5 rule: nearest SWC node <= 5 um geodesic from the root or <= 10 um Euclidean from it), the rest snapped to the nearest
         kept piece. The `variant` column records the caller ("somaex_cap1" for the defaults).
NULLS    the snapped NP-DCVs are redistributed among the kept pieces of the SAME SWC compartment label (counts per
         label kept), with probability proportional to
         uni      piece length (uniform along the neuron's own cable), or
         vol      piece length x radius^2 (uniform in the neuron's own cable volume; keeps calibre).
         Each shuffle reruns the identical caller and the identical local chance on its own (null) packets.
OUTPUT   one row per neuron x model (obs / uni / vol) x permutation (obs: 0), with the packet share (published
         definition: NP-DCVs in packets that have >= 5 local null pieces / NP-DCVs on kept cable), packets, and per feature the
         summed observed and summed local chance over packets (cable and same-caliber).
         parts/<ds>_<task>.parquet ; merge -> <out>/packet_calibration_rows_<ds>.parquet

  python packet_calibration.py run <ds> <prep dir> <cohort csv> <soma csv> <nuclei csv> <out> <task> <ntask> <B> [max_neurons]
  python packet_calibration.py merge <out> <ds>
Seeds: SEED + 1000 * task (+ neuron index) for shuffles; the local chance draws use the same generator.
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import neurite_trunk_wholecell as WC          # noqa: E402  balls, nat_branchpoints and every caller constant

M_MIN = WC.M_MIN
K_NULL, SHIFT_UM = WC.K_NULL, WC.SHIFT_UM
SYN_NM, MITO_NM, TWIG_NM, AXON_LAB = WC.SYN_NM, WC.MITO_NM, WC.TWIG_NM, WC.AXON_LAB
SW_MED_UM, SW_MIN, SW_MAX = WC.SW_MED_UM, WC.SW_MIN, WC.SW_MAX
K_BOUTON, NUC_UM = 1.5, 10.0
FEATS = ("pre", "mito", "branch", "bouton", "nuc")
SEED = 20261124
balls = WC.balls


def setup(T, S, MI, nuc):
    """Everything that does not depend on where the NP-DCVs are: piece graph, windows, feature flags, terciles."""
    pcs, keep = T["pcs"], T["keep"]
    P, r, lab = pcs["xyz"], pcs["r"].astype(float), pcs["lab"]
    G0 = WC.piece_graph(T)
    npc, kept, ln, ea, eb, ew = G0["npc"], G0["kept"], G0["ln"], G0["ea"], G0["eb"], G0["ew"]

    def near_flag(pts, rad_nm):
        if pts is None or not len(pts):
            return np.zeros(npc, bool)
        return cKDTree(pts).query(P, distance_upper_bound=rad_nm)[0] <= rad_nm
    f_pre = near_flag(S, SYN_NM)
    f_mito = np.zeros(npc, bool)
    if MI is not None and len(MI[0]):
        lo, hi = MI
        half = float(np.max(np.linalg.norm(hi - lo, axis=1)) / 2)
        trb = cKDTree((lo + hi) / 2)
        for i, cb in enumerate(trb.query_ball_point(P[kept], r=MITO_NM + half)):
            if cb:
                dd = np.maximum(np.maximum(lo[cb] - P[kept[i]], 0), P[kept[i]] - hi[cb])
                f_mito[kept[i]] = bool((np.sqrt((dd ** 2).sum(1)) <= MITO_NM).any())
    f_bp = np.zeros(npc, bool)
    bpn = WC.nat_branchpoints(T["pi"], T["root"], T["xyz"])
    e1 = np.where(np.isclose(pcs["t1"], 1.0))[0]
    isbp = np.zeros(len(T["pi"]), bool)
    isbp[bpn] = True
    f_bp[e1[isbp[T["pi"][T["ch"][pcs["edge"][e1]]]]]] = True
    f_bp &= keep
    if nuc is not None and np.all(np.isfinite(nuc[:3])):
        nd = np.linalg.norm(P - nuc[:3], axis=1) / 1000.0 - nuc[3]
    else:
        nd = np.full(npc, np.nan)
    f_bt = np.zeros(npc, bool)                                   # boutons, k 1.5, as neurite_trunk_wholecell.one()
    ax = kept[lab[kept] == AXON_LAB]
    if len(ax) >= 20:
        axm = np.zeros(npc, bool); axm[ax] = True
        ma = axm[ea] & axm[eb]
        s3, v3, _ = balls(ax, SW_MED_UM, ea[ma], eb[ma], ew[ma], npc)
        med = pd.Series(r[v3]).groupby(s3).median().reindex(ax).to_numpy()
        ratio = np.zeros(npc); ratio[ax] = r[ax] / med
        sw = np.zeros(npc, bool); sw[ax[ratio[ax] > K_BOUTON]] = True
        m = sw[ea] & sw[eb]
        G = csr_matrix((np.ones(m.sum()), (ea[m], eb[m])), shape=(npc, npc))
        _, lc = connected_components(G, directed=False)
        for cid in np.unique(lc[sw]):
            mem = np.where(sw & (lc == cid))[0]
            L = ln[mem].sum()
            if SW_MIN <= L <= SW_MAX and f_pre[mem].any():
                f_bt[mem] = True
    rk = r[kept]
    return dict(G0, P=P, r=r, lab=lab,
                flags=dict(pre=f_pre, mito=f_mito, branch=f_bp, bouton=f_bt), nd=nd, rmed=float(np.median(rk)),
                terc=np.quantile(rk, [1 / 3, 2 / 3]), has_nuc=bool(np.isfinite(nd).any()))


def call(G, cnt):
    """The producer's packet call (neurite_trunk_wholecell.call_packets at CAP_UM). Returns a list of (peak, n_dcv, R)."""
    return [(p["peak"], p["n_dcv"], p["R"]) for p in WC.call_packets(G, cnt, WC.CAP_UM)]


def feats(G, cents, R):
    """Per centre: feature present in the ball of radius R (max over pieces), nucleus = min distance <= 10 um, radius tercile."""
    s4, v4, _ = balls(cents, R, G["ea"], G["eb"], G["ew"], G["npc"])
    out = {}
    order = np.unique(s4, return_inverse=True)
    u, inv = order
    for f in ("pre", "mito", "branch", "bouton"):
        a = np.zeros(len(u)); np.maximum.at(a, inv, G["flags"][f][v4].astype(float)); out[f] = a
    nd = np.full(len(u), np.inf); np.minimum.at(nd, inv, np.where(np.isfinite(G["nd"][v4]), G["nd"][v4], np.inf))
    out["nuc"] = np.where(np.isfinite(nd), (nd <= NUC_UM).astype(float), np.nan)
    rs = np.zeros(len(u)); np.add.at(rs, inv, G["r"][v4]); n = np.bincount(inv, minlength=len(u))
    out["terc"] = np.searchsorted(G["terc"], rs / n)
    pos = {x: i for i, x in enumerate(u.tolist())}
    idx = np.array([pos[c] for c in cents])
    return {k: val[idx] for k, val in out.items()}


def score(G, cnt, rng):
    """Call packets on cnt and sum, over packets, the observed feature and its local chance (cable, same caliber)."""
    pk = call(G, cnt)
    acc = dict(n_packets_all=len(pk), n_dcv_packets_all=float(sum(p[1] for p in pk)), n_packets=0, n_dcv_packets=0.0)
    for f in FEATS:
        for k in ("o", "e", "o_cal", "e_cal", "n", "n_cal"):
            acc[f"{f}_{k}"] = 0.0
    for peak, n_dcv, R in pk:
        _, vb, _ = balls([peak], SHIFT_UM, G["ea"], G["eb"], G["ew"], G["npc"])
        vb = vb[vb != peak]
        if len(vb) < 5:
            continue
        acc["n_packets"] += 1
        acc["n_dcv_packets"] += n_dcv
        nul = rng.choice(vb, K_NULL, replace=True)
        fo = feats(G, [peak], R)
        fn = feats(G, nul, R)
        same = fn["terc"] == fo["terc"][0]
        for f in FEATS:
            o = fo[f][0]
            if not np.isfinite(o):
                continue
            acc[f"{f}_o"] += o; acc[f"{f}_e"] += float(np.nanmean(fn[f])); acc[f"{f}_n"] += 1
            if same.any():
                acc[f"{f}_o_cal"] += o; acc[f"{f}_e_cal"] += float(np.nanmean(fn[f][same])); acc[f"{f}_n_cal"] += 1
    return acc


def shuffle_counts(G, cnt, weight, rng):
    """Redistribute the counts on kept pieces within each SWC label, proportional to weight."""
    kept, lab = G["kept"], G["lab"]
    out = np.zeros_like(cnt)
    for l in np.unique(lab[kept]):
        idx = kept[lab[kept] == l]
        n = int(round(cnt[idx].sum()))
        if n == 0:
            continue
        w = weight[idx]
        out[idx] = rng.multinomial(n, w / w.sum())
    return out


def run(ds_, prep, cohort_csv, soma_csv, nuc_csv, out, task, ntask, B, max_neurons=0):
    from presynapse import neurite_trunk as F
    if ds_ == "banc":
        from presynapse import neurite_trunk_banc as FB
        F.DP.pieces = FB._pieces_banc
    cand = pd.read_csv(os.path.join(prep, "candidates.csv"))
    coh = pd.read_csv(cohort_csv, dtype={"id": str}, low_memory=False)
    ok = coh.cohort.astype(str).str.upper().eq("TRUE") & coh.root_is_soma.astype(str).eq("verified")
    coh = set(coh.id[ok])
    roots = cand.root.astype(np.int64).astype(str)
    # task split over the cohort (independent of the prep's own task numbers)
    ids_all = sorted(i for i in roots if i in coh)
    ids_all = list(np.random.default_rng(SEED).permutation(ids_all))   # random order, fixed seed: a task's first neurons are a random sample
    ids = ids_all[task::ntask]
    if max_neurons:
        ids = ids[:max_neurons]
    ptask = pd.Series(cand.task.values, index=roots.values)
    soma = pd.read_csv(soma_csv, dtype={"id": str}).drop_duplicates("id").set_index("id")
    NU = pd.read_csv(nuc_csv, dtype={"id": str}).drop_duplicates("id").set_index("id")
    rmed_nuc = float(NU.r_um.median())
    cache = {}

    def tables(pt):
        if pt not in cache:
            cache.clear()
            cache[pt] = (F.by_root(os.path.join(prep, f"det_{pt:03d}.parquet"), ["x", "y", "z"]),
                         F.by_root(os.path.join(prep, f"syn_{pt:03d}.parquet"), ["x", "y", "z"]),
                         F.by_root(os.path.join(prep, f"mito_{pt:03d}.parquet"), ["lo_x", "lo_y", "lo_z", "hi_x", "hi_y", "hi_z"]))
        return cache[pt]
    ids = sorted(ids, key=lambda i: ptask[i])                    # read each prep task file once
    rows, t0 = [], time.time()
    os.makedirs(os.path.join(out, "parts"), exist_ok=True)
    for k, rid in enumerate(ids):
        try:
            D_, S_, M_ = tables(int(ptask[rid]))
            D = D_.get(rid, np.zeros((0, 3)))
            sm = soma.loc[rid, ["soma_x", "soma_y", "soma_z"]].to_numpy(float) if rid in soma.index else None
            T = F.load_tree(ds_, rid, sm)
            if rid in NU.index:
                nu = np.array(NU.loc[rid, ["x", "y", "z", "r_um"]].to_numpy(float), dtype=float, copy=True)
                if not np.isfinite(nu[3]):
                    nu[3] = rmed_nuc
            elif sm is not None:
                nu = np.r_[sm, rmed_nuc]
            else:
                nu = None
            if T["keep"].sum() < 20 or len(D) < M_MIN:
                continue
            v = M_.get(rid, np.zeros((0, 6)))
            G = setup(T, S_.get(rid), (v[:, :3], v[:, 3:]), nu)
            kept = G["kept"]
            near = kept[cKDTree(G["P"][kept]).query(D)[1]]
            peri = WC.soma_zone(T, D)
            rr = np.where(np.isfinite(G["r"]) & (G["r"] > 0), G["r"], np.nanmedian(G["r"][kept]))
            weights = dict(uni=G["ln"], vol=G["ln"] * rr ** 2)
            rng = np.random.default_rng(SEED + 1000 * task + k)
            base = dict(id=rid, cable_um=float(G["ln"][kept].sum()), n_np_all=len(D), n_soma_zone=int(peri.sum()),
                        has_nuc=G["has_nuc"])
            variant = ("somaex" if WC.SOMA_EXCLUDE else "all") + ("_cap%g" % WC.CAP_UM if WC.CAP_UM else "_nocap")
            for sel in (~peri if WC.SOMA_EXCLUDE else np.ones(len(D), bool),):
                cnt = np.bincount(near[sel], minlength=G["npc"]).astype(float)
                n_np = float(cnt[kept].sum())
                if n_np < M_MIN:
                    continue
                rows.append(dict(base, variant=variant, model="obs", perm=0, n_np=n_np, **score(G, cnt, rng)))
                for model, w in weights.items():
                    for b in range(1, B + 1):
                        rows.append(dict(base, variant=variant, model=model, perm=b, n_np=n_np,
                                         **score(G, shuffle_counts(G, cnt, w, rng), rng)))
        except Exception as e:
            print(f"WARNING {rid}: {type(e).__name__}: {e}", flush=True)
        if (k + 1) % 5 == 0:
            print(f"{ds_} task {task}: {k+1}/{len(ids)} neurons ({time.time()-t0:.0f}s)", flush=True)
    d = pd.DataFrame(rows)
    if len(d):
        d.to_parquet(os.path.join(out, "parts", f"{ds_}_{task:03d}.parquet"), index=False)
    print(f"{ds_} task {task} done: {len(ids)} neurons, {len(d)} rows ({time.time()-t0:.0f}s)", flush=True)


def merge(out, ds_):
    fs = sorted(glob.glob(os.path.join(out, "parts", f"{ds_}_*.parquet")))
    if not fs:
        raise SystemExit(f"NO parts for {ds_} in {out}/parts")
    d = pd.concat([pd.read_parquet(f) for f in fs])
    d.to_parquet(os.path.join(out, f"packet_calibration_rows_{ds_}.parquet"), index=False)
    print(ds_, len(d), "rows,", d.id.nunique(), "neurons from", len(fs), "parts", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "run":
        run(a[1], a[2], a[3], a[4], a[5], a[6], int(a[7]), int(a[8]), int(a[9]), int(a[10]) if len(a) > 10 else 0)
    elif a and a[0] == "merge":
        merge(a[1], a[2])
    else:
        raise SystemExit(__doc__)
