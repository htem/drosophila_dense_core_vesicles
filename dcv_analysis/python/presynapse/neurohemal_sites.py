#!/usr/bin/env python3
"""NP-DCVs, boutons, packets and detected presynapses on the neuropil, rind and surface cable of the neurohemal cohort (BANC v888).

Input: data/derived/neurohemal/neurohemal_pieces_banc.csv.gz (R/analysis/neurohemal_cable.R), the neurons' DCVs (with the triage call) and presynapses
(O2 script neurohemal_extract.py) and their meshes. NP-DCV = the triage network's per-DCV call (settings/np_dcv_source.csv).

  neuron      the unit of every row: cohort column `neuron`. DNg28 on the right is two segments, pooled as one neuron (root_id column: both ids).
  calls       neurohemal_calls_banc.csv: DCVs per neuron and compartment in each triage class, not only NP.
  proximity   distance of every DCV, and every NP-DCV, to the nearest detected presynaptic site of the same neuron (any compartment).
  assignment  a DCV or presynapse goes to the neuron's nearest cable piece and takes that piece's compartment; soma pieces (within 12 um of
              the nucleus centre) and what is assigned to them are left out of every measure.
  calibre     piece radius = 90th percentile of the distances of its nearest mesh vertices (at least 5 vertices, else the nearest valid piece
              along the path, then a 3-piece running median). The 90th percentile, not the median of Figure 3's varicosity call: the meshes
              of vesicle-packed boutons carry internal surfaces, which pull the median inwards. The median is run as a sensitivity.
  matched     observed / expected NP-DCVs on surface (or rind) cable against the same neuron's neuropil cable: ten radius strata (deciles over
              the neuron's arbor by length); expected = sum over strata of surface length x neuropil NP-DCVs per um in the stratum, strata
              with less than MIN_REF_UM of neuropil cable left out. `covered` = share of the surface cable in the strata kept.
              The same against all non-surface cable (`ref` = other).
  boutons     V1 of O2 script varicosity/call_varicosities.py: radius / median radius within +-5 um path >= 1.5, run 0.5-5 um.
  packets     the Kulldorff scan of python/presynapse/dcv_packets.py, per compartment, every NP-DCV, balls of 0.5-4 um path, 99 placements:
              null `uni` per unit length, and `cal` length x the compartment's NP-DCV density in ten radius deciles.
  presynapses synapse rows of the neuron as presynaptic partner, within 150 nm one site. BANC synapses are detected from the postsynaptic side:
              a release site with no postsynaptic partner carries no detection, so a zero here is not evidence of no release.

    python3 python/presynapse/neurohemal_sites.py --det dcv_rep_slim.parquet --syn syn_pre_cohort.parquet --mesh-dir DIR
"""
import argparse, os, sys
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from presynapse.neurohemal_skeletons import read_mesh   # noqa: E402
OUT = os.environ.get("DCV_NEUROHEMAL_OUT") or os.path.join(REPO, "data/derived/neurohemal")
COMPS = ["neuropil", "rind", "surface", "neck"]
H_UM = (0.5, 1.0, 2.0, 4.0)
MIN_VERTS, WIN_UM, V1_CUT, RUN_MIN, RUN_MAX = 5, 5.0, 1.5, 0.5, 5.0
MIN_REF_UM, N_STRATA, SITE_NM = 5.0, 10, 150.0
MIN_COUNT, MIN_N, N_SIM, N_NULLSHARE, ALPHA = 5, 10, 99, 3, 0.05


def graph(par, ln):
    c = np.where(par >= 0)[0]
    w = (ln[c] + ln[par[c]]) / 2
    n = len(par)
    return csr_matrix((np.r_[w, w], (np.r_[c, par[c]], np.r_[par[c], c])), shape=(n, n)).tocsr()


def window_pairs(G, nmax):
    """All (source, piece, path distance) within nmax um, by non-backtracking expansion on the piece forest."""
    ip, nb, wt = G.indptr, G.indices, G.data
    n = G.shape[0]
    src = np.arange(n); cur = src.copy(); prev = np.full(n, -1); d = np.zeros(n)
    S, J, D = [src], [src], [d]
    while len(src):
        cnt = ip[cur + 1] - ip[cur]
        rep = np.repeat(np.arange(len(cur)), cnt)
        off = ip[cur][rep] + (np.arange(len(rep)) - np.repeat(np.cumsum(cnt) - cnt, cnt))
        nj, nd = nb[off], d[rep] + wt[off]
        k = (nj != prev[rep]) & (nd <= nmax)
        src, prev, cur, d = src[rep][k], cur[rep][k], nj[k], nd[k]
        S.append(src); J.append(cur); D.append(d)
    return np.concatenate(S), np.concatenate(J), np.concatenate(D)


def radius(V, P, q, G):
    d, own = cKDTree(P).query(V)
    g = pd.Series(d / 1000).groupby(own)
    r = g.quantile(q).reindex(range(len(P))).to_numpy().copy()
    r[g.size().reindex(range(len(P))).fillna(0).to_numpy() < MIN_VERTS] = np.nan
    S, J, D = window_pairs(G, 10.0)
    m = ~np.isfinite(r[S]) & np.isfinite(r[J])
    f = pd.DataFrame(dict(s=S[m], j=J[m], d=D[m])).sort_values("d").drop_duplicates("s")
    out = r.copy(); out[f.s] = r[f.j]; out[~np.isfinite(out)] = np.nanmedian(r)
    c = G.tocoo()
    out = pd.Series(np.r_[out, out[c.col]]).groupby(np.r_[np.arange(len(P)), c.row]).median().to_numpy().copy()
    w = D <= WIN_UM
    reg = pd.Series(out[J[w]]).groupby(S[w]).median().to_numpy().copy()
    return out, reg


def runs(flag, G, ln):
    lab = np.full(len(flag), -1)
    i = np.where(flag)[0]
    if len(i):
        n, l = connected_components(G[i][:, i], directed=False)
        L = np.bincount(l, weights=ln[i], minlength=n)
        ok = (L[l] >= RUN_MIN) & (L[l] <= RUN_MAX)
        lab[i[ok]] = l[ok]
    return lab


def strata(r, ln):
    """Decile strata of radius, each holding a tenth of the cable."""
    o = np.argsort(r, kind="stable"); c = np.cumsum(ln[o]) / ln.sum()
    s = np.empty(len(r), int); s[o] = np.minimum((c * N_STRATA - 1e-9).astype(int), N_STRATA - 1)
    return s


def matched(tgt, ref, st, ln, c):
    e = o = used = 0.0
    for k in range(N_STRATA):
        a, b = tgt & (st == k), ref & (st == k)
        if ln[b].sum() < MIN_REF_UM or not a.any():
            continue
        e += ln[a].sum() * c[b].sum() / ln[b].sum(); o += c[a].sum(); used += ln[a].sum()
    return o, e, used / ln[tgt].sum() if tgt.any() else np.nan


def llr(O, E, N):
    out = np.zeros(len(O)); ok = (O >= MIN_COUNT) & (O > E) & (E > 0)
    o, e = O[ok], E[ok]
    out[ok] = o * np.log(o / e) + np.where(N - o > 0, (N - o) * np.log(np.maximum(N - o, 1e-12) / np.maximum(N - e, 1e-12)), 0)
    return out


def packets(idx, G, ln, c, r, kind, rng):
    """Packets of one compartment (pieces idx). Returns summary values and the packet list."""
    n, N = len(idx), int(c[idx].sum())
    if N < MIN_N or n < 20:
        return None
    g = G[idx][:, idx].tocsr()
    S, J, D = window_pairs(g, max(H_UM))
    B = [csr_matrix((np.ones((D <= h).sum()), (S[D <= h], J[D <= h])), shape=(n, n)) for h in H_UM]
    for b in B:
        b.data[:] = 1.0
    l, k = ln[idx], c[idx].astype(float)
    if kind == "uni":
        w = l / l.sum()
    else:
        st = strata(r[idx], l)
        dens = np.bincount(st, weights=k, minlength=N_STRATA) / np.maximum(np.bincount(st, weights=l, minlength=N_STRATA), 1e-9)
        w = l * dens[st]; w = w / w.sum()
    Wb = [b @ w for b in B]
    scan = lambda x: [llr(b @ x, N * v, N) for b, v in zip(B, Wb)]
    sims = [rng.multinomial(N, w).astype(float) for _ in range(N_SIM)]
    mx = np.sort([max(x.max() for x in scan(s)) for s in sims])
    thr = mx[int(np.ceil((1 - ALPHA) * (N_SIM + 1))) - 1]          # P < 0.05 under (1 + #>=) / (N_SIM + 1)

    def greedy(L):
        cand = [(h, i) for h in range(len(L)) for i in np.where(L[h] > thr)[0]]
        taken, out = np.zeros(n, bool), []
        for q in np.argsort([-L[h][i] for h, i in cand], kind="stable"):
            h, i = cand[q]; ball = B[h].indices[B[h].indptr[i]:B[h].indptr[i + 1]]
            if not taken[ball].any():
                taken[ball] = True; out.append((i, h, ball))
        return out, taken
    pk, taken = greedy(scan(k))
    nul = [s[greedy(scan(s))[1]].sum() / N for s in sims[:N_NULLSHARE]]
    return dict(n_packets=len(pk), share=k[taken].sum() / N, null_share=float(np.mean(nul)),
                median_np=float(np.median([k[b].sum() for _, _, b in pk])) if pk else np.nan), pk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--det", required=True); ap.add_argument("--syn", required=True); ap.add_argument("--mesh-dir", required=True)
    a = ap.parse_args()
    P = pd.read_csv(f"{OUT}/neurohemal_pieces_banc.csv.gz", dtype={"root_id": str})
    co = pd.read_csv(f"{OUT}/neurohemal_cohort_banc.csv", dtype=str).set_index("root_id")
    unit = co.neuron.to_dict(); co = co.drop_duplicates("neuron").set_index("neuron")
    P["neuron"] = P.root_id.map(unit)
    det = pd.read_parquet(a.det); syn = pd.read_parquet(a.syn); det["root_id"] = det.root_id.astype(str); syn["root_id"] = syn.root_id.astype(str)
    det["root_id"] = det.root_id.map(unit); syn["root_id"] = syn.root_id.map(unit)
    rows, mrows, bouts, pkr, calls = [], [], [], [], []
    for rid, p in P.groupby("neuron", sort=False):
        p = p.reset_index(drop=True)
        X = p[["x_nm", "y_nm", "z_nm"]].to_numpy(float); ln = p.len_um.to_numpy()
        first = p.groupby("root_id").cumcount().eq(0).to_numpy(); off = np.maximum.accumulate(np.where(first, np.arange(len(p)), 0))
        par = np.where(p.parent_piece >= 0, p.parent_piece + off, -1)
        G = graph(par, ln); comp = p.compartment.to_numpy(); T = cKDTree(X)
        V = np.vstack([read_mesh(a.mesh_dir, q)[0] for q in p.root_id.unique()])
        r90, reg90 = radius(V, X, 0.9, G); r50, _ = radius(V, X, 0.5, G)
        d_all = det[det.root_id == rid]
        o_all = T.query(d_all[["global_x_nm", "global_y_nm", "global_z_nm"]].to_numpy(float))[1]
        d = d_all[d_all.is_np]; dd, own = T.query(d[["global_x_nm", "global_y_nm", "global_z_nm"]].to_numpy(float))
        c = np.bincount(own, minlength=len(p))
        s = syn[syn.root_id == rid][["x", "y", "z"]].to_numpy(float)
        if len(s):
            e = cKDTree(s).query_pairs(SITE_NM, output_type="ndarray")
            _, l = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(len(s), len(s))), directed=False)
            s = pd.DataFrame(s).groupby(l).mean().to_numpy(); sc = np.bincount(T.query(s)[1], minlength=len(p))
        else:
            sc = np.zeros(len(p), int)
        ct = pd.DataFrame(dict(compartment=comp[o_all], region=p.region.to_numpy()[o_all], call=d_all.call.replace("", "none").to_numpy(), is_np=d_all.is_np.to_numpy()))
        xyz_all = d_all[["global_x_nm", "global_y_nm", "global_z_nm"]].to_numpy(float)
        ct["syn_um"] = cKDTree(s).query(xyz_all)[0] / 1e3 if len(s) else np.inf
        for (k, reg), g in ct.groupby(["compartment", "region"]):
            m_ = (comp == k) & (p.region == reg).to_numpy()
            calls.append(dict(cohort=co.cohort[rid], cell_type=co.cell_type[rid], root_id=rid, side=co.side[rid], compartment=k, region=reg, cable_um=ln[m_].sum(), n_presyn=int(sc[m_].sum()), n_dcv=len(g),
                              dcv_per_um=len(g) / ln[m_].sum(), dcv_to_presyn_um_median=g.syn_um.median(), dcv_within_1um_presyn=float((g.syn_um <= 1).mean()),
                              np_to_presyn_um_median=g.syn_um[g.is_np].median(), np_within_1um_presyn=float((g.syn_um[g.is_np] <= 1).mean()) if g.is_np.any() else np.nan,
                              n_np=int(g.is_np.sum()), **{f"call_{q}": int(v) for q, v in g.call.value_counts().items()}))
        arb = comp != "soma"
        vl = runs((r90 / reg90 >= V1_CUT) & arb, G, ln)
        rng = np.random.default_rng(7)
        meta = dict(cohort=co.cohort[rid], cell_type=co.cell_type[rid], root_id=rid, side=co.side[rid])
        for k in COMPS + ["all"]:
            m = arb & ((comp == k) | (k == "all"))
            if not m.any():
                continue
            L = ln[m].sum(); inb = m & (vl >= 0)
            nb = len(np.unique(vl[inb])); bn = pd.Series(c[inb]).groupby(vl[inb]).sum()
            row = dict(meta, compartment=k, cable_um=L, n_np=int(c[m].sum()), np_per_um=c[m].sum() / L, share_np=c[m].sum() / max(c[arb].sum(), 1),
                       share_cable=L / ln[arb].sum(), np_per_um3=c[m].sum() / (np.pi * r90[m] ** 2 * ln[m]).sum(),
                       radius_median_um=float(np.median(np.repeat(r90[m], 1))), n_presyn=int(sc[m].sum()), presyn_per_um=sc[m].sum() / L,
                       n_boutons=nb, boutons_per_100um=100 * nb / L, np_per_bouton=float(bn.median()) if nb else np.nan,
                       share_np_in_boutons=c[inb].sum() / max(c[m].sum(), 1))
            if k != "all":
                for kind in ("uni", "cal"):
                    q = packets(np.where(m)[0], G, ln, c, r90, kind, rng)
                    if q:
                        row.update({f"packet_{z}_{kind}": v for z, v in q[0].items()})
                        row[f"packets_per_100um_{kind}"] = 100 * q[0]["n_packets"] / L
                        if kind == "cal":
                            ii = np.where(m)[0]
                            pkr += [dict(meta, compartment=k, x_nm=X[ii[i], 0], y_nm=X[ii[i], 1], z_nm=X[ii[i], 2], h_um=H_UM[h], n_np=int(c[ii[b]].sum()),
                                         depth_um=p.depth_um[ii[i]]) for i, h, b in q[1]]
            rows.append(row)
        for meas, r in (("r90", r90), ("r50", r50)):
            st = np.zeros(len(p), int); st[arb] = strata(r[arb], ln[arb])
            for cut in ("3um", "2um", "5um"):
                cc = comp if cut == "3um" else p[f"compartment_{cut}"].to_numpy()
                for tgt, reg in (("surface", "all"), ("surface", "cord"), ("rind", "all")):
                    t = arb & (cc == tgt) & ((reg == "all") | (p.region == reg).to_numpy())
                    if tgt == "rind" and cut != "3um":
                        continue
                    for ref in ("neuropil", "other"):
                        f = arb & ((cc == "neuropil") if ref == "neuropil" else ~t)
                        if not t.any() or not f.any():
                            continue
                        o, e, cov = matched(t, f, st, ln, c)
                        mrows.append(dict(meta, radius=meas, surface_cut=cut, target=tgt, region=reg, ref=ref, target_um=ln[t].sum(), ref_um=ln[f].sum(),
                                          n_np_target=int(c[t].sum()), raw_ratio=(c[t].sum() / ln[t].sum()) / max(c[f].sum() / ln[f].sum(), 1e-9),
                                          observed=o, expected=e, oe=o / e if e > 0 else np.nan, covered=cov))
        for b in np.unique(vl[vl >= 0]):
            i = np.where(vl == b)[0]; w = i[np.argmax(r90[i])]
            bouts.append(dict(meta, compartment=comp[w], region=p.region[w], dorsal=p.dorsal[w], x_nm=X[w, 0], y_nm=X[w, 1], z_nm=X[w, 2], len_um=ln[i].sum(),
                              radius_um=r90[w], n_np=int(c[i].sum()), n_presyn=int(sc[i].sum()), depth_um=p.depth_um[w], in_neuropil_um=p.in_neuropil_um[w],
                              n_soma_above=p.n_soma_above[w]))
        print(meta["cell_type"], rid, "pieces", len(p), "NP-DCVs", len(d), "max DCV-piece distance um", round(np.quantile(dd, 0.99) / 1e3, 2), "comps",
              connected_components(G, directed=False)[0], flush=True)
    R = pd.DataFrame(rows); M = pd.DataFrame(mrows)
    sg = lambda t: t.assign(**{k: t[k].map(lambda v: float(f"{v:.5g}")) for k in t.select_dtypes("float")})
    sg(R).to_csv(f"{OUT}/neurohemal_compartments_banc.csv", index=False)
    CL = pd.DataFrame(calls); ck = [k for k in CL if k.startswith("call_")]; CL[ck] = CL[ck].fillna(0).astype(int)
    CL.to_csv(f"{OUT}/neurohemal_calls_banc.csv", index=False)
    sg(M).to_csv(f"{OUT}/neurohemal_calibre_matched_banc.csv", index=False)
    sg(pd.DataFrame(bouts)).to_csv(f"{OUT}/neurohemal_boutons_banc.csv", index=False)
    sg(pd.DataFrame(pkr)).to_csv(f"{OUT}/neurohemal_packets_banc.csv", index=False)


if __name__ == "__main__":
    main()
