#!/usr/bin/env python3
"""Packets of NP-DCVs along the cable: the figure 3 cluster call.

Some neurons have discrete packets down the primary neurite and linker, while others are sparse or more continuous.
The a5 detector (python/presynapse/offsyn_cluster_detector.py, `detector()`) calls a DCV clustered when its 5 um voxel holds > 3x a
cable-volume expectation. It has no minimum count, one voxel can span several branches, a packet is cut at voxel borders,
and its volume weighting absorbs packets that sit in swellings. This script measures placement ALONG THE CABLE instead.

Population, identical to the figure-3 chain: NP-DCVs (the triage NP-DCV call, settings/np_dcv_source.csv) from A5_CACHE
(default python/common/np_dcv_source.py np_dcv_a5_cache(), the a5 cache built on the active source's NP-only table), the
a5 cohort (data/derived/presynapse/offsyn_cluster_null_per_neuron_somafix.csv: >= 20 own presynapses, >= 100 NP-DCVs), the FAFB split
SWC, a5's soma exclusion (geodesic PERI_UM = 5 um from the SWC root, or Euclidean SOMA_EUC_UM = 10 um from it, for both
DCVs and cable) and a5's assignment of a DCV to its nearest cable piece (here 0.5 um pieces, not 0.25, to keep the
window tables small; a5.densify, with PIECE_UM set before use).

Two pools, each scanned per compartment (primary neurite + linker = SWC labels 7 and 4; axon 2; dendrite 3):
  off  the a5 off-synapse pool, DCVs > 1 um (Euclidean) from every own presynapse, placed against ELIGIBLE cable (pieces
       whose centre is > 1 um from every own presynapse). A pool DCV whose nearest piece is not eligible is moved to the
       nearest eligible piece (the share moved is written as `moved_frac`), so observed and null share one support.
  all  every arbour NP-DCV, placed against all cable.

Per compartment and pool:
  (a) PACKETS. A geodesic ball of radius h in {0.5, 1, 2, 4} um around every piece is a window. O = DCVs in it,
      E = N x (null weight in the ball) / (null weight of the compartment). Kulldorff's Poisson log-likelihood ratio,
      LLR = O ln(O/E) + (N-O) ln((N-O)/(N-E)), for windows with O >= MIN_COUNT (5) and O > E. Multiple windows are
      controlled by Monte Carlo: N_SIM (99) placements of the same N on the same cable under the null, the maximum LLR
      over every window and scale of each placement, and P = (1 + #{null max >= LLR}) / (N_SIM + 1). Packets are the
      windows taken greedily by LLR with no shared piece and P < 0.05 (Kulldorff's secondary clusters, judged against the
      primary maximum, which is conservative). Null: `uni` uniform per unit length (primary) and `cal` length x the
      compartment's observed DCV density in ten SWC-radius deciles (secondary; it keeps the calibre dependence, as a5's
      cal_elig does). Reported: packet count, share of the compartment's DCVs in packets, DCVs per packet, packet extent
      (2 x the path distance from the window centre to its farthest DCV-bearing piece, + one piece), and the path distance
      from each packet centre to the nearest other packet centre. The same greedy rule run on 3 null placements gives the
      share expected by chance (`null_share`), the counterpart of a5's 22%.
  (b) PAIR CORRELATION on the cable. Pairs of DCVs at path distance in annuli up to R_MAX (8 um), observed over expected,
      where the expected count under multinomial placement is N(N-1) sum p_i p_j over piece pairs in the annulus (exact).
      g0 = ratio in the first annulus (0-0.5 um, the bunching strength); `bunch_um` = the distance where g has fallen
      half way from g0 to 1 (linear interpolation over annulus midpoints; NaN when it never does inside R_MAX).
  (c) CV OF GAPS. DCVs are projected onto the skeleton edge, so position along the cable is continuous; gaps between
      consecutive DCVs along each unbranched run of the compartment (gaps that would cross a branch point are not used).
      CV ~ 1 for random placement on a long run, > 1 for packets, < 1 for regular spacing. Runs truncate gaps, so the
      same statistic on N_CV uniform placements on the same cable is reported beside it (`cv_null`).
VARICOSITY (all pool and off pool). Mesh radius per piece from the FAFB mesh vertices
($DCV_SSL_DATA1/varicosity/fafb_verts), call_varicosities.mesh_radius, nearest-valid fill, 3-piece running median;
regional calibre = median radius within +-5 um path in the compartment; rel = radius / regional. Per packet: rel at its
densest piece, whether that piece is a local maximum of radius within +-1 um, and own presynapses per um of the packet
ball. Each packet gets 10 matched cable positions: random pieces of the same compartment, in the same decile of
regional calibre, outside every packet, with a ball of the same h. The SWC radius gives the same rel as a sensitivity.

PATTERN CALL (merge stage), off-synapse pool, uniform null: packets when >= s_cut of the compartment's DCVs lie in packets;
otherwise continuous when DCVs per um >= 10^d_cut, else sparse. Both cuts are the 0.5-posterior crossing of a
two-component Gaussian mixture (s_cut on packet share, all compartments with >= 10 DCVs; d_cut on log10 density, the
compartments below s_cut), and the summary writes the BIC of one against two components. (b) and (c) are used only to
check that the classes differ in the expected direction (`check` rows of the summary); they are not results.
Reproducibility: share of within-type neuron pairs with the same call, and left-right agreement of type modal calls,
each against labels shuffled 1,000 times.

    python3 python/presynapse/dcv_packets.py --ids 720575940626682682 ... --out OUT/ex      # exemplars, also writes per-DCV tables
    python3 python/presynapse/dcv_packets.py --task K --of N --out OUT/cohort               # SLURM array over the cohort
    python3 python/presynapse/dcv_packets.py --stage merge --out OUT/cohort                 # merge, call patterns, reproducibility
    python3 python/presynapse/dcv_packets.py --stage export --out OUT                       # small tables for data/derived
Run record: O2 script dcv_packets.sh.

Paths: DCV_PACKETS_DATA (the checkout holding data/, default this repo; on O2 the run's worktree), A5_CACHE,
DCV_PACKETS_COHORT (the a5 cohort table, when DATA holds it under another name).
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.compute as pc
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CODE = os.environ.get("DCV_PACKETS_CODE", REPO)   # the checkout whose a5 and varicosity modules are imported
sys.path.insert(0, os.path.join(CODE, "python"))
sys.path.insert(0, os.path.join(CODE, "o2", "varicosity"))
sys.path.insert(0, os.path.join(CODE, "o2", "scripts"))
from presynapse import offsyn_cluster_detector as A          # noqa: E402  read_swc, tree_graph, densify, PERI_UM, SOMA_EUC_UM, EXTRA_NM

PIECE_UM = 0.5
A.PIECE_UM = PIECE_UM                        # densify and call_varicosities.piece_tree both read it
import call_varicosities as CV               # noqa: E402  piece_tree, graph_csr, window_pairs, group_median, mesh_radius
from fetch.fetch_data import o2_path   # O2 copy, else the public copy

DATA = os.environ.get("DCV_PACKETS_DATA", REPO)
SYN = os.path.join(DATA, "data/fafb/fafb_783_synapses.parquet")
SWC = os.environ.get("F3R_FAFB_SWC", os.path.join(DATA, "data/fafb/swc_cache"))   # F3R_FAFB_SWC: the FAFB skeleton folder of the run
META = os.path.join(DATA, "data/fafb/fafb_783_meta.feather")
COHORT = os.environ.get("DCV_PACKETS_COHORT") or os.path.join(DATA, "data/derived/presynapse/offsyn_cluster_null_per_neuron_somafix.csv")
VERTS = os.environ.get("DCV_PACKETS_VERTS", o2_path("varicosity/fafb_verts"))

H_UM = (0.5, 1.0, 2.0, 4.0)
ANNULI = (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0)
R_MAX = ANNULI[-1]
PAIR_CAP = 6e7                               # above this many piece pairs, the pair tables stop at max(H_UM)
MIN_COUNT, MIN_N, N_SIM, N_NULLSHARE, N_CV, N_MATCH = 5, 10, 99, 3, 20, 10
ALPHA = 0.05
COMPS = {"pnl": (4, 7), "axon": (2,), "dendrite": (3,)}
_G = {}
SUBSAMPLE = 0                                 # --subsample: fixed-N sensitivity, 0 = every off-synapse DCV


# ---------------------------------------------------------------------------------------------------------- geometry
def pieces(rid):
    """a5's piece table of the soma-excluded cable, with each piece's SWC edge, its span along that edge, and its parent."""
    lab, xyz, rad, pi, root = A.read_swc(os.path.join(SWC, f"{rid}.swc"))
    G0, ch, L = A.tree_graph(xyz, pi)
    geo = dijkstra(G0, directed=False, indices=root)
    pcs = A.densify(xyz, rad, pi, ch, geo, np.zeros(len(xyz)), lab)
    k = np.maximum(1, np.ceil(L / PIECE_UM).astype(int))      # densify's own split, repeated to recover edge and span
    e = np.repeat(np.arange(len(ch)), k)
    j = np.arange(len(e)) - np.repeat(np.cumsum(k) - k, k)
    pcs.update(edge=e, t0=j / k[e], t1=(j + 1) / k[e], par=CV.piece_tree(ch, xyz, pi))
    keep = (pcs["geo"] > A.PERI_UM) & (np.linalg.norm(pcs["xyz"] - xyz[root], axis=1) / 1000.0 > A.SOMA_EUC_UM)
    return dict(lab=lab, xyz=xyz, rad=rad, pi=pi, root=root, ch=ch, L=L, geo=geo, pcs=pcs, keep=keep)


def sub_graph(par, ln, idx):
    """Piece graph restricted to the pieces idx (a compartment); local indices."""
    n_all = len(par)
    loc = np.full(n_all, -1, np.int64)
    loc[idx] = np.arange(len(idx))
    c = idx[(par[idx] >= 0)]
    c = c[loc[par[c]] >= 0]
    w = (ln[c] + ln[par[c]]) / 2.0
    a, b = loc[c], loc[par[c]]
    n = len(idx)
    return csr_matrix((np.r_[w, w], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr(), loc


def runs_of(par_loc, ln_loc, geo_loc):
    """Unbranched runs of a compartment's piece tree: run id and each piece's offset from the run's distal end."""
    n = len(par_loc)
    kids = np.bincount(par_loc[par_loc >= 0], minlength=n)
    order = np.argsort(-geo_loc, kind="stable")             # distal first
    run = np.full(n, -1, np.int64)
    off = np.zeros(n)
    nxt = 0
    for v in order:                                         # a piece starts a run unless it is the only child of its parent
        if run[v] < 0:
            run[v] = nxt
            nxt += 1
        p = par_loc[v]
        if p >= 0 and kids[p] == 1:
            run[p] = run[v]
            off[p] = off[v] + ln_loc[v]
    return run, off


# ------------------------------------------------------------------------------------------------------------- scan
def llr(O, E, N):
    O = np.asarray(O, float)
    out = np.zeros_like(O)
    ok = (O >= MIN_COUNT) & (O > E) & (E > 0)
    o, e = O[ok], E[ok]
    rest = np.where(N - o > 0, (N - o) * np.log(np.maximum(N - o, 1e-12) / np.maximum(N - e, 1e-12)), 0.0)
    out[ok] = o * np.log(o / e) + rest
    return out


def scan_all(B, Wb, c, N):
    """LLR of every window at every scale; B[h] ball matrices, Wb[h] null weight share in each ball."""
    return [llr(B[h] @ c, N * Wb[h], N) for h in range(len(B))]


def greedy(B, L, thr):
    """Windows by LLR, no shared piece, LLR > thr. Returns (h, centre) pairs."""
    cand = [(h, i) for h in range(len(L)) for i in np.where(L[h] > thr)[0]]
    if not cand:
        return []
    vals = np.array([L[h][i] for h, i in cand])
    taken = np.zeros(B[0].shape[0], bool)
    out = []
    for q in np.argsort(-vals, kind="stable"):
        h, i = cand[q]
        ball = B[h].indices[B[h].indptr[i]:B[h].indptr[i + 1]]
        if not taken[ball].any():
            taken[ball] = True
            out.append((h, i, ball))
    return out


def cv_gaps(run_id, pos):
    o = np.lexsort((pos, run_id))
    r, p = run_id[o], pos[o]
    same = r[1:] == r[:-1]
    g = (p[1:] - p[:-1])[same]
    if len(g) < 5 or g.mean() <= 0:
        return np.nan, len(g), np.nan, np.nan
    return float(g.std() / g.mean()), len(g), float((g < 0.05).mean()), float(np.median(g))


# ------------------------------------------------------------------------------------------------------------ neuron
def one(rid, keep_detail=False):
    D = _G["dcv"].get(rid)
    S = _G["pre"].get(rid)
    rows, packs, detail = [], [], {}
    base = dict(root_783=rid)
    if D is None or S is None or len(S) == 0:
        return [dict(base, status="no dcv or presynapses")], [], None
    T = pieces(rid)
    pcs, keep, xyz, root = T["pcs"], T["keep"], T["xyz"], T["root"]
    labs = pcs["lab"]
    if not np.isin(labs, (2, 3)).any():
        return [dict(base, status="no split labels")], [], None
    # DCVs: soma exclusion exactly as a5 (geodesic via nearest node, or Euclidean)
    ni = cKDTree(xyz).query(D)[1]
    peri = (T["geo"][ni] <= A.PERI_UM) | (np.linalg.norm(D - xyz[root], axis=1) / 1000.0 <= A.SOMA_EUC_UM)
    d2p = cKDTree(S).query(D)[0]
    kidx = np.where(keep)[0]
    dpre_p = cKDTree(S).query(pcs["xyz"])[0]
    elig = keep & (dpre_p > A.EXTRA_NM)
    near_k = kidx[cKDTree(pcs["xyz"][kidx]).query(D)[1]]
    eidx = np.where(elig)[0]
    near_e = eidx[cKDTree(pcs["xyz"][eidx]).query(D)[1]] if len(eidx) else near_k
    arb = ~peri
    off = arb & (d2p > A.EXTRA_NM)
    if SUBSAMPLE:                                   # fixed-N sensitivity: the scan is a significance
        oi = np.where(off)[0]                       # test, so its power grows with N; keep SUBSAMPLE random off-synapse DCVs
        if len(oi) < SUBSAMPLE:
            return [dict(base, status=f"fewer than {SUBSAMPLE} off-synapse DCVs")], [], None
        keep_o = np.random.default_rng(int(rid) % (2 ** 32) + 1).choice(oi, size=SUBSAMPLE, replace=False)
        off = np.zeros_like(off); off[keep_o] = True
    pool_piece = {"all": near_k[arb], "off": np.where(elig[near_k[off]], near_k[off], near_e[off])}
    moved = {"all": 0.0, "off": float((~elig[near_k[off]]).mean()) if off.any() else np.nan}
    pool_dcv = {"all": np.where(arb)[0], "off": np.where(off)[0]}
    # presynapses on pieces (for the varicosity test)
    pre_piece = kidx[cKDTree(pcs["xyz"][kidx]).query(S)[1]]
    pre_cnt = np.bincount(pre_piece, minlength=len(labs))
    # mesh radius (varicosity), all pieces
    vpath = os.path.join(VERTS, f"{rid}.npy")
    rmesh = None
    if os.path.exists(vpath):
        V = np.load(vpath).astype(float)
        r0, _ = CV.mesh_radius(V, pcs["xyz"])
        ok = np.isfinite(r0)
        if ok.sum() >= 10:
            r0[~ok] = r0[ok][cKDTree(pcs["xyz"][ok]).query(pcs["xyz"][~ok])[1]]
            Gall = CV.graph_csr(pcs["par"], pcs["len"])
            rmesh = CV.run_median3(r0, Gall)
    rng = np.random.default_rng(int(rid) % (2 ** 32))
    # projection of each DCV onto its piece's edge -> position within the piece (um from its child end)
    a, b = T["xyz"][T["ch"]], T["xyz"][T["pi"][T["ch"]]]

    def within(dcv_i, pc_i):
        e = pcs["edge"][pc_i]
        ab = b[e] - a[e]
        t = np.einsum("ij,ij->i", D[dcv_i] - a[e], ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-9)
        t = np.clip(t, pcs["t0"][pc_i], pcs["t1"][pc_i])
        return (t - pcs["t0"][pc_i]) * T["L"][e]

    for comp, labset in COMPS.items():
        cidx = np.where(keep & np.isin(labs, labset))[0]
        if len(cidx) < 4:
            continue
        Gc, loc = sub_graph(pcs["par"], pcs["len"], cidx)
        ln = pcs["len"][cidx]
        Sx, Jx, Dx = CV.window_pairs(Gc, R_MAX)
        rmax = R_MAX
        if len(Sx) > PAIR_CAP:
            Sx, Jx, Dx = CV.window_pairs(Gc, max(H_UM))
            rmax = max(H_UM)
        n = len(cidx)
        B = [csr_matrix((np.ones(int((Dx <= h).sum())), (Sx[Dx <= h], Jx[Dx <= h])), shape=(n, n)) for h in H_UM]
        par_loc = np.where(pcs["par"][cidx] >= 0, loc[np.maximum(pcs["par"][cidx], 0)], -1)
        run_id, run_off = runs_of(par_loc, ln, pcs["geo"][cidx])
        regional = None
        if rmesh is not None:
            m5 = Dx <= 5.0
            regional = CV.group_median(Sx[m5], rmesh[cidx][Jx[m5]], n)
            rel = rmesh[cidx] / regional
            reg_swc = CV.group_median(Sx[m5], pcs["r"][cidx][Jx[m5]], n)
            rel_swc = pcs["r"][cidx] / reg_swc
            m1 = Dx <= 1.0
            o1 = np.argsort(Sx[m1], kind="stable")       # every piece pairs with itself, so no source is empty
            locmax = rmesh[cidx] >= np.maximum.reduceat(rmesh[cidx][Jx[m1]][o1],
                                                         np.r_[0, np.cumsum(np.bincount(Sx[m1], minlength=n))[:-1]])
            dec_edges = np.quantile(regional, np.linspace(0, 1, 11)[1:-1])
            dec = np.searchsorted(dec_edges, regional)
        for pool in ("off", "all"):
            sup = elig[cidx] if pool == "off" else np.ones(n, bool)
            w_len = ln * sup
            pp = pool_piece[pool]
            inc = np.isin(pp, cidx)
            c = np.bincount(loc[pp[inc]], minlength=n).astype(float)
            N = int(c.sum())
            Lc = float(w_len.sum())
            row = dict(base, status="ok", comp=comp, pool=pool, n=N, cable_um=Lc, density=N / Lc if Lc > 0 else np.nan,
                       moved_frac=moved[pool], r_max_um=rmax, n_pieces=n)
            if N < MIN_N or Lc <= 0:
                rows.append(row)
                continue
            # calibre weights: length x observed density in ten SWC-radius deciles of the support
            rr = pcs["r"][cidx]
            q = np.quantile(rr[sup], np.linspace(0, 1, 11)[1:-1])
            bi = np.searchsorted(q, rr)
            lenb = np.bincount(bi[sup], weights=ln[sup], minlength=10)
            obsb = np.bincount(bi, weights=c, minlength=10)
            dens_b = np.where(lenb > 0, obsb / np.where(lenb > 0, lenb, 1), 0)
            w_cal = w_len * dens_b[bi]
            for null, w in (("uni", w_len), ("cal", w_cal)):
                p = w / w.sum()
                Wb = [Bh @ p for Bh in B]
                Lobs = scan_all(B, Wb, c, N)
                sims = rng.multinomial(N, p, size=N_SIM).astype(float)
                mx = np.array([max(Lh.max() for Lh in scan_all(B, Wb, s, N)) for s in sims])
                thr = float(np.quantile(mx, 1 - ALPHA))
                top = max(Lh.max() for Lh in Lobs)
                P_top = (1 + (mx >= top).sum()) / (N_SIM + 1)
                pk = greedy(B, Lobs, thr)
                nshare = []
                for s in sims[:N_NULLSHARE]:
                    gs = greedy(B, scan_all(B, Wb, s, N), thr)
                    nshare.append(sum(s[bl].sum() for _, _, bl in gs) / N)
                cnt = np.array([c[bl].sum() for _, _, bl in pk])
                ext = []
                for h, i, bl in pk:
                    sel = (Sx == i) & (Dx <= H_UM[h])
                    dd = Dx[sel][c[Jx[sel]] > 0]
                    ext.append(2 * float(dd.max()) + PIECE_UM if len(dd) else PIECE_UM)
                gaps = np.full(len(pk), np.nan)
                if len(pk) >= 2:
                    cen = np.array([i for _, i, _ in pk])
                    dm = dijkstra(Gc, directed=False, indices=cen)[:, cen]
                    np.fill_diagonal(dm, np.inf)
                    gaps = dm.min(axis=1)
                    gaps[~np.isfinite(gaps)] = np.nan
                row.update({f"{null}_max_llr": top, f"{null}_p_top": P_top, f"{null}_thr": thr,
                            f"{null}_n_packets": len(pk), f"{null}_share": float(cnt.sum() / N),
                            f"{null}_null_share": float(np.mean(nshare)),
                            f"{null}_dcv_per_packet": float(np.median(cnt)) if len(pk) else np.nan,
                            f"{null}_extent_um": float(np.median(ext)) if len(pk) else np.nan,
                            f"{null}_gap_um": float(np.nanmedian(gaps)) if np.isfinite(gaps).any() else np.nan,
                            f"{null}_packets_per_100um": 100.0 * len(pk) / Lc})
                for k_, (h, i, bl) in enumerate(pk):
                    pdct = dict(root_783=rid, comp=comp, pool=pool, null=null, packet=k_, h_um=H_UM[h],
                                centre=int(cidx[i]), n_dcv=float(cnt[k_]), expected=float(N * Wb[h][i]),
                                llr=float(Lobs[h][i]), p=float((1 + (mx >= Lobs[h][i]).sum()) / (N_SIM + 1)),
                                extent_um=ext[k_], gap_um=float(gaps[k_]), geo_um=float(pcs["geo"][cidx[i]]))
                    if null == "uni" and regional is not None:
                        peak = bl[np.argmax(c[bl])]
                        blen = ln[bl].sum()
                        pdct.update(rel=float(rel[peak]), rel_swc=float(rel_swc[peak]), locmax=float(locmax[peak]),
                                    pre_per_um=float(pre_cnt[cidx[bl]].sum() / blen))
                        packs.append(pdct)
                    else:
                        packs.append(pdct)
                # matched cable positions for the varicosity test (uniform-null packets only)
                if null == "uni" and regional is not None and len(pk):
                    inpk = np.zeros(n, bool)
                    for _, _, bl in pk:
                        inpk[bl] = True
                    for k_, (h, i, bl) in enumerate(pk):
                        peak = bl[np.argmax(c[bl])]
                        cand = np.where((dec == dec[peak]) & ~inpk & sup)[0]
                        if len(cand) == 0:
                            continue
                        pick = rng.choice(cand, size=min(N_MATCH, len(cand)), replace=False)
                        pre_m = []
                        for jj in pick:
                            bm = B[h].indices[B[h].indptr[jj]:B[h].indptr[jj + 1]]
                            pre_m.append(pre_cnt[cidx[bm]].sum() / ln[bm].sum())
                        packs.append(dict(root_783=rid, comp=comp, pool=pool, null="matched", packet=k_, h_um=H_UM[h],
                                          rel=float(np.nanmean(rel[pick])), rel_swc=float(np.nanmean(rel_swc[pick])),
                                          locmax=float(np.mean(locmax[pick])), pre_per_um=float(np.mean(pre_m))))
                if null == "uni" and keep_detail:
                    detail[(comp, pool)] = dict(pk=[(H_UM[h], int(cidx[i]), cidx[bl]) for h, i, bl in pk])
            # (b) pair correlation, uniform null
            p = w_len / w_len.sum()
            pair_c = c[Sx] * c[Jx]
            pair_p = p[Sx] * p[Jx]
            ann = [a_ for a_ in ANNULI if a_ <= rmax]
            gvals = []
            for lo, hi in zip(ann[:-1], ann[1:]):
                m = (Dx > lo) & (Dx <= hi) if lo > 0 else (Dx <= hi)
                obs = pair_c[m].sum() - (N if lo == 0 else 0)
                exp = N * (N - 1) * pair_p[m].sum()
                gvals.append(obs / exp if exp > 0 else np.nan)
                row[f"g_{lo:g}_{hi:g}"] = gvals[-1]
            g = np.array(gvals)
            mids = np.array([(lo + hi) / 2 for lo, hi in zip(ann[:-1], ann[1:])])
            row["g0"] = g[0]
            half = 1 + (g[0] - 1) / 2
            bunch = np.nan
            if g[0] > 1:
                below = np.where(g <= half)[0]
                if len(below):
                    k_ = below[0]
                    bunch = float(np.interp(half, [g[k_], g[k_ - 1]], [mids[k_], mids[k_ - 1]])) if k_ > 0 else mids[0]
            row["bunch_um"] = bunch
            # (c) CV of gaps, observed and uniform null
            di = pool_dcv[pool][inc]
            pos_piece = pp[inc]
            wpos = within(di, pos_piece)
            if pool == "off":                         # moved DCVs sit at the centre of their new piece
                mv = ~elig[near_k[off]][inc]
                wpos[mv] = pcs["len"][pos_piece[mv]] / 2
            lp = loc[pos_piece]
            cv_o, ng, tiny, gmed = cv_gaps(run_id[lp], run_off[lp] + wpos)
            cvn = []
            for _ in range(N_CV):
                sp = rng.choice(n, size=N, p=p)
                cvn.append(cv_gaps(run_id[sp], run_off[sp] + rng.random(N) * ln[sp])[0])
            row.update(cv=cv_o, cv_null=float(np.nanmean(cvn)), cv_ratio=cv_o / float(np.nanmean(cvn)),
                       n_gaps=ng, gap_lt50nm=tiny, median_gap_um=gmed)
            rows.append(row)
            if keep_detail:
                detail.setdefault((comp, pool), {})
                detail[(comp, pool)].update(dcv_geo=pcs["geo"][pos_piece], piece=pos_piece, dcv=di)
    if keep_detail:
        detail["cable"] = pd.DataFrame(dict(piece=np.arange(len(labs)), geo=pcs["geo"], lab=labs, keep=keep, elig=elig,
                                            x=pcs["xyz"][:, 0], y=pcs["xyz"][:, 1], z=pcs["xyz"][:, 2], r_swc=pcs["r"],
                                            r_mesh=rmesh if rmesh is not None else np.nan, par=pcs["par"],
                                            len=pcs["len"], n_pre=pre_cnt))
    return rows, packs, (detail if keep_detail else None)


# ------------------------------------------------------------------------------------------------------------- load
def load(ids):
    t0 = time.time()
    cache = os.environ.get("A5_CACHE")
    if not cache:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from common.np_dcv_source import np_dcv_a5_cache, np_dcv_vintage
        cache = np_dcv_a5_cache()
        print(f"A5_CACHE unset: {np_dcv_vintage()} a5 cache {cache}", flush=True)
    t = ds.dataset(cache).to_table(columns=["root_783", "x", "y", "z"]).to_pandas()
    t["root_783"] = t.root_783.astype(str)
    t = t[t.root_783.isin(set(ids))]
    absent = [i for i in ids if i not in set(t.root_783)]
    if absent:   # the cache holds the cohort only; an exemplar outside it is read from the NP-only table the cache is built on
        det = os.environ.get("A5_DET")
        if not det:
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
            from common.np_dcv_source import np_dcv_table
            det = np_dcv_table("fafb")
        d = ds.dataset(det); typ = d.schema.field("root_783").type
        text = pa.types.is_string(typ) or pa.types.is_large_string(typ) or pa.types.is_dictionary(typ)
        vals = pa.array(absent) if text else pa.array([int(i) for i in absent], type=typ)
        x = d.to_table(columns=["root_783", "x", "y", "z"], filter=pc.field("root_783").isin(vals)).to_pandas()
        x["root_783"] = x.root_783.astype(str)
        print(f"WARNING: {len(absent)} neuron(s) absent from the cache {cache}; {len(x):,} NP-DCVs read from {det} "
              f"for {x.root_783.nunique()} of them: {absent}", flush=True)
        t = pd.concat([t, x], ignore_index=True)
    _G["dcv"] = {k: g[["x", "y", "z"]].to_numpy(np.float64) for k, g in t.groupby("root_783", sort=False)}
    s = ds.dataset(SYN).to_table(columns=["pre", "x", "y", "z"], filter=pc.field("pre").isin(ids)).to_pandas()
    s["pre"] = s.pre.astype(str)
    _G["pre"] = {k: g[["x", "y", "z"]].to_numpy(np.float64) for k, g in s.groupby("pre", sort=False)}
    print(f"loaded {len(t):,} NP-DCVs, {len(s):,} presynapses for {len(ids)} neurons ({time.time()-t0:.0f}s)", flush=True)


def cohort():
    return pd.read_csv(COHORT, dtype={"root_783": str}).root_783.tolist()


def run(ids, out, tag, detail_ids=()):
    os.makedirs(out, exist_ok=True)
    load(ids)
    rows, packs = [], []
    t0 = time.time()
    for k, rid in enumerate(ids):
        try:
            r, p, det = one(rid, keep_detail=rid in detail_ids)
        except Exception as e:                      # one bad skeleton must not stop a task; it is written as a status
            r, p, det = [dict(root_783=rid, status=f"error: {type(e).__name__}: {e}")], [], None
            print(f"WARNING {rid}: {type(e).__name__}: {e}", flush=True)
        rows += r
        packs += p
        if det is not None:
            ddir = os.path.join(out, "detail")
            os.makedirs(ddir, exist_ok=True)
            det.pop("cable").to_csv(os.path.join(ddir, f"{rid}_cable.csv.gz"), index=False)
            dd, pk = [], []
            for (comp, pool), v in det.items():
                if "piece" in v:                    # dcv: row of the neuron's NP-DCVs in A5_CACHE; x, y, z FlyWire nm
                    xyz_ = _G["dcv"][rid][v["dcv"]]
                    dd.append(pd.DataFrame(dict(comp=comp, pool=pool, piece=v["piece"], geo=v["dcv_geo"], dcv=v["dcv"],
                                                x=xyz_[:, 0], y=xyz_[:, 1], z=xyz_[:, 2])))
                for q, (h, cen, bl) in enumerate(v.get("pk", [])):
                    pk.append(pd.DataFrame(dict(comp=comp, pool=pool, packet=q, h_um=h, centre=cen, piece=bl)))
            if dd:
                pd.concat(dd).to_csv(os.path.join(ddir, f"{rid}_dcv.csv.gz"), index=False)
            if pk:
                pd.concat(pk).to_csv(os.path.join(ddir, f"{rid}_packets.csv.gz"), index=False)
            S_ = _G["pre"][rid]                     # own presynapses, for the exemplar renders (red dots)
            pd.DataFrame(dict(x=S_[:, 0], y=S_[:, 1], z=S_[:, 2])).to_csv(os.path.join(ddir, f"{rid}_pre.csv.gz"), index=False)
        if (k + 1) % 10 == 0:
            print(f"{k+1}/{len(ids)} ({time.time()-t0:.0f}s)", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, f"rows_{tag}.csv"), index=False)
    pd.DataFrame(packs).to_parquet(os.path.join(out, f"packets_{tag}.parquet"), index=False)
    print(f"done {tag}: {len(rows)} rows, {len(packs)} packet rows ({time.time()-t0:.0f}s)", flush=True)


# ------------------------------------------------------------------------------------------------------------ merge
def gmm_cut(x, seed=0):
    """Two-component Gaussian mixture on x: BIC of 1 vs 2 components and the point between the two means where the
    posterior crosses 0.5. Returns (cut, bic1, bic2, means)."""
    from sklearn.mixture import GaussianMixture
    x = np.asarray(x, float)[:, None]
    g1 = GaussianMixture(1, random_state=seed).fit(x)
    g2 = GaussianMixture(2, random_state=seed, n_init=5).fit(x)
    mu = np.sort(g2.means_.ravel())
    grid = np.linspace(mu[0], mu[1], 2001)[:, None]
    post = g2.predict_proba(grid)[:, np.argmax(g2.means_.ravel())]
    cut = float(grid[np.argmin(np.abs(post - 0.5)), 0])
    return cut, float(g1.bic(x)), float(g2.bic(x)), mu


def call_patterns(R, d_cut, s_cut):
    """packets: share of the compartment's DCVs in packets >= s_cut. The rest: continuous when DCVs per um >= 10^d_cut,
    else sparse. Packets come first: a low-density compartment whose DCVs sit in packets is a packet pattern (the
    figure 3(d) PN's dendrite, 49% in 13 packets at 0.35 per um, would be called sparse if density were tested first)."""
    dens = np.log10(R.density.clip(lower=1e-4))
    sh = R.uni_share.fillna(0)
    return np.where(sh >= s_cut, "packets", np.where(dens >= d_cut, "continuous", "sparse"))


def agreement(df, key, label, n_perm=1000, seed=7):
    """Share of within-group neuron pairs with the same label, against labels shuffled across neurons."""
    k = pd.factorize(df[key])[0]
    lab = pd.factorize(df[label])[0]
    nl = lab.max() + 1
    gs = np.bincount(k)
    tot = (gs * (gs - 1)).sum()

    def stat(l_):
        vc = np.bincount(k * nl + l_, minlength=(k.max() + 1) * nl)
        return (vc * (vc - 1)).sum() / tot if tot else np.nan
    obs = stat(lab)
    rng = np.random.default_rng(seed)
    perm = np.array([stat(rng.permutation(lab)) for _ in range(n_perm)])
    return obs, float(np.mean(perm)), float((1 + (perm >= obs).sum()) / (n_perm + 1))


def merge(out):
    """Merge the array, call each compartment's pattern on the off-synapse pool, and write the small tables in data/derived."""
    from scipy.stats import wilcoxon, spearmanr
    rows = pd.concat([pd.read_csv(f, dtype={"root_783": str}) for f in sorted(glob.glob(os.path.join(out, "rows_task*.csv")))])
    packs = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(out, "packets_task*.parquet")))])
    meta = pd.read_feather(META, columns=["fafb_783_id", "cell_type", "side", "super_class"])
    meta["root_783"] = meta.fafb_783_id.astype(str)
    rows = rows.merge(meta.drop(columns="fafb_783_id"), on="root_783", how="left")
    print("status:", rows.drop_duplicates("root_783").status.value_counts().to_dict())
    R = rows[rows.status == "ok"].copy()
    R["log10_density"] = np.log10(R.density.clip(lower=1e-4))
    sm = []                                                   # summary rows: (section, key, value, note)

    def put(sec, key, val, note=""):
        sm.append(dict(section=sec, key=key, value=val, note=note))
    # thresholds: two-component mixtures on the off-synapse pool, compartments with >= MIN_N DCVs, all compartments pooled
    F = R[(R.pool == "off") & (R.n >= MIN_N)]
    s_cut, b1, b2, mu = gmm_cut(F.uni_share)
    put("threshold", "packet_share_cut", s_cut, f"2-component GMM on share of off-synapse NP-DCVs in packets; BIC 1 comp "
        f"{b1:.0f}, 2 comp {b2:.0f}; means {mu[0]:.2f}, {mu[1]:.2f}")
    F0 = F[F.uni_share.fillna(0) < s_cut]                     # the density cut splits only what is not a packet pattern
    d_cut, b1, b2, mu = gmm_cut(F0.log10_density)
    put("threshold", "log10_density_cut", d_cut, f"2-component GMM on log10 off-synapse NP-DCVs per um, compartments below "
        f"the packet cut (n {len(F0)}); BIC 1 comp {b1:.0f}, 2 comp {b2:.0f}; means {mu[0]:.2f}, {mu[1]:.2f}")
    print(f"cuts: log10 density {d_cut:.3f} ({10 ** d_cut:.3f} per um), packet share {s_cut:.3f}")
    R["pattern"] = call_patterns(R, d_cut, s_cut)
    R.loc[(R.n < MIN_N) & (R.log10_density >= d_cut), "pattern"] = "too few"   # dense but too short a compartment to scan
    # internal checks: pair correlation and gap CV by pattern (justify, not reported as results)
    for (pool, pat), g in R[R.n >= MIN_N].groupby(["pool", "pattern"]):
        put("check", f"{pool}_{pat}_median_g0", float(g.g0.median()), "pair correlation, 0-0.5 um, observed / uniform")
        put("check", f"{pool}_{pat}_median_cv_ratio", float(g.cv_ratio.median()), "gap CV / same on uniform placements")
        put("check", f"{pool}_{pat}_n", len(g))
    # shares by compartment, both pools
    for pool in ("off", "all"):
        X = R[(R.pool == pool) & (R.pattern != "too few")]
        for comp, g in list(X.groupby("comp")) + [("all compartments", X)]:
            vc = g.pattern.value_counts(normalize=True)
            for pat in ("packets", "continuous", "sparse"):
                put(f"share_{pool}", f"{comp}|{pat}", float(vc.get(pat, 0.0)), f"n compartments {len(g)}")
    # neuron level: share of the off-synapse pool in packets, observed against the same rule on null placements
    for pool in ("off", "all"):
        X = R[R.pool == pool]
        nl = X.groupby("root_783").apply(lambda g: pd.Series(dict(
            n=g.n.sum(), obs=(g.uni_share.fillna(0) * g.n).sum() / max(g.n.sum(), 1),
            null=(g.uni_null_share.fillna(0) * g.n).sum() / max(g.n.sum(), 1),
            cal=(g.cal_share.fillna(0) * g.n).sum() / max(g.n.sum(), 1),
            cal_null=(g.cal_null_share.fillna(0) * g.n).sum() / max(g.n.sum(), 1))), include_groups=False)
        w = wilcoxon(nl.obs - nl.null)
        put(f"neuron_{pool}", "median_share_in_packets", float(nl.obs.median()), f"n neurons {len(nl)}")
        put(f"neuron_{pool}", "median_share_null", float(nl.null.median()), f"mean {nl.null.mean():.4f}; same rule on 3 "
            f"uniform placements; Wilcoxon obs vs null P {w.pvalue:.2g}")
        put(f"neuron_{pool}", "median_share_cal", float(nl.cal.median()), f"calibre null; its own null share median "
            f"{nl.cal_null.median():.3f}")
        put(f"neuron_{pool}", "frac_neurons_with_packet", float((nl.obs > 0).mean()))
    # packet descriptors (off pool, uniform)
    K = packs[(packs.null == "uni") & (packs.pool == "off")]
    for comp, g in list(K.groupby("comp")) + [("all compartments", K)]:
        put("packet_off", f"{comp}|dcv_per_packet", float(g.n_dcv.median()), f"IQR {g.n_dcv.quantile(.25):.0f}-"
            f"{g.n_dcv.quantile(.75):.0f}; n packets {len(g)}")
        put("packet_off", f"{comp}|extent_um", float(g.extent_um.median()), f"IQR {g.extent_um.quantile(.25):.2f}-"
            f"{g.extent_um.quantile(.75):.2f}")
        put("packet_off", f"{comp}|gap_um", float(g.gap_um.median()), "path distance to the nearest other packet centre")
    # varicosity: packets vs matched cable positions, per neuron medians, paired Wilcoxon
    for pool in ("off", "all"):
        V = packs[(packs.pool == pool) & packs.null.isin(["uni", "matched"]) & packs.rel.notna()]
        for comp, g in list(V.groupby("comp")) + [("all compartments", V)]:
            m = g.groupby(["root_783", "null"]).agg(rel=("rel", "median"), rel_swc=("rel_swc", "median"),
                                                    locmax=("locmax", "mean"), pre_per_um=("pre_per_um", "median"))
            m = m.unstack("null").dropna()                    # locmax: share of packets (or matched sites) at a radius peak
            if len(m) < 10:
                continue
            for v in ("rel", "rel_swc", "locmax", "pre_per_um"):
                a_, b_ = m[(v, "uni")], m[(v, "matched")]
                put(f"varicosity_{pool}", f"{comp}|{v}", float(a_.median()),
                    f"matched {b_.median():.3f}; neurons {len(m)}; packet > matched in {(a_ > b_).mean():.2f}; "
                    f"Wilcoxon P {wilcoxon(a_ - b_).pvalue:.2g}")
    # reproducibility, off pool, per compartment: within type, and left vs right
    X = R[(R.pool == "off") & (R.pattern != "too few") & R.cell_type.notna()]
    for comp, g in X.groupby("comp"):
        o, e, p = agreement(g, "cell_type", "pattern")
        put("repro", f"{comp}|within_type", o, f"shuffled {e:.3f}; permutation P {p:.3g}; neurons {len(g)}, "
            f"types with >= 2 {int((g.cell_type.value_counts() >= 2).sum())}")
        lr = g[g.side.isin(["left", "right"])]
        tm = lr.groupby(["cell_type", "side"]).agg(sh=("uni_share", "median"),
                                                   pat=("pattern", lambda x: x.value_counts().index[0])).unstack("side").dropna()
        if len(tm) >= 10:
            rho, pr = spearmanr(tm[("sh", "left")], tm[("sh", "right")])
            same = float((tm[("pat", "left")] == tm[("pat", "right")]).mean())
            rng = np.random.default_rng(3)
            perm = [float((tm[("pat", "left")].values == rng.permutation(tm[("pat", "right")].values)).mean())
                    for _ in range(1000)]
            put("repro", f"{comp}|left_right", same, f"types {len(tm)}; shuffled {np.mean(perm):.3f}; permutation P "
                f"{(1 + sum(q >= same for q in perm)) / 1001:.3g}; Spearman of type-median packet share L vs R "
                f"{rho:.2f}, P {pr:.2g}")
    # one exemplar per pattern, primary neurite + linker, chosen by rule: >= 30 off-synapse NP-DCVs, nearest the pattern's
    # median in (log10 density, share in packets), each axis scaled by its cohort SD
    E = R[(R.pool == "off") & (R.comp == "pnl") & (R.n >= 30)].copy()
    sd = E[["log10_density", "uni_share"]].std()
    ex = []
    for pat, g in E.groupby("pattern"):
        med = g[["log10_density", "uni_share"]].median()
        dist = (((g[["log10_density", "uni_share"]] - med) / sd) ** 2).sum(axis=1)
        ex.append(g.loc[dist.idxmin(), ["root_783", "cell_type", "pattern", "n", "density", "uni_share"]])
        put("exemplar", pat, g.loc[dist.idxmin(), "root_783"], f"{g.loc[dist.idxmin(), 'cell_type']}; rule: pnl, >= 30 "
            "off-synapse NP-DCVs, nearest the pattern median in SD-scaled (log10 density, packet share)")
    S = pd.DataFrame(sm)
    print(S.to_string(index=False, max_colwidth=140))
    keep_cols = ["root_783", "cell_type", "side", "super_class", "comp", "pool", "n", "cable_um", "density", "pattern",
                 "uni_n_packets", "uni_share", "uni_null_share", "uni_p_top", "uni_dcv_per_packet", "uni_extent_um",
                 "uni_gap_um", "cal_n_packets", "cal_share", "cal_null_share", "g0", "bunch_um", "cv", "cv_null",
                 "cv_ratio", "moved_frac"]
    R[keep_cols].to_csv(os.path.join(out, "dcv_packets_per_compartment.csv.gz"), index=False, float_format="%.4g")
    S.to_csv(os.path.join(out, "dcv_packets_summary.csv"), index=False)
    print(f"{R.root_783.nunique()} neurons, {len(R)} rows, {len(packs)} packet rows")


def export(out):
    """Exemplar tables for the panel: every exemplar's DCVs and packets (off-synapse pool, uniform null), with path distance
    from the soma, and the cohort tables, gathered into OUT/export."""
    det = os.path.join(out, "ex", "detail")
    E = os.path.join(out, "export")
    os.makedirs(E, exist_ok=True)
    dd, pk, cb, pr = [], [], [], []
    for f in sorted(glob.glob(os.path.join(det, "*_cable.csv.gz"))):
        rid = os.path.basename(f).split("_")[0]
        cab = pd.read_csv(f)
        k = cab[cab.keep].assign(comp=lambda x: x.lab.map({4: "pnl", 7: "pnl", 2: "axon", 3: "dendrite"})).dropna(subset=["comp"])
        cb.append(k.groupby("comp").agg(geo_lo=("geo", "min"), geo_hi=("geo", "max"), cable_um=("len", "sum"))
                  .reset_index().assign(root_783=rid))
        d0 = pd.read_csv(os.path.join(det, f"{rid}_dcv.csv.gz"))
        d = d0[d0.pool == "off"].assign(root_783=rid)
        # render table: every arbour NP-DCV (the `all` pool) with x, y, z; off = in the off-synapse pool; packet = the
        # off-pool packet (uniform null) whose ball holds its piece, -1 if none
        r_ = d0[d0.pool == "all"][["comp", "dcv", "x", "y", "z"]].assign(root_783=rid)
        r_["off"] = r_.dcv.isin(set(d.dcv))
        r_["packet"] = -1
        pf = os.path.join(det, f"{rid}_packets.csv.gz")
        if os.path.exists(pf):
            q = pd.read_csv(pf)
            q = q[q.pool == "off"].merge(cab[["piece", "geo"]], on="piece")
            occ = q.merge(d.groupby("piece").size().rename("n").reset_index(), on="piece")   # pieces holding a DCV
            sp = occ.groupby(["comp", "packet"]).agg(geo_lo=("geo", "min"), geo_hi=("geo", "max"), n_dcv=("n", "sum"))
            pk.append(sp.reset_index().assign(root_783=rid))
            mem = d.merge(q[["comp", "piece", "packet"]], on=["comp", "piece"])              # off DCVs inside a packet ball
            # on dcv alone: an off DCV moved to the nearest eligible piece can sit in another compartment than in `all`
            r_ = r_.merge(mem[["dcv", "packet"]].rename(columns={"packet": "pk"}), on="dcv", how="left")
            r_["packet"] = r_.pk.fillna(-1).astype(int)
            r_ = r_.drop(columns="pk")
        dd.append(r_[["root_783", "comp", "dcv", "x", "y", "z", "off", "packet"]])
        pre_ = pd.read_csv(os.path.join(det, f"{rid}_pre.csv.gz")).assign(root_783=rid)
        pr.append(pre_[["root_783", "x", "y", "z"]])
    pd.concat(dd).to_csv(os.path.join(E, "dcv_packets_exemplar_dcv.csv.gz"), index=False, float_format="%.9g")
    pd.concat(pr).to_csv(os.path.join(E, "dcv_packets_exemplar_pre.csv.gz"), index=False, float_format="%.9g")
    pd.concat(pk).to_csv(os.path.join(E, "dcv_packets_exemplar_packets.csv"), index=False, float_format="%.4g")
    pd.concat(cb).to_csv(os.path.join(E, "dcv_packets_exemplar_cable.csv"), index=False, float_format="%.4g")
    ex = pd.read_csv(os.path.join(out, "ex", "rows_exemplars.csv"), dtype={"root_783": str})
    ex.to_csv(os.path.join(E, "dcv_packets_exemplar_rows.csv"), index=False, float_format="%.4g")
    for f in ("dcv_packets_per_compartment.csv.gz", "dcv_packets_summary.csv"):
        os.system(f"cp {os.path.join(out, 'cohort', f)} {E}/")
    print(f"export: {E}")


N200_COLS = ["root_783", "status", "comp", "n", "uni_n_packets", "uni_share", "uni_null_share", "cal_share", "cal_null_share"]


def export_n200(out):
    """Fixed-N sensitivity table (the scan on SUBSAMPLE random off-synapse NP-DCVs per neuron; R/process/build_packet_shares.R
    share_n200 columns): the off-pool rows of OUT/fixn200/rows_task*.csv, and one status row for each neuron the fixed-N scan
    did not score (fewer than N off-synapse NP-DCVs, or an error). Written to OUT/export_n200/, with the count of every status."""
    fs = sorted(glob.glob(os.path.join(out, "fixn200", "rows_task*.csv")))
    if not fs:
        sys.exit(f"export_n200: no rows_task*.csv in {out}/fixn200 (run --subsample 200 --task K --of N first)")
    R = pd.concat([pd.read_csv(f, dtype={"root_783": str}) for f in fs])
    ok = R[(R.status == "ok") & (R.pool == "off")]
    bad = R[R.status != "ok"].drop_duplicates("root_783")
    both = set(ok.root_783) & set(bad.root_783)
    if both:
        sys.exit(f"export_n200: {len(both)} neurons carry both scored rows and a status row")
    T = pd.concat([ok, bad]).reindex(columns=N200_COLS)
    E = os.path.join(out, "export_n200")
    os.makedirs(E, exist_ok=True)
    f = os.path.join(E, "dcv_packets_n200_per_compartment.csv.gz")
    T.to_csv(f, index=False, float_format="%.4g")
    print(f"export_n200: {len(fs)} task files, {R.root_783.nunique()} neurons ({ok.root_783.nunique()} scored), {len(T)} rows -> {f}")
    print("status:", R.drop_duplicates("root_783").status.value_counts().to_dict())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", nargs="*")
    ap.add_argument("--task", type=int)
    ap.add_argument("--of", type=int)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stage", default="score", choices=["score", "merge", "export", "export_n200"])
    ap.add_argument("--subsample", type=int, default=0, help="score each neuron on this many random off-synapse DCVs (0: all)")
    a = ap.parse_args()
    global SUBSAMPLE
    SUBSAMPLE = a.subsample
    if a.stage == "merge":
        merge(a.out)
        return
    if a.stage == "export":
        export(a.out)
        return
    if a.stage == "export_n200":
        export_n200(a.out)
        return
    if a.ids:
        run(a.ids, a.out, "exemplars", detail_ids=set(a.ids))
    else:
        ids = cohort()
        ids = ids[a.task::a.of]
        run(ids, a.out, f"task{a.task:03d}")


if __name__ == "__main__":
    main()
