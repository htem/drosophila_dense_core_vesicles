#!/usr/bin/env python3
"""primary_neurite_clumpfree.py -- a packet-caller-free clumping index for NP-DCVs on the primary neurite (figure 3 row 2 f).

ASB 2026-11-10: f must rest on the NP-DCV positions themselves, not on the packet caller. Per neuron (primary neurite,
neurite_trunk X_pn 0.03, s from the soma edge 0 to L):
  VMR      variance-to-mean ratio of NP-DCV counts in 1-um bins over [0, L] (1 = Poisson-like; > 1 = clumped).
  null     B = 100 shuffles that keep the neuron's NP-DCV count in each 10-um block of the neurite (so the soma-to-arbour
           profile shown by the survey raster is kept) and place each NP-DCV on a cable piece of that block with
           probability proportional to its cross-section x length (pi r^2 len, SWC radius; caliber-weighted), uniform
           within the piece.
  clump    log2(VMR / mean null VMR): 0 = as clumped as caliber-weighted chance at the 10-um scale, 1 = twice.
  p_clump  share of shuffles with VMR >= observed.
Inputs: cable and NP-DCV tables of the primary-neurite measure (data/cache/primary_neurite/<ds>/trunk_{cable,dcv}_<ds>.parquet;
the >= 30 cohort run), restricted to the DCV-rich profile neurons (pn_profiles_rich_neurons.csv), the survey preview's set. Output data/derived/neurite_trunk/pn_clumpfree_<ds>.csv.

  python python/presynapse/primary_neurite_clumpfree.py fafb|banc
"""
import sys

import numpy as np
import pandas as pd

B = 100
BLOCK_UM = 10.0
BIN_UM = 1.0
SEED = 20261110


def one(s, cab, rng):
    L = float(cab.s_um.max() + cab.len_um.iloc[-1] / 2)
    nb = max(int(np.floor(L / BIN_UM)), 2)
    edges = np.linspace(0, nb * BIN_UM, nb + 1)
    s = s[(s >= 0) & (s < edges[-1])]
    if len(s) < 5:
        return None
    vmr = lambda x: (lambda c: c.var() / c.mean() if c.mean() > 0 else np.nan)(np.histogram(x, edges)[0])
    obs = vmr(s)
    order = np.argsort(cab.s_um.to_numpy(), kind="stable")
    cs, cl = cab.s_um.to_numpy()[order], cab.len_um.to_numpy()[order]
    r = cab.radius_swc.to_numpy(float)[order]
    r = np.where(np.isfinite(r) & (r > 0), r, np.nanmedian(r[r > 0]) if np.any(r > 0) else 1.0)
    w = np.pi * r ** 2 * cl
    blk_c = np.floor(cs / BLOCK_UM).astype(int)
    blk_s = np.minimum(np.floor(s / BLOCK_UM).astype(int), blk_c.max())
    # per block: piece range [lo, hi) and cumulative weight (pieces sorted by s, so a block is contiguous)
    lo = np.searchsorted(blk_c, np.arange(blk_c.max() + 1), "left"); hi = np.searchsorted(blk_c, np.arange(blk_c.max() + 1), "right")
    cw = np.cumsum(w)
    base = np.where(lo > 0, cw[np.maximum(lo - 1, 0)], 0.0); tot = np.where(hi > lo, cw[np.maximum(hi - 1, 0)] - base, 0.0)
    bs = blk_s[np.newaxis, :].repeat(B, 0)
    empty = tot[bs] <= 0                                         # an NP-DCV block without cable: anywhere on the neurite
    u = rng.random(bs.shape)
    target = np.where(empty, u * cw[-1], base[bs] + u * tot[bs])
    pick = np.minimum(np.searchsorted(cw, target, "right"), len(cw) - 1)
    xs = cs[pick] + (rng.random(bs.shape) - 0.5) * cl[pick]
    cnt = np.stack([np.histogram(x, edges)[0] for x in xs])
    mu = cnt.mean(1); null = np.where(mu > 0, cnt.var(1) / np.where(mu > 0, mu, 1), np.nan)
    m = np.nanmean(null)
    return dict(n=len(s), L=L, vmr=obs, vmr_null=m, clump=np.log2(obs / m) if m > 0 and obs > 0 else np.nan,
                p_clump=float(np.mean(null >= obs)))


def main(ds):
    C = f"data/cache/primary_neurite/{ds}"
    cab = pd.read_parquet(f"{C}/trunk_cable_{ds}.parquet", columns=["id", "s_um", "len_um", "radius_swc"])
    dcv = pd.read_parquet(f"{C}/trunk_dcv_{ds}.parquet", columns=["id", "s_um"])
    cab["id"] = cab.id.astype(str); dcv["id"] = dcv.id.astype(str)
    ids = set(pd.read_csv("data/derived/neurite_trunk/pn_profiles_rich_neurons.csv", dtype={"id": str}).query("dataset == @ds").id)
    dcv = dcv[dcv.id.isin(ids)]; cab = cab[cab.id.isin(ids)]                 # the survey / profile neurons (DCV-rich preview)
    D = {k: g.s_um.to_numpy() for k, g in dcv.groupby("id")}
    rng = np.random.default_rng(SEED)
    rows = []
    for k, (rid, g) in enumerate(cab.sort_values(["id", "s_um"]).groupby("id", sort=False)):
        if rid not in D:
            continue
        r = one(D[rid], g.reset_index(drop=True), rng)
        if r:
            rows.append(dict(id=rid, **r))
        if (k + 1) % 2000 == 0:
            print(ds, k + 1, flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(f"data/derived/neurite_trunk/pn_clumpfree_{ds}.csv", index=False, float_format="%.5g")
    print(ds, len(out), "neurons; clump median", round(out.clump.median(), 3), "; share p_clump < 0.05",
          round((out.p_clump < 0.05).mean(), 3), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
