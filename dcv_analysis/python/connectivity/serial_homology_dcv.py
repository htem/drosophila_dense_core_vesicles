#!/usr/bin/env python3
"""Do serially homologous neurons have similar soma DCV phenotypes and neuropeptide-gene profiles?

ASB 2026-10-19, prompted by Marin et al. 2026 (bioRxiv 10.64898/2026.10.13.758796), whose Table 1
matches 35 brain hemilineages (itoleeHl) to nerve-cord hemilineages (trumanHl) with an evidence
score out of 21 (transcribed at data/reference/literature/marin2026_table1_serial_homology.csv). This is a
direct question about serial homology. It is NOT the dropped Figure S7 "same hemilineage => similar
DCV composition" test and should not be framed as such.

TWO LEVELS
  A. Within the nerve cord, across neuromeres. Serial homologues = (i) the same BANC cell type in
     different neuromeres (BANC VNC types are MANC types; ~1/3 of them repeat across segments) and
     (ii) the same hemilineage in different neuromeres. BANC has no MCNS serial-set field, so (i)
     is the finest serial unit available.
  B. Brain <-> nerve cord, using the Table 1 pairs (the 3 "primary" rows are dropped: BANC's
     "primary" brain label is not a hemilineage).

DCV READOUTS (BANC soma; production 15 appearance kinds)
  density   log10 NP-kind DCV density (density_np, kind_filtered_density_bancsoma.csv.gz),
            floored at 0.5 per um3 (282 of 152,120 somata are 0).
  DCV-rich  density_np at or above the 76th percentile of BANC somata, as
            R/figures/panels_figure2_np_specificity.R (removed in aeac5733bf).
  NP mix    composition over the 10 NP kinds. banc_kind15_composition.csv.gz is in Figure 2
            DISPLAY order (verified here column-by-column against banc_kind_A_composition.csv.gz:
            display 10-14 = internal 14, 13, 10, 7, 3, the internal non-NP set of
            class_nonnp_test.csv), so NP = k0..k9 of this file. A neuron's mix is measured only if it
            is DCV-rich with >= 100 NP-kind DCVs (the Figure 2i-j rule). Dissimilarity = Jensen-
            Shannon distance (base 2, sqrt), as Figure 2j.

GENES (Cachero et al. 2026 nerve-cord atlas)
  A. Hemilineage x neuromere units (T1, T2, T3, A) of data/single_cell/cachero_unit_pseudobulk_fine.
     csv.gz (mature cells, all stages; the 106 units of the gene-size track), >= 50 mature cells.
     Profile = log1p(mean cp10k) of the 52-gene precursor panel (data/reference/np_gene_panel.csv), each
     gene z-scored across units; unit similarity = Pearson r between profiles. Control: 1,000
     random 52-gene sets matched on expression level (20 bins of mean log1p cp10k).
  B. The loom's 6 hAPF samples carry gnathal cells (soma_neuromere LB / MX / MD / GNG) that Cachero
     assigned to VNC hemilineage trajectories (Marin Figure 3A). Stage-6 pseudobulk, same profile
     and control. CIRCULAR by construction (the labels were given by transcriptome co-clustering),
     so it is descriptive only.

INFERENCE. Pair categories are reported as medians over sampled neuron pairs (descriptive; pairs
are not independent). Tests are at unit level: level A shuffles hemilineage labels among units
within each neuromere (preserving the number of same-label cross-neuromere pairs); level B draws a
random nerve-cord partner for every Table 1 row.

Outputs (data/derived/)
  serial_homology_pairs_neuron.csv      per category: n pairs, median |dlog10 density|, median JS
  serial_homology_pairs_neuron_draws.csv.gz  the sampled pairs (for the R panel)
  serial_homology_units_vnc.csv         hemilineage x neuromere units (DCV)
  serial_homology_levelA_tests.csv      unit-level tests, DCV and genes
  serial_homology_levelB_rows.csv       per Table 1 row: homologue dissimilarity and its rank
  serial_homology_levelB_tests.csv      level B summary tests
  serial_homology_genes_units.csv       gene units used, n cells
  serial_homology_genes_gng.csv         level B gene arm (provisional, circular)
  serial_homology_stats.json
Run: python python/connectivity/serial_homology_dcv.py
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import json
import os
import sys

import h5py
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.chdir(REPO)
sys.path.insert(0, os.path.join(REPO, "python"))
from single_cell.build_single_cell_np_tables import panel_aliases, resolve_gene_symbols, singlecell_root  # noqa: E402

OUT = "data/derived/single_cell"
RICH_PCT, MIN_NP, DENS_FLOOR = 0.76, 100, 0.5
MIN_UNIT, MIN_UNIT_COMP, MIN_CELLS = 10, 5, 50
CAP_TYPE, N_RAND, N_PERM, N_GENESETS = 20, 40000, 10000, 1000
NPK = [f"k{i}" for i in range(10)]
KC = [f"k{i}" for i in range(15)]
rng = np.random.default_rng(20261019)


# ---------------------------------------------------------------- neuron table
def load_neurons() -> pd.DataFrame:
    """BANC somata with NP-kind density, DCV-rich flag, NP-kind mix and labels; checks kind display order."""
    a = pd.read_csv("data/derived/dcv_appearance/banc_kind_A_composition.csv.gz", dtype={"nucleus_id": str})
    k = pd.read_csv("data/derived/dcv_appearance/banc_kind15_composition.csv.gz", dtype={"nucleus_id": str})
    assert (k[KC].sum(axis=1) == k.n_det).all()
    # verify display order: display 10-14 must be internal 14, 13, 10, 7, 3 (internal non-NP)
    nn = pd.read_csv("data/derived/dcv_appearance/class_nonnp_test.csv")
    internal_nonnp = set(nn.discovered_class[nn.non_np.astype(bool)])
    chk = a.merge(k, on="nucleus_id", suffixes=("_a", "_d"))
    disp2int = {}
    for j in range(15):
        hit = [i for i in range(15) if (chk[f"k{i}_a"] == chk[f"k{j}_d"]).all()]
        assert len(hit) == 1, f"display k{j} matched {hit}"
        disp2int[j] = hit[0]
    assert {disp2int[j] for j in range(10, 15)} == internal_nonnp == {3, 7, 10, 13, 14}, disp2int
    d = pd.read_csv("data/derived/dcv_appearance/kind_filtered_density_bancsoma.csv.gz", dtype={"nucleus_id": str},
                    usecols=["nucleus_id", "density_np", "vol_um3"]).drop_duplicates("nucleus_id")
    m = k.merge(d, on="nucleus_id")
    m["rich"] = (m.density_np.rank(method="min") - 1) / (len(m) - 1) >= RICH_PCT  # dplyr::percent_rank
    m["n_np"] = m[NPK].sum(axis=1)
    m["comp_ok"] = m.rich & (m.n_np >= MIN_NP)
    m["logd"] = np.log10(np.maximum(m.density_np, DENS_FLOOR))
    P = m[NPK].to_numpy(float)
    P = P / np.maximum(P.sum(1, keepdims=True), 1)
    m[[c + "_p" for c in NPK]] = P

    ann = pd.read_feather("data/banc/banc_888_annotations_cache.feather")
    ann["nid"] = ann.nucleus_id.astype("string").str.extract(r"^(\d+)")[0]
    ann = ann[ann.nid.notna()].copy()
    keys = ["region", "hemilineage", "neuromere", "cell_type"]
    nconf = ann.groupby("nid")[keys].nunique(dropna=False).max(axis=1)
    bad = set(nconf.index[nconf > 1])
    ann = ann[~ann.nid.isin(bad)].drop_duplicates("nid")
    xyz = ann.root_position_nm.str.split(",", expand=True).astype(float) / 1000.0
    ann[["x", "y", "z"]] = xyz.to_numpy()
    j = m.merge(ann[["nid"] + keys + ["side", "x", "y", "z"]], left_on="nucleus_id", right_on="nid")
    j["nmr4"] = np.where(j.neuromere.fillna("").str.startswith("A"), "A", j.neuromere)
    j.attrs["n_label_conflicts"] = len(bad)
    j.attrs["rich_threshold"] = float(m.density_np[m.rich].min())
    return j


def js_rows(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Row-wise Jensen-Shannon distance (base 2, sqrt) between compositions P and Q."""
    M = (P + Q) / 2
    def kl(X):
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(X > 0, X * np.log2(X / M), 0.0)
        return t.sum(1)
    return np.sqrt(np.clip((kl(P) + kl(Q)) / 2, 0, None))


# ---------------------------------------------------------------- level A, neuron pairs
def level_a_pairs(v: pd.DataFrame, metric: str) -> pd.DataFrame:
    """Sample neuron pairs in VNC population `v` and label their serial relation."""
    v = v.reset_index(drop=True)
    ct, hl, nm = v.cell_type.to_numpy(), v.hemilineage.to_numpy(), v.neuromere.to_numpy()
    out = []
    # same type: every pair, capped per type and per same/different-neuromere
    for t, ii in v.groupby("cell_type").indices.items():
        if len(ii) < 2:
            continue
        a, b = np.triu_indices(len(ii), 1)
        a, b = ii[a], ii[b]
        for same in (True, False):
            s = (nm[a] == nm[b]) == same
            aa, bb = a[s], b[s]
            if len(aa) > CAP_TYPE:
                pick = rng.choice(len(aa), CAP_TYPE, replace=False); aa, bb = aa[pick], bb[pick]
            out.append(pd.DataFrame({"i": aa, "j": bb}))
    # same hemilineage, uniform over within-hemilineage pairs
    g = v.groupby("hemilineage").indices
    hls = list(g); w = np.array([len(g[h]) * (len(g[h]) - 1) for h in hls], float)
    hpick = rng.choice(len(hls), N_RAND * 2, p=w / w.sum())
    ia, ib = [], []
    for h in np.unique(hpick):
        n = (hpick == h).sum(); mem = g[hls[h]]
        ia.append(rng.choice(mem, n)); ib.append(rng.choice(mem, n))
    out.append(pd.DataFrame({"i": np.concatenate(ia), "j": np.concatenate(ib)}))
    # different hemilineage, uniform
    out.append(pd.DataFrame({"i": rng.integers(0, len(v), N_RAND * 2), "j": rng.integers(0, len(v), N_RAND * 2)}))
    p = pd.concat(out, ignore_index=True)
    p = p[p.i != p.j].drop_duplicates()
    i, j = p.i.to_numpy(), p.j.to_numpy()
    st, sh, sn = ct[i] == ct[j], hl[i] == hl[j], nm[i] == nm[j]
    cat = np.select([st & sn, st & ~sn, ~st & sh & sn, ~st & sh & ~sn, ~sh & sn, ~sh & ~sn],
                    ["same type, same neuromere", "same type, other neuromere (serial)",
                     "same hemilineage, same neuromere", "same hemilineage, other neuromere (serial)",
                     "other hemilineage, same neuromere", "other hemilineage, other neuromere"], "x")
    p["category"] = cat
    # cap the random categories at N_RAND each
    parts = []
    for c, q in p.groupby("category"):
        if c.startswith(("same hemi", "other")) and len(q) > N_RAND:
            q = q.sample(N_RAND, random_state=1)
        parts.append(q)
    p = pd.concat(parts)
    p = p[p.category != "x"]
    i, j = p.i.to_numpy(), p.j.to_numpy()
    p["dist_um"] = np.sqrt(((v[["x", "y", "z"]].to_numpy()[i] - v[["x", "y", "z"]].to_numpy()[j]) ** 2).sum(1))
    n4 = v.nmr4.to_numpy()
    p["nmr_pair"] = ["-".join(sorted(t)) for t in zip(n4[i], n4[j])]
    p["hl_i"], p["hl_j"] = hl[i], hl[j]
    p["d_logd"] = np.abs(v.logd.to_numpy()[i] - v.logd.to_numpy()[j])
    p["rich_i"], p["rich_j"] = v.rich.to_numpy()[i], v.rich.to_numpy()[j]
    if metric == "js":
        P = v[[c + "_p" for c in NPK]].to_numpy()
        p["js"] = js_rows(P[i], P[j])
    p["metric_pop"] = metric
    p["level"] = "A"
    return p.drop(columns=["i", "j"])


def matched_baseline(p: pd.DataFrame, col: str, focal: str, base: str) -> float:
    """Median of `base` pairs reweighted to `focal`'s joint distribution of neuromere pair and
    soma-distance decile."""
    f, b = p[p.category == focal], p[p.category == base].copy()
    edges = np.unique(np.quantile(f.dist_um, np.linspace(0, 1, 11)))
    fb = pd.cut(f.dist_um, edges, include_lowest=True); bb = pd.cut(b.dist_um, edges, include_lowest=True)
    ft = pd.crosstab(f.nmr_pair, fb, normalize=True).stack()
    b["stratum"] = list(zip(b.nmr_pair, bb))
    bt = b.groupby("stratum").size() / len(b)
    wmap = {k: ft.get(k, 0) / bt[k] for k in bt.index if bt[k] > 0}
    w = b.stratum.map(wmap).fillna(0).to_numpy()
    if w.sum() == 0:
        return np.nan
    x = b[col].to_numpy(); o = np.argsort(x); cw = np.cumsum(w[o]) / w.sum()
    return float(x[o][np.searchsorted(cw, 0.5)])


# ---------------------------------------------------------------- units
def unit_table(df: pd.DataFrame, key: str) -> pd.DataFrame:
    """Per unit of `key` (>= MIN_UNIT neurons): median log density, DCV-rich share, mean NP-kind mix."""
    rows = []
    for u, g in df.groupby(key):
        if len(g) < MIN_UNIT:
            continue
        c = g[g.comp_ok]
        r = {"unit": u, "n": len(g), "med_logd": g.logd.median(), "frac_rich": g.rich.mean(),
             "n_rich": int(g.rich.sum()), "n_comp": len(c)}
        mix = c[[x + "_p" for x in NPK]].mean().to_numpy() if len(c) >= MIN_UNIT_COMP else np.full(10, np.nan)
        r.update({f"mix_{x}": y for x, y in zip(NPK, mix)})
        rows.append(r)
    return pd.DataFrame(rows)


def unit_perm_test(U: pd.DataFrame, D: np.ndarray, label: str, block: str, n_perm=N_PERM):
    """Mean dissimilarity over same-label, different-block unit pairs vs label shuffles within block.
    D: square dissimilarity (NaN = missing). Returns obs, null mean, p (one-sided, obs <= null)."""
    lab, blk = U[label].to_numpy(), U[block].to_numpy()
    iu = np.triu_indices(len(U), 1)
    dv = D[iu]; ok = np.isfinite(dv)
    cross = (blk[iu[0]] != blk[iu[1]]) & ok
    def stat(l):
        s = (l[iu[0]] == l[iu[1]]) & cross
        return dv[s].mean(), (~(l[iu[0]] == l[iu[1]]) & cross)
    obs, other = stat(lab)
    base = dv[other].mean()
    null = np.empty(n_perm)
    groups = [np.where(blk == b)[0] for b in np.unique(blk)]
    for k in range(n_perm):
        l = lab.copy()
        for gi in groups:
            l[gi] = rng.permutation(l[gi])
        null[k] = stat(l)[0]
    n_same = int(((lab[iu[0]] == lab[iu[1]]) & cross).sum())
    return {"n_pairs_same": n_same, "obs_same": obs, "obs_other": base, "null_mean": float(np.nanmean(null)),
            "p_one_sided": float((1 + np.sum(null <= obs)) / (n_perm + 1))}


def dmat_units(U: pd.DataFrame, what: str) -> np.ndarray:
    """Unit x unit dissimilarity: |d median log density| or JS distance of NP mixes (NaN if no mix)."""
    if what == "density":
        x = U.med_logd.to_numpy(); return np.abs(x[:, None] - x[None, :])
    M = U[[f"mix_{k}" for k in NPK]].to_numpy()
    n = len(U); D = np.full((n, n), np.nan)
    for a in range(n):
        D[a] = js_rows(np.repeat(M[a:a + 1], n, 0), M)
    D[~np.isfinite(M[:, 0])] = np.nan; D[:, ~np.isfinite(M[:, 0])] = np.nan
    return D


# ---------------------------------------------------------------- genes
def gene_profiles_levelA():
    """Hemilineage x neuromere pseudobulk (>= MIN_CELLS mature cells) -> (log1p cp10k, frac_pos, cell counts)."""
    pb = pd.read_csv("data/single_cell/cachero_unit_pseudobulk_fine.csv.gz")
    ncell = loom_unit_counts()
    X = pb.pivot(index="gene", columns="hemilineage", values="mean_cp10k")
    F = pb.pivot(index="gene", columns="hemilineage", values="frac_pos")
    units = [u for u in X.columns if ncell.get(u, 0) >= MIN_CELLS]
    X, F = X[units], F[units]
    keep = X.notna().all(1)
    return np.log1p(X[keep]), F[keep], ncell


_LOOM = None
def loom():
    """Open the Cachero loom once and cache (file handle, cell metadata, gene names)."""
    global _LOOM
    if _LOOM is None:
        L = os.path.join(singlecell_root(), "cachero_2026_et_al", "VNC.neurons.loom")
        f = h5py.File(L, "r"); ca = f["col_attrs"]
        dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])
        meta = pd.DataFrame({k: dec(ca[k]) for k in ["hemilineage", "soma_neuromere", "maturation", "Stage"]})
        meta["nUMI"] = np.asarray(ca["nUMI"][:], float)
        genes = np.array([g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]])
        _LOOM = (f, meta, genes)
    return _LOOM


def loom_unit_counts():
    """Mature-cell count per 'hemilineage|neuromere' unit in the loom."""
    _, meta, _ = loom()
    mm = meta[meta.maturation == "mature"]
    return (mm.hemilineage + "|" + mm.soma_neuromere).value_counts().to_dict()


def np_panel(genes) -> list[str]:
    """The 52 panel genes as spelled in `genes` (panel name, else its alt spelling)."""
    # The project gene-symbol rule: exact (panel name, then its `alt`), then a unique
    # case-insensitive match; anything else is named by the resolver and fails the assert below.
    p = pd.read_csv("data/reference/np_gene_panel.csv")
    res = resolve_gene_symbols(list(p.gene), list(genes), aliases=panel_aliases(),
                               context="Cachero pseudobulk, NP panel")
    out = list(res.values())
    assert len(out) == 52, len(out)
    return out


def zprof(L: pd.DataFrame) -> pd.DataFrame:
    """z-score each gene (row) across units, dropping constant genes."""
    s = L.std(1)
    L = L[s > 0]
    return L.sub(L.mean(1), axis=0).div(L.std(1), axis=0)


def matched_sets(L: pd.DataFrame, focal: list[str], n_sets: int, exclude: set[str]):
    """n_sets random gene sets matched to `focal` on expression level (20 quantile bins)."""
    mu = L.mean(1)
    bins = pd.qcut(mu.rank(method="first"), 20, labels=False)
    pool = {b: [g for g in bins.index[bins == b] if g not in exclude] for b in range(20)}
    fb = bins[focal].to_numpy()
    return [[pool[b][rng.integers(len(pool[b]))] for b in fb] for _ in range(n_sets)]


def corr_mat(Z: pd.DataFrame) -> np.ndarray:
    """Unit x unit Pearson correlation of z-scored profiles."""
    return np.corrcoef(Z.T.to_numpy())


# ---------------------------------------------------------------- main
def main():
    nr = load_neurons()
    S = {"n_label_conflict_nuclei_dropped": nr.attrs["n_label_conflicts"],
         "rich_threshold_density_np": nr.attrs["rich_threshold"]}
    vnc = nr[(nr.region == "ventral_nerve_cord") & nr.hemilineage.notna() & nr.neuromere.notna()]
    vt = vnc[vnc.cell_type.notna()]
    S["vnc_neurons_density"] = len(vt); S["vnc_neurons_comp"] = int(vt.comp_ok.sum())
    tn = vt.groupby("cell_type").neuromere.nunique()
    S["vnc_types"] = int(len(tn)); S["vnc_types_multi_neuromere"] = int((tn > 1).sum())
    S["vnc_types_multi_neuromere_neurons"] = int(vt.cell_type.isin(tn.index[tn > 1]).sum())

    # ---- level A neuron pairs
    pa_d = level_a_pairs(vt, "density")
    pa_j = level_a_pairs(vt[vt.comp_ok], "js")

    # ---- level B
    t1 = pd.read_csv("data/reference/literature/marin2026_table1_serial_homology.csv")
    t1 = t1[t1.itoleeHl != "primary"].copy()
    t1["vnc_hl"] = t1.trumanHl.str.replace(r"_put\d+$", "", regex=True)
    brain = nr[nr.region.isin(["central_brain", "optic_lobe"]) & nr.hemilineage.notna()].copy()
    brain["bhl"] = brain.hemilineage.replace({"LB0_anterior": "LB0", "LB0_posterior": "LB0"})
    brain = brain[brain.bhl.isin(set(t1.itoleeHl))]
    vall = nr[(nr.region == "ventral_nerve_cord") & nr.hemilineage.notna()].copy()
    UB = unit_table(brain, "bhl"); UV = unit_table(vall, "hemilineage")
    UV1 = unit_table(vall[vall.neuromere == "T1"], "hemilineage")

    rows = []
    for vlabel, UVx in (("all neuromeres", UV), ("T1 only", UV1)):
        for _, r in t1.iterrows():
            if r.itoleeHl not in set(UB.unit) or r.vnc_hl not in set(UVx.unit):
                continue
            b = UB[UB.unit == r.itoleeHl].iloc[0]
            for what in ("density", "np_mix"):
                if what == "density":
                    dv = np.abs(UVx.med_logd.to_numpy() - b.med_logd)
                else:
                    M = UVx[[f"mix_{k}" for k in NPK]].to_numpy()
                    bm = b[[f"mix_{k}" for k in NPK]].to_numpy(float)
                    if not np.isfinite(bm).all():
                        continue
                    dv = js_rows(np.repeat(bm[None], len(M), 0), M)
                ok = np.isfinite(dv); names = UVx.unit.to_numpy()
                hom = dv[names == r.vnc_hl][0]
                if not np.isfinite(hom):
                    continue
                others = dv[ok & (names != r.vnc_hl)]
                rows.append({"vnc_set": vlabel, "readout": what, "trumanHl": r.trumanHl, "itoleeHl": r.itoleeHl,
                             "ganglion": r.ganglion, "evidence_total": r.evidence_total, "vnc_hl": r.vnc_hl,
                             "brain_n": int(b.n), "brain_n_comp": int(b.n_comp),
                             "brain_med_density": 10 ** b.med_logd, "brain_frac_rich": b.frac_rich,
                             "vnc_n": int(UVx.n[names == r.vnc_hl].iloc[0]),
                             "vnc_med_density": 10 ** UVx.med_logd[names == r.vnc_hl].iloc[0],
                             "vnc_frac_rich": UVx.frac_rich[names == r.vnc_hl].iloc[0],
                             "dissim_homologue": hom, "dissim_other_median": float(np.median(others)),
                             "n_vnc_candidates": int(len(others) + 1),
                             "rank_pct": float((others < hom).mean())})
    RB = pd.DataFrame(rows)
    RB.to_csv(f"{OUT}/serial_homology_levelB_rows.csv", index=False)

    tb = []
    for (vs, what), g in RB.groupby(["vnc_set", "readout"]):
        UVx = UV if vs == "all neuromeres" else UV1
        # null: random VNC partner per row (excluding nothing; rank_pct of a random candidate ~ U)
        names = UVx.unit.to_numpy()
        null = np.empty(N_PERM)
        # precompute each row's rank of every candidate
        ranks = []
        for _, r in g.iterrows():
            b = UB[UB.unit == r.itoleeHl].iloc[0]
            if what == "density":
                dv = np.abs(UVx.med_logd.to_numpy() - b.med_logd)
            else:
                M = UVx[[f"mix_{k}" for k in NPK]].to_numpy()
                dv = js_rows(np.repeat(b[[f"mix_{k}" for k in NPK]].to_numpy(float)[None], len(M), 0), M)
            dv = dv[np.isfinite(dv)]
            ranks.append(np.array([(np.delete(dv, q) < dv[q]).mean() for q in range(len(dv))]))
        draws = np.array([rk[rng.integers(len(rk), size=N_PERM)] for rk in ranks])   # rows x perms
        null = draws.mean(0)
        hi_m = (g.evidence_total >= 10).to_numpy()
        null_hi = draws[hi_m].mean(0)
        obs = g.rank_pct.mean()
        gn_m = g.ganglion.isin(["LB", "MX", "MD"]).to_numpy()
        rho_gn, p_gn = stats.spearmanr(g.evidence_total[gn_m], g.rank_pct[gn_m])
        rho, prho = stats.spearmanr(g.evidence_total, g.rank_pct)
        hi, lo = g[g.evidence_total >= 10], g[g.evidence_total < 10]
        tb.append({"vnc_set": vs, "readout": what, "n_rows": len(g), "mean_rank_pct": obs,
                   "null_mean": float(null.mean()), "p_one_sided": float((1 + (null <= obs).sum()) / (N_PERM + 1)),
                   "n_homologue_closest_quartile": int((g.rank_pct < 0.25).sum()),
                   "median_dissim_homologue": g.dissim_homologue.median(),
                   "median_dissim_other": g.dissim_other_median.median(),
                   "spearman_evidence_vs_rank": rho, "p_spearman": prho,
                   "mean_rank_pct_evidence_ge10": hi.rank_pct.mean(), "n_evidence_ge10": len(hi),
                   "mean_rank_pct_evidence_lt10": lo.rank_pct.mean(), "n_evidence_lt10": len(lo),
                   "mean_rank_pct_gnathal": g[g.ganglion.isin(["LB", "MX", "MD"])].rank_pct.mean(),
                   "n_gnathal": int(gn_m.sum()), "mean_rank_pct_non_gnathal": g[~gn_m].rank_pct.mean(),
                   "spearman_evidence_vs_rank_gnathal_only": rho_gn, "p_spearman_gnathal_only": p_gn,
                   "p_one_sided_evidence_ge10": float((1 + (null_hi <= hi.rank_pct.mean()).sum()) / (N_PERM + 1))})
    TB = pd.DataFrame(tb)

    # brain-brain unit baseline
    for what in ("density", "np_mix"):
        D = dmat_units(UB, "density" if what == "density" else "mix")
        iu = np.triu_indices(len(UB), 1); x = D[iu]
        S[f"levelB_brain_brain_unit_median_{what}"] = float(np.nanmedian(x))
    TB.to_csv(f"{OUT}/serial_homology_levelB_tests.csv", index=False)

    # ---- level B neuron pairs (for the panel)
    pb = []
    vby = {h: g for h, g in vall.groupby("hemilineage")}
    bby = {h: g for h, g in brain.groupby("bhl")}
    hom_of = t1.groupby("itoleeHl").vnc_hl.agg(set).to_dict()
    vhl_all = [h for h in vby if len(vby[h]) >= MIN_UNIT]
    for metric in ("density", "js"):
        sel = (lambda g: g) if metric == "density" else (lambda g: g[g.comp_ok])
        for _, r in t1.iterrows():
            if r.itoleeHl not in bby or r.vnc_hl not in vby:
                continue
            B = sel(bby[r.itoleeHl]); V = sel(vby[r.vnc_hl])
            if len(B) == 0 or len(V) == 0:
                continue
            n = 200
            bi = B.sample(n, replace=True, random_state=int(rng.integers(10**9))); vi = V.sample(n, replace=True, random_state=int(rng.integers(10**9)))
            pb.append(pair_frame(bi, vi, "homologous brain-nerve cord", metric, r.evidence_total))
            nonh = [h for h in vhl_all if h not in hom_of[r.itoleeHl]]
            Vn = sel(vall[vall.hemilineage.isin(nonh)])
            vn = Vn.sample(n, replace=True, random_state=int(rng.integers(10**9)))
            pb.append(pair_frame(bi, vn, "other brain-nerve cord", metric, r.evidence_total))
        Ball = sel(brain)
        a = Ball.sample(N_RAND, replace=True, random_state=1); b = Ball.sample(N_RAND, replace=True, random_state=2)
        k = a.bhl.to_numpy() != b.bhl.to_numpy()
        pb.append(pair_frame(a[k], b[k], "other brain-brain", metric, np.nan))
        bt = Ball[Ball.cell_type.notna()]
        for t, g in bt.groupby("cell_type"):
            if len(g) < 2: continue
            ii = np.array(np.triu_indices(len(g), 1)).T
            if len(ii) > CAP_TYPE: ii = ii[rng.choice(len(ii), CAP_TYPE, replace=False)]
            pb.append(pair_frame(g.iloc[ii[:, 0]], g.iloc[ii[:, 1]], "same type (brain)", metric, np.nan))
    PB = pd.concat(pb, ignore_index=True); PB["level"] = "B"

    # ---- neuron pair summary
    PA = pd.concat([pa_d, pa_j], ignore_index=True)
    summ = []
    for (lvl, met, cat), g in pd.concat([PA, PB]).groupby(["level", "metric_pop", "category"]):
        col = "d_logd" if met == "density" else "js"
        summ.append({"level": lvl, "readout": "density" if met == "density" else "np_mix", "category": cat,
                     "n_pairs": len(g), "median": g[col].median(), "q25": g[col].quantile(.25), "q75": g[col].quantile(.75),
                     "median_dist_um": g.dist_um.median() if "dist_um" in g else np.nan,
                     "rich_agreement": float((g.rich_i == g.rich_j).mean()), "rich_kappa": kappa(g.rich_i, g.rich_j)})
    SM = pd.DataFrame(summ)
    # position/neuromere-matched baselines for the serial categories
    for met, p, col in (("density", pa_d, "d_logd"), ("np_mix", pa_j, "js")):
        for focal in ("same hemilineage, other neuromere (serial)", "same type, other neuromere (serial)"):
            m = matched_baseline(p, col, focal, "other hemilineage, other neuromere")
            SM = pd.concat([SM, pd.DataFrame([{"level": "A", "readout": met,
                    "category": f"other hemilineage, other neuromere, matched to [{focal}]", "median": m}])])
    SM.to_csv(f"{OUT}/serial_homology_pairs_neuron.csv", index=False)
    keepc = ["level", "metric_pop", "category", "d_logd", "js", "dist_um"]
    draws = pd.concat([PA[[c for c in keepc if c in PA]], PB[[c for c in keepc if c in PB]]], ignore_index=True)
    draws.to_csv(f"{OUT}/serial_homology_pairs_neuron_draws.csv.gz", index=False)

    # ---- level A units (DCV)
    UA = unit_table(vnc.assign(unit=vnc.hemilineage + "|" + vnc.nmr4), "unit")
    UA[["hemilineage", "nmr4"]] = UA.unit.str.split("|", expand=True)
    UA.to_csv(f"{OUT}/serial_homology_units_vnc.csv", index=False)
    ta = []
    for what in ("density", "mix"):
        D = dmat_units(UA, what)
        r = unit_perm_test(UA, D, "hemilineage", "nmr4")
        r.update({"readout": "density" if what == "density" else "np_mix", "source": "BANC soma DCVs",
                  "n_units": int(np.isfinite(np.diag(D)).sum())}); ta.append(r)
    # neuromere-to-neuromere correlation of unit median density across shared hemilineages
    W = UA.pivot(index="hemilineage", columns="nmr4", values="med_logd")
    for a_, b_ in (("T1", "T2"), ("T2", "T3"), ("T1", "T3"), ("T2", "A")):
        x = W[[a_, b_]].dropna()
        rho, p = stats.spearmanr(x[a_], x[b_])
        S[f"levelA_density_spearman_{a_}_{b_}"] = {"rho": rho, "p": p, "n_hemilineages": len(x)}
    # variance in unit median density explained by hemilineage beyond neuromere
    S["levelA_density_R2"] = r2_partition(UA, "med_logd")

    # ---- level A genes
    Lg, Fg, ncell = gene_profiles_levelA()
    peps = np_panel(set(Lg.index))
    GU = pd.DataFrame({"unit": Lg.columns, "n_cells": [ncell[u] for u in Lg.columns]})
    GU[["hemilineage", "nmr4"]] = GU.unit.str.split("|", expand=True)
    GU.to_csv(f"{OUT}/serial_homology_genes_units.csv", index=False)
    def gene_test(genes):
        Z = zprof(Lg.loc[genes]); R = corr_mat(Z)
        return unit_perm_test(GU, 1 - R, "hemilineage", "nmr4", n_perm=2000)
    gr = gene_test(peps)
    sets = matched_sets(Lg, peps, N_GENESETS, set(peps))
    eff_np = gr["obs_other"] - gr["obs_same"]
    effs = []
    for s in sets:
        Z = zprof(Lg.loc[s]); R = 1 - corr_mat(Z)
        iu = np.triu_indices(len(GU), 1); lab = GU.hemilineage.to_numpy(); blk = GU.nmr4.to_numpy()
        cross = blk[iu[0]] != blk[iu[1]]; same = lab[iu[0]] == lab[iu[1]]
        effs.append(R[iu][cross & ~same].mean() - R[iu][cross & same].mean())
    effs = np.array(effs)
    gr.update({"readout": "np_gene_profile (1 - Pearson r)", "source": "Cachero atlas, mature cells",
               "n_units": len(GU), "n_genes": len(peps),
               "effect_other_minus_same": eff_np,
               "matched_random_sets_effect_median": float(np.median(effs)),
               "np_effect_percentile_among_random_sets": float((effs < eff_np).mean())})
    ta.append(gr)
    # plain-language: does the most enriched NP gene agree?
    Z = zprof(Lg.loc[peps]); top = Z.idxmax()
    iu = np.triu_indices(len(GU), 1); lab = GU.hemilineage.to_numpy(); blk = GU.nmr4.to_numpy()
    cross = blk[iu[0]] != blk[iu[1]]; same = lab[iu[0]] == lab[iu[1]]
    agree = top.to_numpy()[iu[0]] == top.to_numpy()[iu[1]]
    S["levelA_genes_top_np_gene_agree_same_hl"] = {"share": float(agree[cross & same].mean()), "n": int((cross & same).sum())}
    S["levelA_genes_top_np_gene_agree_other_hl"] = {"share": float(agree[cross & ~same].mean()), "n": int((cross & ~same).sum())}
    R = corr_mat(Z)
    S["levelA_genes_r_median"] = {"same_hl_other_nmr": float(np.median(R[iu][cross & same])),
                                  "other_hl_other_nmr": float(np.median(R[iu][cross & ~same])),
                                  "other_hl_same_nmr": float(np.median(R[iu][~cross & ~same]))}
    TA = pd.DataFrame(ta); TA.to_csv(f"{OUT}/serial_homology_levelA_tests.csv", index=False)
    pd.DataFrame({"unit_i": GU.unit.to_numpy()[iu[0]], "unit_j": GU.unit.to_numpy()[iu[1]],
                  "same_hl": same, "same_nmr": ~cross, "r_np": R[iu],
                  "top_i": top.to_numpy()[iu[0]], "top_j": top.to_numpy()[iu[1]]}).to_csv(
        f"{OUT}/serial_homology_genes_unit_pairs.csv", index=False)

    # ---- level B genes (gnathal cells in the 6 hAPF samples; circular, descriptive)
    S["levelB_genes"] = gng_gene_arm(peps)

    S["levelA_tests"] = TA.to_dict("records"); S["levelB_tests"] = TB.to_dict("records")
    json.dump(S, open(f"{OUT}/serial_homology_stats.json", "w"), indent=1, default=float)
    print(json.dumps({k: S[k] for k in S if not k.endswith("tests")}, indent=1, default=float)[:3000])
    print(TA.to_string()); print(TB.to_string()); print(SM.to_string())


def kappa(a, b) -> float:
    """Cohen's kappa between two boolean vectors."""
    a = np.asarray(a, bool); b = np.asarray(b, bool)
    po = (a == b).mean(); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan


def pair_frame(a: pd.DataFrame, b: pd.DataFrame, cat: str, metric: str, ev) -> pd.DataFrame:
    """One row per neuron pair (a[i], b[i]): |d log density|, DCV-rich flags, distance, JS if metric == 'js'."""
    a = a.reset_index(drop=True); b = b.reset_index(drop=True)
    f = pd.DataFrame({"category": cat, "metric_pop": metric, "evidence_total": ev,
                      "d_logd": np.abs(a.logd.to_numpy() - b.logd.to_numpy()),
                      "rich_i": a.rich.to_numpy(), "rich_j": b.rich.to_numpy(),
                      "dist_um": np.sqrt(((a[["x", "y", "z"]].to_numpy() - b[["x", "y", "z"]].to_numpy()) ** 2).sum(1))})
    if metric == "js":
        f["js"] = js_rows(a[[c + "_p" for c in NPK]].to_numpy(), b[[c + "_p" for c in NPK]].to_numpy())
    return f


def r2_partition(U: pd.DataFrame, y: str) -> dict:
    """R2 of unit `y` on neuromere, hemilineage and both; permutation p for the hemilineage increment."""
    def r2(cols):
        X = pd.get_dummies(U[cols], drop_first=True).astype(float)
        X.insert(0, "c", 1.0)
        b, *_ = np.linalg.lstsq(X.to_numpy(), U[y].to_numpy(), rcond=None)
        res = U[y].to_numpy() - X.to_numpy() @ b
        return 1 - res.var() / U[y].var(ddof=0)
    r_n, r_h, r_nh = r2(["nmr4"]), r2(["hemilineage"]), r2(["nmr4", "hemilineage"])
    # permutation for the hemilineage increment
    inc = r_nh - r_n; null = []
    for _ in range(2000):
        V = U.copy()
        for b in V.nmr4.unique():
            ii = V.index[V.nmr4 == b]; V.loc[ii, "hemilineage"] = rng.permutation(V.loc[ii, "hemilineage"].to_numpy())
        X = pd.get_dummies(V[["nmr4", "hemilineage"]], drop_first=True).astype(float); X.insert(0, "c", 1.0)
        bb, *_ = np.linalg.lstsq(X.to_numpy(), V[y].to_numpy(), rcond=None)
        res = V[y].to_numpy() - X.to_numpy() @ bb
        null.append(1 - res.var() / V[y].var(ddof=0) - r_n)
    null = np.array(null)
    return {"n_units": len(U), "R2_neuromere": r_n, "R2_hemilineage": r_h, "R2_both": r_nh,
            "hemilineage_increment": inc, "null_increment_mean": float(null.mean()),
            "p": float((1 + (null >= inc).sum()) / (len(null) + 1))}


def gng_gene_arm(peps: list[str]) -> dict:
    """Level B gene arm: do stage-6 gnathal units correlate best with their own VNC hemilineage? (circular, descriptive)"""
    f, meta, genes = loom()
    gi = {g: i for i, g in enumerate(genes)}
    sel = (meta.maturation == "mature") & (meta.Stage == "6") & (meta.hemilineage != "Unclassified") & \
          (~meta.soma_neuromere.isin(["noHemi", "Unclassified"]))
    m = meta[sel].copy(); m["unit"] = m.hemilineage + "|" + m.soma_neuromere
    cnt = m.unit.value_counts(); units = list(cnt.index[cnt >= 30])
    m = m[m.unit.isin(units)]
    cols = m.index.to_numpy()
    # The loom is chunked 32 x 32, so read whole 32-row blocks: every block holding a panel gene,
    # plus 40 random blocks whose genes form the control pool (~1,280 genes).
    M = f["matrix"]; CH = M.chunks[0]
    pep_blocks = {gi[g] // CH for g in peps}
    other_blocks = [b for b in range(M.shape[0] // CH) if b not in pep_blocks]
    blocks = sorted(pep_blocks | set(rng.choice(other_blocks, 40, replace=False).tolist()))
    uidx = pd.Categorical(m.unit, categories=units).codes
    numi = m.nUMI.to_numpy()
    rows = {}
    for b in blocks:
        r0, r1 = b * CH, min((b + 1) * CH, M.shape[0])
        blk = M[r0:r1, :][:, cols]
        cp = blk / numi[None, :] * 1e4
        for q in range(r1 - r0):
            rows[genes[r0 + q]] = np.bincount(uidx, weights=cp[q], minlength=len(units)) / cnt[units].to_numpy()
    ctrl = [g for g in rows if g not in set(peps)]
    L = np.log1p(pd.DataFrame(rows, index=units).T)
    U = pd.DataFrame({"unit": units, "n_cells": cnt[units].to_numpy()})
    U[["hemilineage", "nmr"]] = U.unit.str.split("|", expand=True)
    gn = U.nmr.isin(["LB", "MX", "MD", "GNG"]).to_numpy(); vn = ~gn
    def ranks(gs):
        Z = zprof(L.loc[gs]); R = corr_mat(Z)
        out = []
        for a in np.where(gn)[0]:
            same = vn & (U.hemilineage.to_numpy() == U.hemilineage[a])
            if not same.any(): continue
            other = vn & ~same
            rs = R[a, same].mean(); ro = R[a, other]
            out.append({"unit": U.unit[a], "n_cells": int(U.n_cells[a]), "r_same_hl_vnc_mean": rs,
                        "r_other_hl_vnc_median": float(np.median(ro)), "rank_pct": float((ro > rs).mean())})
        return pd.DataFrame(out)
    G = ranks(peps)
    sets = matched_sets(L, peps, 200, set(peps))
    null_mean_rank = np.array([ranks(s).rank_pct.mean() for s in sets])
    G.to_csv(f"{OUT}/serial_homology_genes_gng.csv", index=False)
    return {"n_gnathal_units": len(G), "n_vnc_units_stage6": int(vn.sum()),
            "mean_rank_pct_np": float(G.rank_pct.mean()),
            "matched_random_sets_mean_rank_pct_median": float(np.median(null_mean_rank)),
            "share_random_sets_with_lower_mean_rank": float((null_mean_rank < G.rank_pct.mean()).mean()),
            "n_control_genes_pool": len(ctrl)}


if __name__ == "__main__":
    main()
