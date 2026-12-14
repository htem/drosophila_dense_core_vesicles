#!/usr/bin/env python3
"""cytoneme_soma_contact_analysis.py -- tests, neighbourhoods and the type x type apposition matrix from the contact run
(python/cytonemes/cytoneme_soma_contact.py). Runs locally; FAFB primary, BANC where run.

PROBE GROUPS  cyt       mesh-confirmed soma processes (FAFB mesh check, incl. DNc01/DNc02) that pass the paper's process rule:
                        the mesh process holding most of their NP-DCVs is >= min_length_um long with equivalent radius
                        >= min_radius_um (settings/cytoneme_definition.csv, read here at run time; geometry as the census
                        measures it, O2 script process_geometry_fafb.csv from python/cytonemes/cytoneme_contact_process_geometry.py)
              below_rule  mesh-confirmed processes that fail that rule (kept in probes_fafb.csv, in no test and no matrix)
              rejected  processes the mesh check called broad / primary / not_attached (same neurons)
              pn_own    proximal primary neurite (1-10 um past the surface) of the same mesh-checked neurons
              pn_match  the same cable of 1-2 neurons per source with no called process, other type, soma volume within
                        x1.25, nearest somata (median 5.9 um away): the size/region-matched cortex-cable null
              called    every DCV-screen K = 2 process (no mesh check), FAFB and BANC, random order (coverage stated)
APPOSITION    soma contact: process boundary within 100 nm of another neuron's soma (inside SURF_K x R of its centre);
              'any' variant: of any compartment of another neuron in the meta table. Length = 0.1 um geodesic segments.
SYNAPSES      FAFB 783 simple edgelist (data/fafb/fafb_783_simple_edgelist.feather), both directions; 'connected' =
              >= 1 synapse either way, 'strong' >= 5. Network distance: shortest directed path on >= 5-synapse edges
              (hops; source->target and target->source) and undirected.
LOCAL POOL    every surveyed soma whose centre lies within 10 um of the source's soma surface (the neighbourhood a soma
              process could reach, and the 'random same-region pairs' null).
    python python/cytonemes/cytoneme_soma_contact_analysis.py <o2_out_dir> [<o2_out_dir2> ...]
Writes data/derived/cytoneme_contacts/: probes_fafb.csv, apposed_pairs_fafb.csv, cb2919_neighbourhood.csv,
apposition_matrix_fafb.csv (+ _called), tests.json, and stats lines for the report.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.sparse.csgraph import shortest_path
from scipy.spatial import cKDTree
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

OUT = "data/derived/cytoneme_contacts"
IN = OUT                                       # the collected O2 tables and the matched list are always read from here
# Sensitivity runs only (never the paper's tables): CYT_CONTACT_RULE=measured keeps a mesh-confirmed process unless its mesh
# process was measured and fails a cut (processes on no mesh process stay in); =none applies no rule (the analysis as it was
# before the rule). Such a run must write elsewhere: set CYT_CONTACT_OUT.
RULE_MODE = os.environ.get("CYT_CONTACT_RULE", "census")
if RULE_MODE not in ("census", "measured", "none"):
    raise SystemExit(f"FATAL: CYT_CONTACT_RULE={RULE_MODE!r}; use census, measured or none")
if RULE_MODE != "census":
    OUT = os.environ.get("CYT_CONTACT_OUT") or sys.exit("FATAL: a sensitivity run (CYT_CONTACT_RULE) needs CYT_CONTACT_OUT")
SV = "data/derived/cytoneme_survey"
SEED = 20261111
LOCAL_UM = 10.0
RULE = {}   # the process rule as applied (cuts and counts), written into tests_fafb.json
VIGNETTE = {"720575940643031240": "right", "720575940623486090": "left"}   # CB2919 roots of curated states 1 and 2


def read_runs(dirs, stem):
    out = {}
    for k in ("summary", "pairs", "segments"):
        fs = [os.path.join(d, f"{stem}_{k}.csv.gz") for d in dirs if os.path.exists(os.path.join(d, f"{stem}_{k}.csv.gz"))]
        dd = [pd.read_csv(f, dtype={"pid": str, "root": str, "lab": str, "soma_labs": str, "any_labs": str}) for f in fs
              if os.path.getsize(f) > 30]
        out[k] = pd.concat(dd, ignore_index=True).drop_duplicates() if dd else pd.DataFrame()
    return out


def lineage(h):
    if not isinstance(h, str) or h in ("", "nan") or h.startswith("putative") or h == "unknown":
        return np.nan, np.nan
    lin = re.sub(r"_(dorsal|ventral|anterior|posterior|medial|lateral).*$", "", h)
    clu = re.sub(r"\d+.*$", "", lin)
    return lin, clu


def main(dirs):
    os.makedirs(OUT, exist_ok=True)
    meta = pd.read_feather("data/fafb/fafb_783_meta.feather")
    meta["id"] = meta.fafb_783_id.astype(str)
    meta = meta.drop_duplicates("id").set_index("id")
    N = pd.read_csv(f"{SV}/cytoneme_survey_neurons_fafb.csv.gz", dtype={"id": str}).set_index("id")
    sk = json.load(open(f"{SV}/cytoneme_survey_run_fafb.json"))["call"]["surf_k"]
    mc = pd.concat([pd.read_csv(f"{SV}/cytoneme_mesh_check_fafb.csv", dtype={"id": str}),
                    pd.read_csv(f"{SV}/dnc_mesh_check_fafb.csv", dtype={"id": str})], ignore_index=True)
    mc["pid"] = mc.id + "_p" + mc.proc.astype(str)
    verdict = mc.set_index("pid").verdict
    matched = pd.read_csv("o2in/matched_fafb.csv", dtype={"id": str, "src": str}) if os.path.exists("o2in/matched_fafb.csv") else \
        pd.read_csv(f"{IN}/matched_fafb.csv", dtype={"id": str, "src": str})
    pr = read_runs(dirs, "probes_fafb"); mt = read_runs(dirs, "matched_fafb"); ca = read_runs(dirs, "called_fafb")
    S = pd.concat([pr["summary"], mt["summary"]], ignore_index=True)
    Q = pd.concat([pr["pairs"], mt["pairs"]], ignore_index=True)

    # the paper's process rule on the mesh-confirmed processes: length and equivalent radius of the mesh process that holds most
    # of the process's NP-DCVs (census geometry, measured on O2), against the two cuts of settings/cytoneme_definition.csv
    cdef = pd.read_csv("settings/cytoneme_definition.csv").set_index("key").value
    min_len, min_rad = float(cdef["min_length_um"]), float(cdef["min_radius_um"])
    fgeo = f"{IN}/o2/process_geometry_fafb.csv"
    if not os.path.exists(fgeo):
        raise SystemExit(f"FATAL: {fgeo} absent (python/cytonemes/cytoneme_contact_process_geometry.py on O2): the process rule cannot be applied")
    geo = pd.read_csv(fgeo, dtype={"pid": str, "id": str}).set_index("pid")
    conf = verdict.index[verdict.eq("confirmed")]
    lost = [p for p in conf if p not in geo.index or geo.status[p] != "ok"]
    if lost:
        raise SystemExit(f"FATAL: {len(lost)} mesh-confirmed processes have no measured geometry in {fgeo}: {lost[:5]}")
    rule_ok = (geo.mesh_proc >= 0) & (geo.length_um >= min_len) & (geo.r_eq_um >= min_rad)
    if RULE_MODE == "measured":
        rule_ok = rule_ok | (geo.mesh_proc < 0)
    elif RULE_MODE == "none":
        rule_ok = rule_ok | True
    if RULE_MODE != "census":
        print(f"WARNING: SENSITIVITY RUN, CYT_CONTACT_RULE={RULE_MODE}: not the paper's process rule; writing to {OUT}", flush=True)
    gc = geo.loc[conf]
    RULE.update(mode=RULE_MODE, min_length_um=min_len, min_radius_um=min_rad, n_confirmed=int(len(gc)), n_on_no_mesh_process=int((gc.mesh_proc < 0).sum()),
                n_below_length=int(((gc.mesh_proc >= 0) & (gc.length_um < min_len)).sum()),
                n_below_radius=int(((gc.mesh_proc >= 0) & (gc.length_um >= min_len) & (gc.r_eq_um < min_rad)).sum()),
                n_pass=int(rule_ok[conf].sum()))
    print("process rule on mesh-confirmed processes:", RULE, flush=True)

    def group(row):
        if row.pid.endswith("_pn"):
            return "pn_match" if row.pid in mpn else "pn_own"
        v = verdict.get(row.pid, "")
        if v == "confirmed":
            return "cyt" if bool(rule_ok.get(row.pid, False)) else "below_rule"
        return "rejected" if v in ("broad", "primary", "not_attached") else "other"
    mpn = set(matched.id + "_pn")
    S["group"] = S.apply(group, axis=1)
    src_of = dict(zip(matched.id, matched.src))
    S["source"] = [src_of.get(r, r) if g == "pn_match" else r for r, g in zip(S.root, S.group)]
    S["source_type"] = S.source.map(meta.cell_type)
    S["cell_type"] = S.root.map(meta.cell_type); S["side"] = S.root.map(meta.side)
    S["verdict"] = S.pid.map(verdict)
    for c in ("mesh_proc", "length_um", "r_eq_um"):
        S["rule_" + c] = S.pid.map(geo[c])
    ok = S.status.eq("ok") & (S.length_um > 0)
    S["frac_soma"] = np.where(ok, S.contact_soma_um / S.length_um, np.nan)
    S["frac_any"] = np.where(ok, S.contact_any_um / S.length_um, np.nan)
    S["nbrs_per_um"] = np.where(ok, S.n_soma_nbrs / S.length_um, np.nan)
    # ---- pairs annotated
    Q = Q.merge(S[["pid", "root", "group", "source", "source_type", "side"]], on="pid", how="left")
    Q["lab_type"] = Q.lab.map(meta.cell_type); Q["lab_side"] = Q.lab.map(meta.side)
    Q["lab_hl"] = Q.lab.map(meta.hemilineage); Q["src_hl"] = Q.root.map(meta.hemilineage)
    el = pd.read_feather(pinned_input("data/fafb/fafb_783_simple_edgelist.feather"), columns=["pre", "post", "count"])
    syn = dict(zip(zip(el.pre, el.post), el["count"]))
    Q["syn_s2t"] = [syn.get((a, b), 0) for a, b in zip(Q.root, Q.lab)]
    Q["syn_t2s"] = [syn.get((b, a), 0) for a, b in zip(Q.root, Q.lab)]
    Q["connected"] = (Q.syn_s2t + Q.syn_t2s) > 0
    Q["strong"] = (Q.syn_s2t >= 5) | (Q.syn_t2s >= 5)
    # network distance (>= 5-synapse edges)
    e5 = el[el["count"] >= 5]
    nodes = pd.Index(pd.unique(pd.concat([el.pre, el.post])))
    G = sp.csr_matrix((np.ones(len(e5)), (nodes.get_indexer(e5.pre), nodes.get_indexer(e5.post))), shape=(len(nodes),) * 2)
    roots = sorted(set(Q.root) | set(Q.source))
    ri = nodes.get_indexer(roots); have = ri >= 0
    Dd = shortest_path(G, directed=True, unweighted=True, indices=ri[have])
    Du = shortest_path(G, directed=False, unweighted=True, indices=ri[have])
    Dr = shortest_path(G.T.tocsr(), directed=True, unweighted=True, indices=ri[have])     # target -> source
    rowi = {r: i for i, r in enumerate(np.array(roots)[have])}

    def hop(D, a, b):
        i = rowi.get(a); j = nodes.get_loc(b) if b in nodes else None
        return np.nan if i is None or j is None else D[i, j]
    Q["hops_s2t"] = [hop(Dd, a, b) for a, b in zip(Q.root, Q.lab)]
    Q["hops_t2s"] = [hop(Dr, a, b) for a, b in zip(Q.root, Q.lab)]
    Q["hops_und"] = [hop(Du, a, b) for a, b in zip(Q.root, Q.lab)]
    # ---- local pool (random same-region pairs)
    ctr = N[["cx", "cy", "cz"]].to_numpy(float) / 1000; tr = cKDTree(ctr); ids = N.index.to_numpy()
    rng = np.random.default_rng(SEED)
    loc = []
    for s in sorted(set(S.root[S.group.isin(["cyt", "pn_own"])])):
        if s not in N.index:
            continue
        c = N.loc[s, ["cx", "cy", "cz"]].to_numpy(float) / 1000; Rs = sk * N.loc[s, "R_um"]
        nb = [ids[k] for k in tr.query_ball_point(c, Rs + LOCAL_UM) if ids[k] != s]
        for t in nb:
            loc.append(dict(root=s, lab=t))
    L = pd.DataFrame(loc)
    L["lab_hl"] = L.lab.map(meta.hemilineage); L["src_hl"] = L.root.map(meta.hemilineage)
    L["lab_type"] = L.lab.map(meta.cell_type); L["source_type"] = L.root.map(meta.cell_type)
    L["connected"] = [(syn.get((a, b), 0) + syn.get((b, a), 0)) > 0 for a, b in zip(L.root, L.lab)]
    L["strong"] = [(syn.get((a, b), 0) >= 5) | (syn.get((b, a), 0) >= 5) for a, b in zip(L.root, L.lab)]
    L["hops_s2t"] = [hop(Dd, a, b) for a, b in zip(L.root, L.lab)]
    L["hops_t2s"] = [hop(Dr, a, b) for a, b in zip(L.root, L.lab)]
    L["hops_und"] = [hop(Du, a, b) for a, b in zip(L.root, L.lab)]
    L["group"] = "local"
    R = dict(S=S, Q=Q, L=L, meta=meta, N=N, sk=sk, el=el)
    tests(R); matrix(R); neighbourhood(R)
    sg = pr["segments"]
    if len(sg) and sg.pid.nunique() > 100:       # pass 2 kept every probe's segments
        distance_control(R, sg)
    st = read_runs(dirs, "sites_fafb")
    if len(st["summary"]):
        crosshair_sites(R, st)
    return R


def crosshair_sites(R, st):
    """The three curated crosshairs (pass 2 'site' probes): every neuron within 100 nm of the cable, its distance to the source's
    primary-neurite path (survey path, proc -2 points), calibre (equivalent diameter from voxels per 0.1 um segment)."""
    meta, syn = R["meta"], dict(zip(zip(R["el"].pre, R["el"].post), R["el"]["count"]))
    E = pd.read_csv(f"{SV}/cytoneme_survey_exemplar_points_fafb.csv.gz", dtype={"id": str}); N = R["N"]
    rows = []
    for r in st["summary"].itertuples():
        root = r.pid.split("_")[0]; c = N.loc[root, ["cx", "cy", "cz"]].to_numpy(float)
        pn = E[(E.id == root) & (E.proc == -2)][["x_um", "y_um", "z_um"]].to_numpy() * 1000 + c
        sg = st["segments"][st["segments"].pid == r.pid]
        dpn = cKDTree(pn).query(sg[["x", "y", "z"]].to_numpy())[0] / 1000
        diam = 2 * np.sqrt(sg.n * 16 * 16 * 40 / 1e9 / BIN / np.pi)
        pp = st["pairs"][st["pairs"].pid == r.pid]
        for q in pp.itertuples():
            rows.append(dict(pid=r.pid, root=root, state=r.pid.split("_s")[-1], stretch_length_um=r.length_um, stretch_d_min_um=r.d_min_um,
                             stretch_d_max_um=r.d_max_um, stretch_to_pn_min_um=float(dpn.min()), stretch_to_pn_median_um=float(np.median(dpn)),
                             stretch_diam_median_um=float(np.median(diam)), n_dcv_stretch=r.n_dcv, lab=q.lab, lab_type=meta.cell_type.get(q.lab),
                             lab_hemilineage=meta.hemilineage.get(q.lab), soma_um=q.soma_um, any_um=q.any_um, n_dcv_soma=q.n_dcv_soma,
                             n_dcv_any=q.n_dcv_any, syn_s2t=syn.get((root, q.lab), 0), syn_t2s=syn.get((q.lab, root), 0)))
    pd.DataFrame(rows).sort_values(["pid", "soma_um"], ascending=[True, False]).to_csv(os.path.join(OUT, "cb2919_crosshair_sites_fafb.csv"), index=False)



def dedupe(d):
    """One row per (source neuron, apposed neuron): soma contact summed over that neuron's probes of the group."""
    return d.groupby(["root", "lab"], as_index=False).agg(
        group=("group", "first"), soma_um=("soma_um", "sum"), any_um=("any_um", "sum"), n_dcv_soma=("n_dcv_soma", "sum"),
        connected=("connected", "first"), strong=("strong", "first"), syn_s2t=("syn_s2t", "first"), syn_t2s=("syn_t2s", "first"),
        hops_s2t=("hops_s2t", "first"), hops_t2s=("hops_t2s", "first"), hops_und=("hops_und", "first"),
        lab_type=("lab_type", "first"), lab_hl=("lab_hl", "first"), src_hl=("src_hl", "first"), source_type=("source_type", "first"))


def hl_ok(d):
    bad = "putative|primary"
    return d.lab_hl.notna() & d.src_hl.notna() & ~d.lab_hl.astype(str).str.contains(bad) & ~d.src_hl.astype(str).str.contains(bad)


def paired(a, b, f):
    x = f(a); y = f(b); j = pd.concat([x, y], axis=1, keys=["a", "b"]).dropna()
    p = stats.wilcoxon(j.a, j.b).pvalue if len(j) > 1 and (j.a != j.b).any() else np.nan
    return dict(n_sources=int(len(j)), a_mean=float(j.a.mean()), b_mean=float(j.b.mean()), p_wilcoxon=float(p))


def tests(R):
    S, Q, L, meta = R["S"], R["Q"], R["L"], R["meta"]
    G = S[S.status.eq("ok") & (S.length_um > 0)]
    T = {"process_rule": dict(RULE),
         "coverage": {g: int(n) for g, n in G.group.value_counts().items()},
         "status": {k: int(v) for k, v in S.status.value_counts().items()}}
    T["by_group_median"] = G.groupby("group")[["length_um", "frac_soma", "n_soma_nbrs", "nbrs_per_um"]].median().round(4).to_dict()
    # 1. apposition: cytoneme vs own primary neurite (paired by neuron), vs matched neurons' neurite, vs rejected processes
    cy = G[G.group == "cyt"]; srcs = set(cy.root)
    med = lambda d, c: d.groupby("source")[c].median()
    for c in ("frac_soma", "nbrs_per_um"):
        T[f"{c}_cyt_vs_pn_own"] = paired(cy, G[(G.group == "pn_own") & G.root.isin(srcs)], lambda d: med(d, c))
        T[f"{c}_cyt_vs_pn_match"] = paired(cy, G[G.group == "pn_match"], lambda d: med(d, c))
        T[f"{c}_cyt_vs_rejected_mwu"] = float(stats.mannwhitneyu(cy[c], G[G.group == "rejected"][c]).pvalue)
        T[f"{c}_cyt_vs_pn_own_mwu"] = float(stats.mannwhitneyu(cy[c], G[G.group == "pn_own"][c]).pvalue)
    # 2. NP-DCVs on apposed vs non-apposed stretches of each cytoneme
    c2 = cy.assign(Lc=cy.contact_soma_um, Ln=cy.length_um - cy.contact_soma_um)
    c2 = c2.assign(dc=c2.n_dcv_soma / c2.Lc, dn=(c2.n_dcv - c2.n_dcv_soma) / c2.Ln)
    b = c2[(c2.Lc >= 0.5) & (c2.Ln >= 0.5)]
    T["dcv_apposed_vs_not"] = dict(n_processes=int(len(b)), median_apposed_per_um=float(b.dc.median()), median_other_per_um=float(b.dn.median()),
                                   p_wilcoxon=float(stats.wilcoxon(b.dc, b.dn).pvalue), pooled_apposed_per_um=float(c2.n_dcv_soma.sum() / c2.Lc.sum()),
                                   pooled_other_per_um=float((c2.n_dcv - c2.n_dcv_soma).sum() / c2.Ln.sum()),
                                   share_length_apposed=float(c2.Lc.sum() / c2.length_um.sum()), share_dcv_apposed=float(c2.n_dcv_soma.sum() / c2.n_dcv.sum()))
    # 3. partners, network distance, hemilineage: cytoneme-apposed vs own-neurite-apposed vs local pool, same source neurons
    Qs = Q[Q.soma_um > 0]
    D = {g: dedupe(Qs[Qs.group == g]) for g in ("cyt", "pn_own", "rejected", "pn_match")}
    Lc = L[L.root.isin(srcs)]
    D["local"] = Lc
    rows = []
    for g, d in D.items():
        d = d[d.root.isin(srcs)] if g != "pn_match" else d
        ok = hl_ok(d)
        h = d.hops_und.replace(np.inf, np.nan)
        rows.append(dict(group=g, n_pairs=int(len(d)), n_sources=int(d.root.nunique()), connected=float(d.connected.mean()), strong=float(d.strong.mean()),
                         none_s2t=float((d.syn_s2t == 0).mean()) if "syn_s2t" in d else np.nan, none_t2s=float((d.syn_t2s == 0).mean()) if "syn_t2s" in d else np.nan,
                         hops_und_median=float(h.median()), hops_s2t_median=float(d.hops_s2t.replace(np.inf, np.nan).median()),
                         hops_t2s_median=float(d.hops_t2s.replace(np.inf, np.nan).median()), unreachable_s2t=float(np.isinf(d.hops_s2t).mean()),
                         hl_labelled=float(ok.mean()), same_hl=float((d.lab_hl[ok] == d.src_hl[ok]).mean()),
                         same_lineage_cluster=float(np.mean([lineage(a)[1] == lineage(b_)[1] for a, b_ in zip(d.lab_hl[ok], d.src_hl[ok])])) if ok.any() else np.nan))
    T["pairs_by_group"] = rows
    pr = lambda f: {k: paired(D["cyt"][D["cyt"].root.isin(srcs)].rename(columns={"root": "source"}),
                              D[k][D[k].root.isin(srcs)].rename(columns={"root": "source"}), f) for k in ("pn_own", "local")}
    T["connected_paired"] = pr(lambda d: d.groupby("source").connected.mean())
    T["strong_paired"] = pr(lambda d: d.groupby("source").strong.mean())
    T["hops_und_paired"] = pr(lambda d: d.assign(h=d.hops_und.replace(np.inf, 9)).groupby("source").h.mean())
    T["same_hl_paired"] = pr(lambda d: d[hl_ok(d)].assign(s=lambda x: x.lab_hl == x.src_hl).groupby("source").s.mean())
    h1 = D["cyt"][D["cyt"].root.isin(srcs)].hops_und.replace(np.inf, 9); h2 = D["pn_own"][D["pn_own"].root.isin(srcs)].hops_und.replace(np.inf, 9)
    T["hops_und_mwu_cyt_vs_pn_own"] = float(stats.mannwhitneyu(h1, h2).pvalue)
    T["hops_und_mwu_cyt_vs_local"] = float(stats.mannwhitneyu(h1, Lc.hops_und.replace(np.inf, 9)).pvalue)
    T["hops_und_hist"] = {g: {str(int(k)): int(v) for k, v in D[g][D[g].root.isin(srcs)].hops_und.replace(np.inf, 9).value_counts().sort_index().items()}
                          for g in ("cyt", "pn_own")} | {"local": {str(int(k)): int(v) for k, v in Lc.hops_und.replace(np.inf, 9).value_counts().sort_index().items()}}
    dc = D["cyt"][D["cyt"].root.isin(srcs)]; ok = hl_ok(dc)
    T["cyt_out_of_hl_and_nonsynaptic"] = dict(n=int((ok & (dc.lab_hl != dc.src_hl) & ~dc.connected).sum()), of_labelled=int(ok.sum()),
                                             out_of_hl=int((ok & (dc.lab_hl != dc.src_hl)).sum()))
    R["D"] = D; R["T"] = T
    json.dump(T, open(os.path.join(OUT, "tests_fafb.json"), "w"), indent=1, default=float)
    G.to_csv(os.path.join(OUT, "probes_fafb.csv"), index=False)
    Q.to_csv(os.path.join(OUT, "apposed_pairs_fafb.csv.gz"), index=False)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "pairs_by_group_fafb.csv"), index=False)


def matrix(R, nperm=2000):
    """Source type x apposed-soma type. app_per_src_um = soma apposition (um) summed over the type's cytoneme-bearing neurons
    / their number. Null: each apposed soma of a source neuron replaced by a random soma of that neuron's local pool (centre
    within 10 um of its soma surface), lengths kept; one-sided permutation P, BH over cells."""
    S, Q, L, meta = R["S"], R["Q"], R["L"], R["meta"]
    rng = np.random.default_rng(SEED)
    ctype = meta.cell_type; side = meta.side
    Qc = Q[(Q.group == "cyt") & (Q.soma_um > 0)].groupby(["root", "lab"], as_index=False).agg(soma_um=("soma_um", "sum"), n_dcv=("n_dcv_soma", "sum"))
    Qc["S"] = Qc.root.map(ctype); Qc["T"] = Qc.lab.map(ctype).fillna("untyped")
    nsrc = S[S.group == "cyt"].drop_duplicates("root").assign(t=lambda d: d.root.map(ctype)).groupby("t").root.nunique()
    obs = Qc.groupby(["S", "T"]).agg(app_um=("soma_um", "sum"), n_dcv=("n_dcv", "sum"), n_target_neurons=("lab", "nunique"),
                                      n_src_neurons=("root", "nunique"),
                                      src_sides=("root", lambda r: ";".join(sorted(set(side.reindex(r).dropna()))))).reset_index()
    obs["n_src_type"] = obs.S.map(nsrc); obs["app_per_src_um"] = obs.app_um / obs.n_src_type
    pool = {r: g.lab.to_numpy() for r, g in L.groupby("root")}
    rows = Qc[Qc.root.isin(pool)].reset_index(drop=True)
    key = {c: k for k, c in enumerate(zip(obs.S, obs["T"]))}
    ov = obs.app_um.to_numpy(); ge = np.zeros(len(obs)); ns = np.zeros(len(obs))
    by = {r: np.where(rows.root.to_numpy() == r)[0] for r in rows.root.unique()}
    Sr = rows.S.to_numpy(); Ln = rows.soma_um.to_numpy()
    pool_t = {r: ctype.reindex(v).fillna("untyped").to_numpy() for r, v in pool.items()}
    for _ in range(nperm):
        Tn = np.empty(len(rows), object)
        for r, ii in by.items():
            pl = pool_t[r]; Tn[ii] = pl[rng.choice(len(pl), size=len(ii), replace=len(ii) > len(pl))]
        acc = np.zeros(len(obs))
        for s_, t_, l_ in zip(Sr, Tn, Ln):
            k = key.get((s_, t_))
            if k is not None:
                acc[k] += l_
        ge += acc >= ov - 1e-9; ns += acc
    obs["perm_p"] = (ge + 1) / (nperm + 1); obs["null_per_src_um"] = ns / nperm / obs.n_src_type
    p = obs.perm_p.to_numpy(); o = np.argsort(p); q = np.empty_like(p); m = len(p)
    q[o] = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]; obs["perm_q"] = np.minimum(q, 1)
    el = R["el"].assign(pt=lambda d: d.pre.map(ctype), qt=lambda d: d.post.map(ctype))
    tt = el.groupby(["pt", "qt"]).agg(total=("count", "sum"), maxpair=("count", "max"))
    def sc(a, b):
        x = tt.loc[(a, b)] if (a, b) in tt.index else pd.Series(dict(total=0, maxpair=0))
        y = tt.loc[(b, a)] if (b, a) in tt.index else pd.Series(dict(total=0, maxpair=0))
        cls = "strong" if max(x.maxpair, y.maxpair) >= 5 else ("weak" if x.total + y.total > 0 else "none")
        return cls, int(x.total), int(y.total)
    s3 = [sc(a, b) for a, b in zip(obs.S, obs["T"])]
    obs["synapse_class"] = [x[0] for x in s3]; obs["syn_S_to_T"] = [x[1] for x in s3]; obs["syn_T_to_S"] = [x[2] for x in s3]
    obs["lr_reproduced"] = obs.src_sides.str.contains("left") & obs.src_sides.str.contains("right")
    obs["above_null_q10"] = obs.perm_q < 0.10
    obs = obs.sort_values(["S", "app_per_src_um"], ascending=[True, False])
    obs.to_csv(os.path.join(OUT, "apposition_matrix_fafb.csv"), index=False)
    R["M"] = obs


def neighbourhood(R):
    """Every neuron within 100 nm of each CB2919 process (soma or any compartment), with the highlighted ids flagged."""
    Q, meta = R["Q"], R["meta"]
    hl = {"720575940630442783": "state 4576848520937472 (orange; CB2280)", "720575940617498324": "states 5910288948264960, 5528453084872704 (LHAV6a3)",
          "720575940612631445": "state 5528453084872704 (CB2532)"}
    cb = Q[Q.root.map(meta.cell_type).eq("CB2919") & ~Q.pid.str.endswith("_pn")].copy()
    cb["asb_highlighted"] = cb.lab.map(hl).fillna("")
    cb["lab_hemilineage"] = cb.lab_hl
    cols = ["pid", "root", "side", "lab", "lab_type", "lab_side", "lab_hemilineage", "soma_um", "any_um", "min_d_soma_nm", "min_d_any_nm",
            "n_dcv_soma", "n_dcv_any", "syn_s2t", "syn_t2s", "hops_s2t", "hops_t2s", "asb_highlighted"]
    cb[cols].sort_values(["root", "pid", "soma_um"], ascending=[True, True, False]).to_csv(os.path.join(OUT, "cb2919_neighbourhood_fafb.csv"), index=False)


DBINS = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.5]
BIN = 0.1


def mh_rate_ratio(a, t1, b, t0):
    """Mantel-Haenszel rate ratio over strata: a, b events on exposed / unexposed length t1, t0."""
    T = t1 + t0; k = (t1 > 0) & (t0 > 0)
    num = np.sum(a[k] * t0[k] / T[k]); den = np.sum(b[k] * t1[k] / T[k])
    return num / den if den > 0 else np.nan


def distance_control(R, sg):
    """Per 0.1 um segment: distance past the soma surface (d), soma apposition (any soma id within 100 nm), NP-DCVs.
    (1) apposed share by distance bin for cytonemes, rejected processes and own neurites; a distance-standardised share
    (each group's bin shares weighted by the cytonemes' length distribution over bins) and a per-neuron paired test on that.
    (2) NP-DCVs on apposed vs non-apposed segments of each cytoneme WITHIN distance bins: Mantel-Haenszel rate ratio over
    (process x bin) strata, bootstrap CI over processes (2,000), and the per-bin pooled densities."""
    S = R["S"]; T = R["T"]; rng = np.random.default_rng(SEED)
    g = S.set_index("pid").group
    sg = sg.copy(); sg["group"] = sg.pid.map(g)
    nodcv = set(sg.pid[sg.n_dcv.isna()]) if "n_dcv" in sg else set(sg.pid)   # probes with no neighbour at all write no DCV column:
    sg["n_dcv"] = sg.n_dcv.fillna(0) if "n_dcv" in sg else 0                # kept for apposition, dropped from the NP-DCV test
    if "soma_labs" not in sg:
        sg["soma_labs"] = ""; sg = sg[sg.group.isin(["cyt", "rejected", "pn_own"])]
    sg["root"] = sg.pid.str.split("_").str[0]
    sg["app"] = sg.soma_labs.fillna("").str.len() > 0
    sg["bin"] = pd.cut(sg.d, DBINS, right=False, labels=[f"{a:g}-{b:g}" for a, b in zip(DBINS[:-1], DBINS[1:])])
    sg = sg[sg.bin.notna()]
    tab = sg.groupby(["group", "bin"], observed=True).agg(n_seg=("app", "size"), share=("app", "mean"), dcv=("n_dcv", "sum")).reset_index()
    tab["length_um"] = tab.n_seg * 0.1
    tab.to_csv(os.path.join(OUT, "distance_bins_fafb.csv"), index=False)
    w = sg[sg.group == "cyt"].bin.value_counts(normalize=True)
    def std_share(d):
        sh = d.groupby("bin", observed=True).app.mean()
        ww = w.reindex(sh.index).fillna(0)
        return float((sh * ww).sum() / ww.sum()) if ww.sum() > 0 else np.nan
    out = {"bins": DBINS, "cyt_length_by_bin": {str(k): float(v) for k, v in w.items()},
           "std_share": {grp: std_share(sg[sg.group == grp]) for grp in ("cyt", "rejected", "pn_own")}}
    per = {grp: pd.Series({r: std_share(d) for r, d in sg[sg.group == grp].groupby("root")}) for grp in ("cyt", "rejected", "pn_own")}
    for other in ("pn_own", "rejected"):
        j = pd.concat([per["cyt"], per[other]], axis=1, keys=["a", "b"]).dropna()
        out[f"std_share_paired_cyt_vs_{other}"] = dict(n_neurons=int(len(j)), a_mean=float(j.a.mean()), b_mean=float(j.b.mean()),
                                                         p_wilcoxon=float(stats.wilcoxon(j.a, j.b).pvalue) if len(j) > 1 else np.nan)
    # (2) NP-DCV concentration within distance bins
    cy = sg[(sg.group == "cyt") & ~sg.pid.isin(nodcv)]
    st = cy.groupby(["pid", "bin", "app"], observed=True).agg(n=("n_dcv", "sum"), L=("app", "size")).reset_index()
    st["L"] = st.L * 0.1
    wide = st.pivot_table(index=["pid", "bin"], columns="app", values=["n", "L"], fill_value=0, observed=True)
    a = wide[("n", True)].to_numpy(float); t1 = wide[("L", True)].to_numpy(float)
    b_ = wide[("n", False)].to_numpy(float); t0 = wide[("L", False)].to_numpy(float)
    rr = mh_rate_ratio(a, t1, b_, t0)
    pids = wide.index.get_level_values(0).to_numpy(); up = np.unique(pids); boots = []
    idx = {p: np.where(pids == p)[0] for p in up}
    for _ in range(2000):
        ii = np.concatenate([idx[p] for p in rng.choice(up, len(up), replace=True)])
        boots.append(mh_rate_ratio(a[ii], t1[ii], b_[ii], t0[ii]))
    boots = np.array(boots)
    pb = cy.groupby(["bin", "app"], observed=True).agg(n=("n_dcv", "sum"), L=("app", "size")).reset_index(); pb["per_um"] = pb.n / (pb.L * 0.1)
    out["dcv_mh_rate_ratio_within_bins"] = dict(rr=float(rr), ci95=[float(np.nanpercentile(boots, 2.5)), float(np.nanpercentile(boots, 97.5))],
                                               p_boot_le1=float(np.mean(boots <= 1)), n_processes=int(len(up)),
                                               n_strata_informative=int(((t1 > 0) & (t0 > 0)).sum()),
                                               n_processes_dropped_no_dcv_column=int(len(nodcv & set(sg.pid[sg.group == "cyt"]))))
    out["dcv_per_um_by_bin"] = {f"{r.bin}|{'apposed' if r.app else 'not'}": round(float(r.per_um), 3) for r in pb.itertuples()}
    out["dcv_unadjusted_rr"] = float((cy.n_dcv[cy.app].sum() / cy.app.sum()) / (cy.n_dcv[~cy.app].sum() / (~cy.app).sum()))
    T["distance_control"] = out
    json.dump(T, open(os.path.join(OUT, "tests_fafb.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main(sys.argv[1:])
