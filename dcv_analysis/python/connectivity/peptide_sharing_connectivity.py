#!/usr/bin/env python3
"""Do cell types that share a neuropeptide also share a circuit?

Tests two statements in the figure 6 results: are cell types that share a neuropeptide
more alike in direct connectivity than chance, and what % of same-peptide pairs fall in
different network communities? Written so it can refute the sentence as easily as support it.

  (a) similarity -- mean (and median) cosine between the direct-connectivity vectors of cell-type
      pairs sharing >= 1 peptide, against a matched null.
  (b) spread     -- % of same-peptide pairs whose members sit in DIFFERENT spectral communities,
      pooled over peptides with >= MIN_TYPES_PER_PEPTIDE mapped types.
Partition: the committed BANC spectral clustering of cell types (R/figures/panels_spectral_umap_dcv.R),
not figure 6(b)'s joint embedding; FAFB's partition is the cross-dataset check. A
coverage-complete BANC partition (no super_class filter) is a robustness arm.
Peptides: protein_expression evidence only, Kenyon cells excluded.
Null: permute whole peptide repertoires ACROSS THE PEPTIDERGIC POOL, holding the pool, peptide
counts and repertoire sizes fixed. No neuropil/spatial control (network-level question).
Arms: "all" and "no_afferent" (drops sensory/afferent types, mostly sNPF ORN classes of one nerve).
Efferent rule: the OUTPUT half of each type's vector leaves out edges whose
presynaptic neuron is efferent (flow == "efferent"), whose axon leaves the dataset; inputs, partners, direct connection
and communities are unchanged.

INPUTS
  data/banc/banc_888_peptide_map.csv                    peptide assignments (FAFB nomenclature)
  data/fafb/fafb_783_peptide_map.csv                    same, FAFB side
  data/banc/banc_888_annotations_cache.feather          cell_type / fafb_cell_type / manc_cell_type
  data/fafb/fafb_783_meta.feather                       FAFB cell types
  data/banc/banc_888_edgelist_simple_v3.feather         BANC connectivity
  data/fafb/fafb_783_simple_edgelist.feather            FAFB connectivity
  data/derived/clusters/banc_spectral_umap_celltype_soma_dcv.csv    BANC spectral communities (31)
  data/derived/clusters/fafb_spectral_umap_celltype_soma_dcv.csv    FAFB spectral communities (41)

OUTPUTS
  data/derived/dcv_appearance/peptide_pair_connectivity.csv            one row per same-peptide type pair
  data/derived/dcv_appearance/peptide_pair_connectivity_by_peptide.csv one row per peptide per dataset
  data/derived/dcv_appearance/peptide_pair_connectivity_summary.json   the numbers numbers.R reads

    python3 python/connectivity/peptide_sharing_connectivity.py
"""

from __future__ import annotations

import csv
import itertools
import json
import os
from collections import defaultdict

import numpy as np
import pyarrow.feather as feather
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

MIN_SYN = 5                  # a connection counts at >= this many synapses (as panels_dcv_connectivity_umap.R)
MIN_NEURONS_PER_TYPE = 1     # a cell type needs this many neurons to have a connectivity vector
MIN_TYPES_PER_PEPTIDE = 4    # a peptide needs this many mapped types to contribute to the pooled %
N_PERM = 10000
SEED = 42

OUT_PAIRS = os.path.join(REPO, "data", "derived", "dcv_appearance", "peptide_pair_connectivity.csv")
OUT_PEP = os.path.join(REPO, "data", "derived", "dcv_appearance", "peptide_pair_connectivity_by_peptide.csv")
OUT_JSON = os.path.join(REPO, "data", "derived", "dcv_appearance", "peptide_pair_connectivity_summary.json")


# --------------------------------------------------------------------------- peptides
def read_peptide_map(path):
    """Peptide-map rows at protein_expression evidence, Kenyon cells dropped.

    Returns {source_cell_type: frozenset(peptides)}.
    """
    out = {}
    for row in csv.DictReader(open(path, encoding="utf-8")):
        if row.get("known_peptides_evidence") != "protein_expression":
            continue
        ct = (row.get("cell_type") or "").strip()
        if not ct or ct.startswith("KC"):
            continue
        peps = {p.strip().lower() for p in (row.get("known_peptides") or "").split(",")}
        peps = {p for p in peps if p and p != "na"}
        if peps:
            out[ct] = frozenset(peps)
    return out


# --------------------------------------------------------------------------- connectivity
def type_feature_matrix(edgelist_path, id2ct, types, efferent_ids=frozenset()):
    """[out | in] cell-type x partner-type matrix, each half row-normalised separately.

    The OUT half leaves out edges whose presynaptic neuron is efferent (`efferent_ids`):
    an efferent's axon leaves the dataset, so its own presynapses are incomplete. The IN half, and the
    returned type-to-type `agg` (direct connection, communities), keep every edge; efferents stay as partners.

    Mirrors .dcv_umap_features() in R/figures/panels_dcv_connectivity_umap.R exactly, so the
    feature space this measures similarity in is the space the figure-4 embedding is built on.
    Returns (dense matrix over `types`, {(pre_ct, post_ct): weight}).
    """
    tab = feather.read_table(pinned_input(edgelist_path), columns=["pre", "post", "count"])
    pre = tab.column("pre").to_pylist()
    post = tab.column("post").to_pylist()
    cnt = tab.column("count").to_pylist()

    agg = defaultdict(int)
    agg_out = defaultdict(int)          # agg without efferent presynaptic neurons, for the OUT half only
    n_eff_edges = 0
    for a, b, c in zip(pre, post, cnt):
        if c < MIN_SYN:
            continue
        ca, cb = id2ct.get(str(a)), id2ct.get(str(b))
        if ca is None or cb is None:
            continue
        agg[(ca, cb)] += c
        if str(a) in efferent_ids:
            n_eff_edges += 1
        else:
            agg_out[(ca, cb)] += c

    partners = sorted({t for pair in agg for t in pair})
    pidx = {t: i for i, t in enumerate(partners)}
    tidx = {t: i for i, t in enumerate(types)}

    out_m = np.zeros((len(types), len(partners)), dtype=np.float64)
    in_m = np.zeros((len(types), len(partners)), dtype=np.float64)
    for (ca, cb), w in agg.items():
        if cb in tidx:
            in_m[tidx[cb], pidx[ca]] += w
    for (ca, cb), w in agg_out.items():
        if ca in tidx:
            out_m[tidx[ca], pidx[cb]] += w
    eff_types = sorted({id2ct[i] for i in efferent_ids if i in id2ct} & set(types))
    print(f"  OUT half: {n_eff_edges:,} edges from efferent presynaptic neurons left out; "
          f"{len(eff_types)} of {len(types)} pool types have efferent members"
          f"{': ' + ', '.join(eff_types) if eff_types else ''}")

    def rownorm(m):
        s = m.sum(1, keepdims=True)
        s[s == 0] = 1.0
        return m / s

    return np.hstack([rownorm(out_m), rownorm(in_m)]), agg


def cosine_matrix(feat):
    """Pairwise cosine similarity between the rows of `feat`."""
    n = np.linalg.norm(feat, axis=1, keepdims=True)
    n[n == 0] = 1.0
    x = feat / n
    return x @ x.T


def read_partition(path):
    """The committed spectral partition, {cell_type: community}."""
    return {r["root_id"]: int(r["cluster"])
            for r in csv.DictReader(open(path, encoding="utf-8"))}


def spectral_partition_all_types(edgelist_path, id2ct, k_eig=13, k_clusters=31, norm_cutoff=0.005):
    """A COVERAGE-COMPLETE spectral partition of the cell-type graph, for robustness only.

    The committed partition drops sensory, motor and visceral_circulatory types before
    clustering, so about half the peptidergic BANC types (incl. the neurosecretory cells) are
    outside it. This one reuses the same algebra (input-normalised graph cut at `norm_cutoff`,
    strongly connected core, normalised-Laplacian eigenvectors, rows L2-normalised) with no
    super_class filter and Ward clustering cut at `k_clusters`. Never quoted as the committed one.
    """
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from scipy.cluster.hierarchy import fcluster, linkage

    tab = feather.read_table(pinned_input(edgelist_path), columns=["pre", "post", "count"])
    agg = defaultdict(int)
    for a, b, c in zip(tab.column("pre").to_pylist(), tab.column("post").to_pylist(),
                       tab.column("count").to_pylist()):
        ca, cb = id2ct.get(str(a)), id2ct.get(str(b))
        if ca is None or cb is None or ca == cb:
            continue
        agg[(ca, cb)] += c
    into = defaultdict(int)
    for (_, cb), w in agg.items():
        into[cb] += w
    edges = {k: w for k, w in agg.items() if w / into[k[1]] >= norm_cutoff}

    # strongly connected core: iteratively keep types that are both a pre and a post
    while True:
        both = {a for a, _ in edges} & {b for _, b in edges}
        nxt = {k: w for k, w in edges.items() if k[0] in both and k[1] in both}
        if len(nxt) == len(edges):
            break
        edges = nxt
    nodes = sorted(both)
    idx = {t: i for i, t in enumerate(nodes)}
    n = len(nodes)
    print(f"  coverage-complete partition: {n} cell types, {len(edges)} edges in connected core")

    A = sp.coo_matrix(([w for w in edges.values()],
                       ([idx[a] for a, _ in edges], [idx[b] for _, b in edges])),
                      shape=(n, n)).tocsr()
    cs = np.asarray(A.sum(0)).ravel(); cs[cs == 0] = 1.0
    A = A @ sp.diags(1.0 / cs)
    A = 0.5 * (A + A.T)
    deg = np.asarray(A.sum(1)).ravel(); deg[deg == 0] = 1.0
    Dm = sp.diags(1.0 / np.sqrt(deg))
    L = sp.identity(n, format="csr") - Dm @ A @ Dm
    vals, vecs = spla.eigsh(L.tocsc(), k=k_eig, sigma=0.0, which="LM")
    rn = np.linalg.norm(vecs, axis=1, keepdims=True); rn[rn == 0] = 1.0
    emb = vecs / rn
    lab = fcluster(linkage(emb, method="ward"), t=k_clusters, criterion="maxclust")
    return {t: int(lab[i]) for t, i in idx.items()}


# --------------------------------------------------------------------------- one dataset
def run_dataset(name, pep_by_source, id2ct, source2types, edgelist, clusters, rng,
                arm="all", exclude_types=frozenset(), partition="committed", efferent_ids=frozenset()):
    """Everything for one connectome. `source2types` maps a peptide-map cell type to the
    dataset's own cell-type names. `exclude_types` drops cell types from the pool BEFORE any
    statistic is computed, and is how the no-afferent sensitivity arm is run."""
    # A dataset cell type inherits the union of the peptides of every peptide-map row that
    # maps onto it. Types that map to nothing are reported, never silently dropped.
    pool_peps = defaultdict(set)
    unmapped = []
    for src, peps in pep_by_source.items():
        tgt = source2types.get(src)
        if not tgt:
            unmapped.append(src)
            continue
        for t in tgt:
            pool_peps[t] |= set(peps)

    # Rows are built only for the peptidergic pool, but the COLUMNS are every cell type in the
    # connectome, so similarity is measured over the full partner vocabulary.
    present = set(id2ct.values())
    cand = sorted(t for t in pool_peps
                  if t in present and t in clusters and t not in exclude_types)
    n_excluded = sum(1 for t in pool_peps if t in exclude_types)
    if n_excluded:
        print(f"  [{name}/{arm}] {n_excluded} peptidergic types removed by the arm's exclusion")
    feat_all, agg = type_feature_matrix(edgelist, id2ct, cand, efferent_ids)
    aidx = {t: i for i, t in enumerate(cand)}

    pool = [t for t in cand if feat_all[aidx[t]].sum() > 0]
    dropped_no_conn = sorted(t for t in pool_peps if t not in set(pool))
    if dropped_no_conn:
        print(f"  [{name}] WARNING: {len(dropped_no_conn)} peptidergic types have no "
              f"connectivity vector or no community and are EXCLUDED: "
              f"{', '.join(dropped_no_conn[:10])}{' ...' if len(dropped_no_conn) > 10 else ''}")
    if unmapped:
        print(f"  [{name}] WARNING: {len(unmapped)} peptide-map cell types do not map into "
              f"{name} at all: {', '.join(unmapped[:10])}{' ...' if len(unmapped) > 10 else ''}")

    feat = np.array([feat_all[aidx[t]] for t in pool])
    cos = cosine_matrix(feat)
    pidx = {t: i for i, t in enumerate(pool)}
    clus = np.array([clusters[t] for t in pool])
    reps = [frozenset(pool_peps[t]) for t in pool]

    connected = np.zeros((len(pool), len(pool)), dtype=bool)
    for (ca, cb), w in agg.items():
        if ca in pidx and cb in pidx and ca != cb:
            connected[pidx[ca], pidx[cb]] = True
            connected[pidx[cb], pidx[ca]] = True

    # ---- statistics, as functions of a repertoire assignment, so the null reuses them
    def peptide_groups(assignment):
        """{peptide: [pool indices carrying it]} for one repertoire assignment."""
        g = defaultdict(list)
        for i, rep in enumerate(assignment):
            for p in rep:
                g[p].append(i)
        return g

    def stats(assignment, qualifying=None):
        """Statistics of one repertoire assignment, so the null reuses the observed code path.

        Cosine statistics are over UNIQUE type pairs sharing >= 1 peptide; the community and
        connection percentages are pooled over PEPTIDE x pair, restricted to the peptides that
        meet the minimum, because those are the ones a percentage can be quoted for.
        """
        g = peptide_groups(assignment)
        uniq, pooled_diff, pooled_n = set(), 0, 0
        for p, members in g.items():
            if len(members) < 2:
                continue
            for a, b in itertools.combinations(sorted(members), 2):
                uniq.add((a, b))
                if qualifying is None or p in qualifying:
                    pooled_n += 1
                    pooled_diff += int(clus[a] != clus[b])
        if not uniq:
            return dict(mean=np.nan, median=np.nan, frac_zero=np.nan, pct_diff=np.nan,
                        pct_conn=np.nan, n_uniq=0, n_pooled=0)
        ii = np.array([a for a, _ in uniq])
        jj = np.array([b for _, b in uniq])
        v = cos[ii, jj]
        return dict(mean=float(v.mean()), median=float(np.median(v)),
                    frac_zero=100.0 * float((v <= 0).mean()),
                    pct_diff=100.0 * pooled_diff / pooled_n if pooled_n else np.nan,
                    pct_conn=100.0 * float(connected[ii, jj].mean()),
                    n_uniq=len(uniq), n_pooled=pooled_n)

    obs_groups = peptide_groups(reps)
    qualifying = {p for p, m in obs_groups.items() if len(m) >= MIN_TYPES_PER_PEPTIDE}
    o = stats(reps, qualifying)

    # The background every pool pair sits against: all unordered pairs within the pool.
    iu = np.triu_indices(len(pool), 1)
    bg_cos = float(cos[iu].mean())
    bg_diff = 100.0 * float((clus[iu[0]] != clus[iu[1]]).mean())
    bg_conn = 100.0 * float(connected[iu].mean())

    # ---- the matched null: permute whole repertoires across the pool
    keys = ("mean", "median", "pct_diff", "pct_conn")
    null = {k: np.empty(N_PERM) for k in keys}
    for k in range(N_PERM):
        perm = [reps[i] for i in rng.permutation(len(pool))]
        s = stats(perm, qualifying)
        for key in keys:
            null[key][k] = s[key]

    def two_sided_p(obs, nul):
        # +1 correction, capped at 1 (a degenerate null would otherwise give p = 2)
        return min(1.0, (1 + min((nul >= obs).sum(), (nul <= obs).sum()) * 2) / (N_PERM + 1))

    res = {
        "dataset": name,
        "arm": arm,
        "partition": partition,
        "n_peptide_map_types": len(pep_by_source),
        "n_unmapped_source_types": len(unmapped),
        "n_pool_types": len(pool),
        "n_peptides": len({p for r in reps for p in r}),
        "n_peptides_qualifying": len(qualifying),
        "min_types_per_peptide": MIN_TYPES_PER_PEPTIDE,
        "n_unique_same_peptide_pairs": o["n_uniq"],
        "n_pooled_peptide_pairs": o["n_pooled"],
        "n_background_pairs": int(len(iu[0])),
        "n_communities": int(len(set(clusters.values()))),
        "cos_same_peptide": o["mean"],
        "cos_null_mean": float(null["mean"].mean()),
        "cos_null_sd": float(null["mean"].std()),
        "cos_background_all_pool_pairs": bg_cos,
        "cos_ratio_obs_over_null": o["mean"] / float(null["mean"].mean()),
        "cos_p": two_sided_p(o["mean"], null["mean"]),
        "cos_z": (o["mean"] - float(null["mean"].mean())) / float(null["mean"].std()),
        "cos_median_same_peptide": o["median"],
        "cos_median_null_mean": float(null["median"].mean()),
        "cos_median_p": two_sided_p(o["median"], null["median"]),
        "pct_same_peptide_pairs_sharing_nothing": o["frac_zero"],
        "pct_different_community": o["pct_diff"],
        "pct_different_community_null_mean": float(null["pct_diff"].mean()),
        "pct_different_community_background": bg_diff,
        "pct_different_community_p": two_sided_p(o["pct_diff"], null["pct_diff"]),
        "pct_directly_connected": o["pct_conn"],
        "pct_directly_connected_null_mean": float(null["pct_conn"].mean()),
        "pct_directly_connected_background": bg_conn,
        "pct_directly_connected_p": two_sided_p(o["pct_conn"], null["pct_conn"]),
        "n_perm": N_PERM,
    }

    # ---- per-pair and per-peptide tables
    pair_rows, pep_rows = [], []
    for p, members in sorted(obs_groups.items()):
        if len(members) < 2:
            pep_rows.append(dict(dataset=name, partition=partition, arm=arm, peptide=p, n_types=len(members), n_pairs=0,
                                 qualifies=p in qualifying, mean_cosine="",
                                 pct_different_community="", n_communities_spanned=len(members)))
            continue
        cs, ds = [], []
        for a, b in itertools.combinations(sorted(members), 2):
            cs.append(cos[a, b])
            ds.append(clus[a] != clus[b])
            pair_rows.append(dict(dataset=name, partition=partition, arm=arm, peptide=p, type_a=pool[a], type_b=pool[b],
                                  cosine=round(float(cos[a, b]), 6),
                                  community_a=int(clus[a]), community_b=int(clus[b]),
                                  same_community=int(clus[a] == clus[b]),
                                  directly_connected=int(connected[a, b]),
                                  qualifies=int(p in qualifying)))
        pep_rows.append(dict(dataset=name, partition=partition, arm=arm, peptide=p, n_types=len(members), n_pairs=len(cs),
                             qualifies=int(p in qualifying),
                             mean_cosine=round(float(np.mean(cs)), 4),
                             pct_different_community=round(100.0 * float(np.mean(ds)), 1),
                             n_communities_spanned=len({int(clus[m]) for m in members})))

    # A per-peptide median, so the pooled % is not read as if it were peptide-level.
    q = [r["pct_different_community"] for r in pep_rows if r["qualifies"]]
    res["pct_different_community_peptide_median"] = float(np.median(q)) if q else np.nan
    res["peptides_qualifying"] = sorted(qualifying)
    return res, pair_rows, pep_rows


# --------------------------------------------------------------------------- mapping
def banc_source_to_types():
    """Peptide-map cell type -> BANC cell types.

    Brain types join on `fafb_cell_type` (never BANC's own `cell_type`); nerve-cord types,
    which have no fafb_cell_type, on `cell_type` / `manc_cell_type` within the VNC only.
    Returns (root_id -> cell_type, source type -> BANC types, afferent types).
    """
    tab = feather.read_table(
        os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather"),
        columns=["root_id", "cell_type", "fafb_cell_type", "manc_cell_type", "region", "super_class", "flow"])
    d = tab.to_pydict()
    id2ct, s2t, afferent, efferent = {}, defaultdict(set), set(), set()
    for rid, ct, fct, mct, reg, sc, fl in zip(d["root_id"], d["cell_type"], d["fafb_cell_type"],
                                              d["manc_cell_type"], d["region"], d["super_class"],
                                              d["flow"]):
        ct = (ct or "").strip()
        if not ct:
            continue
        id2ct[str(rid)] = ct
        if (fl or "") == "efferent":
            efferent.add(str(rid))
        if (sc or "") == "sensory" or (fl or "") == "afferent":
            afferent.add(ct)
        if fct:
            s2t[fct.strip()].add(ct)
        if (reg or "") == "ventral_nerve_cord":
            s2t[ct].add(ct)
            if mct:
                s2t[mct.strip()].add(ct)
    if not efferent:
        raise SystemExit("banc_source_to_types: no flow == 'efferent' neuron -- cannot apply the efferent rule.")
    return id2ct, s2t, afferent, frozenset(efferent)


def fafb_source_to_types():
    """FAFB: peptide map is in FAFB names, so each type maps to itself. Same returns as BANC."""
    tab = feather.read_table(os.path.join(REPO, "data", "fafb", "fafb_783_meta.feather"),
                             columns=["fafb_783_id", "cell_type", "super_class", "flow"])
    d = tab.to_pydict()
    id2ct, s2t, afferent, efferent = {}, defaultdict(set), set(), set()
    for rid, ct, sc, fl in zip(d["fafb_783_id"], d["cell_type"], d["super_class"], d["flow"]):
        ct = (ct or "").strip()
        if not ct:
            continue
        id2ct[str(rid)] = ct
        s2t[ct].add(ct)
        if (fl or "") == "efferent":
            efferent.add(str(rid))
        if (sc or "") == "sensory" or (fl or "") == "afferent":
            afferent.add(ct)
    if not efferent:
        raise SystemExit("fafb_source_to_types: no flow == 'efferent' neuron -- cannot apply the efferent rule.")
    return id2ct, s2t, afferent, frozenset(efferent)


def main() -> int:
    results, pairs, peps = [], [], []

    banc_pep = read_peptide_map(os.path.join(REPO, "data", "banc", "banc_888_peptide_map.csv"))
    fafb_pep = read_peptide_map(os.path.join(REPO, "data", "fafb", "fafb_783_peptide_map.csv"))
    print(f"peptide map at protein_expression, KCs dropped: "
          f"{len(banc_pep)} BANC-side rows, {len(fafb_pep)} FAFB-side rows")

    banc_id2ct, banc_s2t, banc_aff, banc_eff = banc_source_to_types()
    fafb_id2ct, fafb_s2t, fafb_aff, fafb_eff = fafb_source_to_types()

    # Two arms, both reported: "all", and "no_afferent" (sensory/afferent types dropped; not a
    # spatial control -- it removes the sNPF ORN classes that would dominate FAFB's pairs).
    banc_el = os.path.join(REPO, "data", "banc", "banc_888_edgelist_simple_v3.feather")
    fafb_el = os.path.join(REPO, "data", "fafb", "fafb_783_simple_edgelist.feather")
    banc_cl = read_partition(os.path.join(REPO, "data", "derived", "clusters",
                                          "banc_spectral_umap_celltype_soma_dcv.csv"))
    fafb_cl = read_partition(os.path.join(REPO, "data", "derived", "clusters",
                                          "fafb_spectral_umap_celltype_soma_dcv.csv"))
    banc_cl_full = spectral_partition_all_types(banc_el, banc_id2ct,
                                                k_clusters=len(set(banc_cl.values())))

    cfg = [
        ("BANC", banc_pep, banc_id2ct, banc_s2t, banc_el, banc_cl, banc_aff, banc_eff, "committed"),
        ("BANC", banc_pep, banc_id2ct, banc_s2t, banc_el, banc_cl_full, banc_aff, banc_eff,
         "coverage_complete"),
        ("FAFB", fafb_pep, fafb_id2ct, fafb_s2t, fafb_el, fafb_cl, fafb_aff, fafb_eff, "committed"),
    ]
    for nm, pep, id2ct, s2t, el, cl, aff, eff, part in cfg:
        for arm, excl in (("all", frozenset()), ("no_afferent", frozenset(aff))):
            r, pr, pp = run_dataset(nm, pep, id2ct, s2t, el, cl,
                                    np.random.default_rng(SEED), arm=arm, exclude_types=excl,
                                    partition=part, efferent_ids=eff)
            results.append(r); pairs += pr; peps += pp

    for r in results:
        print(f"\n=== {r['dataset']} / {r['partition']} partition / {r['arm']} ===")
        print(f"  pool {r['n_pool_types']} peptidergic cell types, {r['n_peptides']} peptides, "
              f"{r['n_unique_same_peptide_pairs']} same-peptide pairs, "
              f"{r['n_communities']} spectral communities")
        print(f"  cosine same-peptide MEAN   {r['cos_same_peptide']:.4f} vs permuted null "
              f"{r['cos_null_mean']:.4f} (ratio {r['cos_ratio_obs_over_null']:.2f}, "
              f"z {r['cos_z']:+.2f}, P {r['cos_p']:.4f})")
        print(f"  cosine same-peptide MEDIAN {r['cos_median_same_peptide']:.4f} vs null "
              f"{r['cos_median_null_mean']:.4f} (P {r['cos_median_p']:.4f}); "
              f"{r['pct_same_peptide_pairs_sharing_nothing']:.1f}% of same-peptide pairs share "
              f"no partner at all")
        print(f"  different community  {r['pct_different_community']:.1f}% vs null "
              f"{r['pct_different_community_null_mean']:.1f}% "
              f"(P {r['pct_different_community_p']:.4f}); per-peptide median "
              f"{r['pct_different_community_peptide_median']:.1f}%; "
              f"{r['n_peptides_qualifying']} peptides with >= {MIN_TYPES_PER_PEPTIDE} types, "
              f"{r['n_pooled_peptide_pairs']} pooled pairs")
        print(f"  directly connected   {r['pct_directly_connected']:.1f}% vs null "
              f"{r['pct_directly_connected_null_mean']:.1f}% (P {r['pct_directly_connected_p']:.4f})")

    os.makedirs(os.path.dirname(OUT_PAIRS), exist_ok=True)
    with open(OUT_PAIRS, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pairs[0].keys()))
        w.writeheader(); w.writerows(pairs)
    with open(OUT_PEP, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(peps[0].keys()))
        w.writeheader(); w.writerows(peps)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump({f"{r['dataset']}_{r['partition']}_{r['arm']}": r for r in results}, fh, indent=2, default=float)
    print(f"\nwrote {OUT_PAIRS}\n      {OUT_PEP}\n      {OUT_JSON}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
