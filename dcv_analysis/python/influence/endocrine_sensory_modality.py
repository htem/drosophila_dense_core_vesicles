#!/usr/bin/env python3
"""
Do nerve-cord and brain endocrine cells differ in the SENSORY MODALITIES that drive them? (BANC)
Tests the manuscript's claim that nerve-cord endocrine cells receive direct proprioceptive input
and less chemosensory input than brain endocrine cells.

WHAT IT COMPUTES
  1. The endocrine set, ONE rule applied CNS-wide so brain and nerve cord are comparable:
     a neuron is endocrine iff (a) its CELL TYPE is DCV-rich (median soma NP-DCV density over
     the type's members > the BANC NP cut, data/thresholds/peptidergic_threshold.json `banc`) and (b) its own
     total synaptic output <= the 33rd percentile of non-zero output over ALL eligible
     CNS neurons. This is `build_vnc_endocrine()`'s rule with the output cut taken CNS-wide
     rather than within the VNC, so neither group is hand-picked or region-calibrated.
  2. Sensory MODALITY from the BANC meta column `cell_function` (native categories; the two
     nociception labels merged, and an `enteric` modality split out of `gustatory` by
     cell_class / body_part_sensory). Categories are reported, not assumed.
  3. Per-modality sensory drive onto every eligible neuron by HOP-RESTRICTED INFLUENCE
     (signal-hop-restricted-influence skill; V = x + gJx + g^2 J^2 x + g^3 J^3 x, input-
     normalised J, count>=5, g=0.5, K=3 -- the same constants as influence_fingerprint_clusters.py)
     and, separately, DIRECT (monosynaptic) input synapses from each modality, because the
     manuscript's word is "direct".
  4. The SAME quantities for a region-matched NON-ENDOCRINE control set, to separate where a
     cell lives (proprioceptors project to the cord) from anything endocrine-specific.
  5. Everything is emitted per neuron with `side`, so the L-R reproducibility check in the
     R panel is a filter rather than a re-run. Influence seeds are SIDE-MATCHED as well as
     pooled: for a left-side target the left-side seed group is the one that matters.

OUTPUT (long format, one row per neuron x modality x seed-side):
  data/banc/endocrine_sensory_modality.feather
  data/banc/endocrine_sensory_modality_sets.csv   (the endocrine/control set definition)

  data/banc/endocrine_sensory_modality_report.json (run summary)

Run:  <venv>/bin/python python/influence/endocrine_sensory_modality.py
      (the cut is read from data/thresholds/peptidergic_threshold.json; no env var, no fallback)
"""
import os
import json
import numpy as np
import pandas as pd
import scipy.sparse as sp
import pyarrow as pa
import pyarrow.feather as feather
import pyarrow.parquet as pq
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repo root
DATA = os.path.join(ROOT, "data", "banc")
EDGELIST = os.path.join(DATA, "banc_888_edgelist_simple_v3.feather")
ANNOT = os.path.join(DATA, "banc_888_annotations_cache.feather")
DCV = os.path.join(DATA, "banc_888_soma_dcv_density_scores_v2.parquet")   # v2 soma export (gs://brain-and-nerve-cord_exports/dcv/)

NP_SHARE = os.path.join(ROOT, "data", "derived", "dcv_calls", "np_dcv_soma_density_banc.csv.gz")   # per-nucleus NP share
# DCV-rich cut: the NP cut, compared with type medians of soma NP-DCV density; read from the one source.
_tj = json.load(open(os.path.join(ROOT, "data", "thresholds", "peptidergic_threshold.json")))
if _tj.get("density_metric") != "soma_np_dcv_density":
    raise SystemExit(f"data/thresholds/peptidergic_threshold.json density_metric={_tj.get('density_metric')!r}; this script "
                     "compares soma NP-DCV density, so the cut must be fitted on it.")
BANC_THRESHOLD = float(_tj["banc"])
COUNT_THRESH = 5          # influence edge filter (pipeline value)
G_GAIN = 0.5              # per-hop gain, as in influence_fingerprint_clusters.py
N_HOPS = 3                # direct + di- + tri-synaptic
ADJ_CONST = 24.0          # influence pipeline log-offset
MIN_SEED_N = 20           # min sensory neurons in the graph for a modality to be seeded
OUT_QUANTILE = 0.33       # "low synaptic output", as in build_vnc_endocrine()


def log(m):
    print(f"[endocrine_sensory_modality] {m}", flush=True)


# ---------------------------------------------------------------------------
# 1. Meta + DCV, with the project's soma-DCV exclusions applied
# ---------------------------------------------------------------------------
ann = feather.read_table(ANNOT).to_pandas()
ann["root_id"] = ann["root_id"].astype(str)
ann["nucleus_id"] = ann["nucleus_id"].astype(str)

if not os.path.exists(DCV):
    raise SystemExit(f"BANC v2 soma DCV export absent: {DCV}. Fetch it with "
                     "gsutil cp gs://brain-and-nerve-cord_exports/dcv/banc_888_soma_dcv_density_scores_v2.parquet data/banc/")
_t = pq.read_table(DCV, columns=["nucleus_id", "dcv_density_score"])
# nucleus_id is uint64: cast to text inside arrow, never through float64
dcv = pd.DataFrame({"nucleus_id": _t.column("nucleus_id").cast(pa.string()).to_pandas(),
                    "banc_soma_dcv_density": _t.column("dcv_density_score").to_pandas()})
dcv = dcv.sort_values("banc_soma_dcv_density", ascending=False).drop_duplicates("nucleus_id")
# soma NP-DCV density = soma DCV density x the neuron's NP share (the loader's banc_soma_np_dcv_density)
_np = pd.read_csv(NP_SHARE, usecols=["nucleus_id", "np_share"], dtype={"nucleus_id": str}).drop_duplicates("nucleus_id")
dcv = dcv.merge(_np, on="nucleus_id", how="left")
_has = dcv["banc_soma_dcv_density"].gt(0)
if (_has & dcv["np_share"].isna()).any():
    log(f"WARNING: {int((_has & dcv['np_share'].isna()).sum()):,} of {int(_has.sum()):,} somata with detections have no "
        f"NP share in {os.path.relpath(NP_SHARE, ROOT)}; their NP-DCV density is NA")
dcv["banc_soma_np_dcv_density"] = dcv["banc_soma_dcv_density"] * dcv["np_share"].where(_has, 1.0)
dcv = dcv.drop(columns="np_share")

m = ann.merge(dcv, on="nucleus_id", how="left")

# Soma-DCV exclusion: flow == "afferent" has no soma in the volume. Sensory neurons with
# in-volume somata (AC, SNpp54) keep their score.
no_soma = m["flow"] == "afferent"
m.loc[no_soma, ["banc_soma_dcv_density", "banc_soma_np_dcv_density"]] = np.nan


def region_group(x):
    """Soma region -> 'brain' (central brain), 'nerve cord' or 'optic lobe'; else None.
    The optic lobe is kept separate: it is largely isolated from body sensors, so folding it
    into 'brain' would distort the brain background."""
    if not isinstance(x, str) or x == "":
        return None
    if x == "ventral_nerve_cord":
        return "nerve cord"
    if x in ("central_brain", "brain"):
        return "brain"
    if x == "optic_lobe":
        return "optic lobe"
    return None      # neck_connective / rind / NA -- ambiguous soma location, excluded


m["region_grp"] = m["region"].map(region_group)

# ---------------------------------------------------------------------------
# 2. Total synaptic output per neuron (full edgelist, as in build_vnc_endocrine)
# ---------------------------------------------------------------------------
e_all = feather.read_table(pinned_input(EDGELIST), columns=["pre", "post", "count", "norm"]).to_pandas()
e_all["pre"] = e_all["pre"].astype(str)
e_all["post"] = e_all["post"].astype(str)
tot_out = e_all.groupby("pre")["count"].sum().rename("total_out")
tot_in = e_all.groupby("post")["count"].sum().rename("total_in")
m = m.join(tot_out, on="root_id").join(tot_in, on="root_id")
m["total_out"] = m["total_out"].fillna(0.0)
m["total_in"] = m["total_in"].fillna(0.0)

# ---------------------------------------------------------------------------
# 3. The endocrine set -- ONE rule, CNS-wide
#
# DCV-rich is a CELL-TYPE call (median over the type's scored members), so a neuron need not
# carry its own soma score -- most brain neurosecretory cells do not.
# ---------------------------------------------------------------------------
# scored = somata with detections (as before) that carry an NP-DCV density; the median is over NP-DCV density
scored = m[m["banc_soma_dcv_density"].notna() & (m["banc_soma_dcv_density"] > 0) & m["banc_soma_np_dcv_density"].notna()]
ct_med = scored.groupby("cell_type")["banc_soma_np_dcv_density"].median()
ct_n = scored.groupby("cell_type")["banc_soma_np_dcv_density"].size()
rich_types = set(ct_med[ct_med > BANC_THRESHOLD].index)

eligible = m[
    ~no_soma
    & m["cell_type"].notna()
    & (m["cell_type"] != "")
    & (m["cell_type"] != "unknown")
    & m["region_grp"].notna()
].drop_duplicates("root_id").copy()
eligible["ct_n_scored"] = eligible["cell_type"].map(ct_n).fillna(0).astype(int)
eligible["ct_median_np_dcv"] = eligible["cell_type"].map(ct_med)   # the quantity the cut is compared with
eligible["dcv_rich"] = eligible["cell_type"].isin(rich_types)
eligible["nsc"] = eligible["cell_class"].astype(str).str.contains("neurosecretory", na=False)

nz = eligible.loc[eligible["total_out"] > 0, "total_out"]
out_cut = float(np.quantile(nz, OUT_QUANTILE))
eligible["endocrine"] = eligible["dcv_rich"] & (eligible["total_out"] <= out_cut)
eligible["group"] = np.where(eligible["endocrine"], "endocrine", "control")

log(f"DCV-rich NP cut {BANC_THRESHOLD:.3e} on type-median soma NP-DCV density; DCV-rich cell types {len(rich_types)}")
log(f"low-output cut (CNS-wide {OUT_QUANTILE:.0%} of non-zero output) = {out_cut:.0f} synapses")
log("set sizes:\n" + str(pd.crosstab(eligible["group"], eligible["region_grp"])))
log("annotated neurosecretory cells:\n" + str(pd.crosstab(eligible["nsc"], eligible["region_grp"])))

# ---------------------------------------------------------------------------
# 4. Sensory modality, from the meta
# The sensory POPULATION, by super_class (a population choice, not the soma-DCV test above).
# ---------------------------------------------------------------------------
is_sens = m["super_class"].astype(str).str.contains("sensory", na=False)
sens = m[is_sens].drop_duplicates("root_id").copy()

ENTERIC_CLASSES = {"internal_taste_sensillum_gustatory_neuron", "nutrient_sensory_neuron"}
ENTERIC_PARTS = ("pharynx", "anterior_digestive_tract", "hemolymph", "crop")


def modality(row):
    cf = row["cell_function"]
    if not isinstance(cf, str) or cf == "":
        return None
    bp = row["body_part_sensory"] if isinstance(row["body_part_sensory"], str) else ""
    cc = row["cell_class"] if isinstance(row["cell_class"], str) else ""
    # enteric / internal chemosensory, split out of the gustatory + visceral labels
    if cf in ("gustatory", "visceral_chemosensation", "interoceptive", "gustatory_tactile"):
        if cc in ENTERIC_CLASSES or any(p in bp for p in ENTERIC_PARTS):
            return "enteric"
        return "gustatory"
    if cf in ("nociception", "putative_nociception"):
        return "nociceptive"
    if cf in ("proprioception",):
        return "proprioceptive"
    if cf in ("tactile",):
        return "tactile"
    if cf in ("olfactory",):
        return "olfactory"
    if cf in ("auditory",):
        return "auditory"
    if cf in ("visual_chromatic",):
        return "visual"
    if cf in ("hygrosensory",):
        return "hygrosensory"
    if cf in ("thermosensory",):
        return "thermosensory"
    if cf in ("visceral_mechanosensation",):
        return "visceral mechanosensory"
    return None     # aorta / oxygenation / unknown_* -- too few or uninformative


sens["modality"] = sens.apply(modality, axis=1)
sens = sens[sens["modality"].notna()]
log("sensory modality x region:\n" + str(pd.crosstab(sens["modality"], sens["region"])))

# ---------------------------------------------------------------------------
# 5. Graph + hop-restricted influence
# ---------------------------------------------------------------------------
e = e_all[e_all["count"] >= COUNT_THRESH]
nodes = pd.unique(np.concatenate([e["pre"].values, e["post"].values]))
ix = {r: i for i, r in enumerate(nodes)}
N = len(nodes)
log(f"graph: {N} nodes, {len(e)} edges (count >= {COUNT_THRESH})")
J = sp.csr_matrix(
    (e["norm"].values.astype(np.float64),
     (e["pre"].map(ix).values, e["post"].map(ix).values)),
    shape=(N, N))
JT = J.T.tocsr()


def hop_influence(seed_ids, g=G_GAIN, n_hops=N_HOPS):
    """Downstream drive from a seed set onto every node (row vector propagation)."""
    idx = [ix[s] for s in seed_ids if s in ix]
    if not idx:
        return None
    x = np.zeros(N)
    x[idx] = 1.0
    V = x.copy()
    term = x.copy()
    for _ in range(n_hops):
        term = JT.dot(term) * g
        V = V + term
    return V


targets = eligible[eligible["root_id"].isin(ix)].reset_index(drop=True)
tgt_rows = targets["root_id"].map(ix).values
log(f"target neurons in graph: {len(targets)}")

# Seed groups: (modality, seed_side) with seed_side in {both, left, right}
seed_groups = {}
for mod, sub in sens.groupby("modality"):
    ids_all = [r for r in sub["root_id"] if r in ix]
    if len(ids_all) < MIN_SEED_N:
        log(f"  [skip] {mod}: only {len(ids_all)} seeds in graph (< {MIN_SEED_N})")
        continue
    seed_groups[(mod, "both")] = ids_all
    for sd in ("left", "right"):
        ids_sd = [r for r in sub.loc[sub["side"] == sd, "root_id"] if r in ix]
        if len(ids_sd) >= MIN_SEED_N:
            seed_groups[(mod, sd)] = ids_sd
log(f"seed groups: {len(seed_groups)} "
    f"({sorted({k[0] for k in seed_groups})})")

# ---------------------------------------------------------------------------
# 6. Direct (monosynaptic) sensory input, per modality
# ---------------------------------------------------------------------------
sens_mod = sens.set_index("root_id")["modality"]
direct = (e_all[e_all["pre"].isin(sens_mod.index) & e_all["post"].isin(set(targets["root_id"]))]
          .assign(modality=lambda d: d["pre"].map(sens_mod))
          .groupby(["post", "modality"])["count"].sum()
          .rename("direct_syn").reset_index())
log(f"direct sensory->target edges summarised: {len(direct)} (post, modality) pairs")

# ---------------------------------------------------------------------------
# 7. Assemble the long table
# ---------------------------------------------------------------------------
rows = []
for (mod, sd), ids in sorted(seed_groups.items()):
    V = hop_influence(ids)
    if V is None:
        continue
    v = V[tgt_rows]
    with np.errstate(divide="ignore"):
        adj = np.log(v) + ADJ_CONST
    adj[~np.isfinite(adj)] = 0.0
    adj = np.clip(adj, 0, None)
    rows.append(pd.DataFrame({
        "root_id": targets["root_id"].values,
        "modality": mod,
        "seed_side": sd,
        "n_seed": len(ids),
        "influence": v,
        "influence_adj": adj,
    }))
long = pd.concat(rows, ignore_index=True)

long = long.merge(direct.rename(columns={"post": "root_id"}), on=["root_id", "modality"], how="left")
long["direct_syn"] = long["direct_syn"].fillna(0.0)

# Per-neuron modality SHARE of total sensory drive (within a seed_side): what "receives X
# rather than Y" implies.
long["inf_share"] = long.groupby(["root_id", "seed_side"])["influence"].transform(
    lambda s: s / s.sum() if s.sum() > 0 else np.nan)
# keep the long table narrow -- per-neuron metadata lives in the sets CSV and is joined in R
long["modality"] = long["modality"].astype("category")
long["seed_side"] = long["seed_side"].astype("category")

out_f = os.path.join(DATA, "endocrine_sensory_modality.feather")
feather.write_feather(long, out_f, compression="lz4")
log(f"wrote {out_f}  ({len(long)} rows, {os.path.getsize(out_f)/1e6:.1f} MB)")

meta_cols = ["root_id", "cell_type", "super_class", "cell_class", "side", "region_grp",
             "group", "nsc", "dcv_rich", "endocrine", "banc_soma_dcv_density", "banc_soma_np_dcv_density",
             "ct_median_np_dcv", "ct_n_scored", "total_out", "total_in"]
sets_f = os.path.join(DATA, "endocrine_sensory_modality_sets.csv")
targets[meta_cols].to_csv(sets_f, index=False)
log(f"wrote {sets_f}")

summary = {
    "banc_threshold": BANC_THRESHOLD,
    "density_metric": "soma_np_dcv_density",
    "output_cut_synapses": out_cut,
    "n_dcv_rich_cell_types": len(rich_types),
    "n_eligible": int(len(eligible)),
    "n_targets_in_graph": int(len(targets)),
    "set_sizes": pd.crosstab(targets["group"], targets["region_grp"]).to_dict(),
    "n_endocrine_types": {
        r: int(targets.loc[(targets["group"] == "endocrine") & (targets["region_grp"] == r),
                           "cell_type"].nunique())
        for r in ("brain", "nerve cord")},
    "nsc_in_graph": pd.crosstab(targets["nsc"], targets["region_grp"]).to_dict(),
    "modality_seed_counts": {f"{k[0]}|{k[1]}": len(v) for k, v in seed_groups.items()},
    "g_gain": G_GAIN, "n_hops": N_HOPS, "count_thresh": COUNT_THRESH,
}
with open(os.path.join(DATA, "endocrine_sensory_modality_report.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)
log("REPORT:\n" + json.dumps(summary, indent=2, default=str))
log("done.")
