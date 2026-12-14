#!/usr/bin/env python3
"""Figure 4 (efferent neurons): is sensory influence onto endocrine neurons more similar between brain and
nerve cord than influence onto motor neurons? (BANC)

Headline: per class, Spearman rho between the mean BRAIN and mean CORD sensory-influence profiles; the
claim is rho(endocrine) > rho(motor). Two nulls: region labels shuffled within class (add-one P), and motor
subsampled to endocrine's n. A new influence run (sensory -> efferent neurons), not a subset of the
sensory -> DCV-rich cache. Seed axis is `cell_class` (96% populated) rather than cell_function_detailed (44%).
Method: signal-hop-restricted influence, V = x + gJx + g^2J^2x + g^3J^3x, g = 0.5, input-normalised J,
edges count >= 5; profiles are log1p.
Env: SENSORY_AXIS, MIN_SEED_N, TARGET_TYPES (see below); each changes the output suffix.
Run:  python3 python/influence/efferent_sensory_influence.py      (from the repo root)
Writes: data/derived/influence/efferent_sensory_influence{suffix}.csv   (one row per efferent neuron)
        data/derived/influence/efferent_sensory_influence{suffix}_summary.json
"""
import json, os
import numpy as np, pandas as pd, scipy.sparse as sp
import pyarrow.feather as feather
from scipy.stats import spearmanr
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

DATA = "data/banc"                    # inputs (annotations, edgelist)
OUTD = "data/derived/influence"       # outputs
COUNT_THRESH, G_GAIN, N_HOPS, MIN_SEED_N, SEED = 5, 0.5, 3, 5, 42
# MIN_SEED_N may be lowered (env) for the interoceptive arm only: few annotated aorta / hemolymph sensory
# neurons survive into the graph. Lowering admits them, it does not make them reliable: state the seed n.
MIN_SEED_N = int(os.environ.get("MIN_SEED_N", MIN_SEED_N))

# SENSORY_AXIS selects the seed axis (default cell_class, a committed figure input). cell_sub_class is
# needed for the interoceptive claim: cell_class has no hemolymph category.
AXIS = os.environ.get("SENSORY_AXIS", "cell_class")
SUFFIX = "" if AXIS == "cell_class" else f"_{AXIS}"
# The target set goes into the file name too, so a TARGET_TYPES run cannot overwrite the efferent table
# that figure 5(e) reads.
if os.environ.get("TARGET_TYPES", ""):
    _tt = os.path.splitext(os.path.basename(os.environ["TARGET_TYPES"]))[0]
    SUFFIX = f"{SUFFIX}_targets_{_tt}"
rng = np.random.default_rng(SEED)
def log(m): print(f"[efferent_sensory_influence] {m}", flush=True)

ann = feather.read_table(os.path.join(DATA, "banc_888_annotations_cache.feather"), columns=[
    "root_id","super_class","cell_class","cell_type","flow","region"]
    + ([AXIS] if AXIS not in ("cell_class",) else [])).to_pandas()
ann["root_id"] = ann["root_id"].astype(str)

e = feather.read_table(pinned_input(os.path.join(DATA, "banc_888_edgelist_simple_v3.feather")),
                       columns=["pre","post","count","norm"]).to_pandas()
e = e[e["count"] >= COUNT_THRESH]
e["pre"], e["post"] = e["pre"].astype(str), e["post"].astype(str)
nodes = pd.unique(np.concatenate([e["pre"].values, e["post"].values]))
ix = {r: i for i, r in enumerate(nodes)}; N = len(nodes)
log(f"graph: {N} nodes, {len(e)} edges (count>={COUNT_THRESH})")
J = sp.csr_matrix((e["norm"].values.astype(np.float64),
                   (e["pre"].map(ix).values, e["post"].map(ix).values)), shape=(N, N))
JT = J.T.tocsr()

def hop_influence(seed_ids):  # V = x + gJx + g^2 J^2 x + g^3 J^3 x from the seeds; None if none are in the graph
    x = np.zeros(N)
    idx = [ix[s] for s in seed_ids if s in ix]
    if not idx: return None
    x[idx] = 1.0
    V, term = x.copy(), x.copy()
    for _ in range(N_HOPS):
        term = JT.dot(term) * G_GAIN
        V = V + term
    return V

# --- sensory seed groups, by AXIS --------------------------------------------
sens = ann[ann["super_class"].str.contains("sensory", na=False)].copy()
sens = sens[sens[AXIS].notna() & (sens[AXIS] != "") & (sens[AXIS] != "unknown")]
groups = {c: [r for r in s["root_id"] if r in ix] for c, s in sens.groupby(AXIS)}
dropped = {c: len(v) for c, v in groups.items() if len(v) < MIN_SEED_N}
groups = {c: v for c, v in groups.items() if len(v) >= MIN_SEED_N}
log(f"seed axis {AXIS}: {len(groups)} groups kept, {len(dropped)} dropped below MIN_SEED_N={MIN_SEED_N}")
for k in ("aorta_sensory_neuron", "hemolymph_sensory_neuron"):
    if k in groups:
        log(f"  interoceptive group {k}: n = {len(groups[k])} (in graph)")
    elif k in dropped:
        log(f"  interoceptive group {k}: DROPPED, only {dropped[k]} in graph")
    else:
        log(f"  interoceptive group {k}: ABSENT from axis {AXIS}")

# --- target rows ------------------------------------------------------------
# TARGET_TYPES (a file of cell types, one per line) replaces the efferent target set, reusing the same
# seeding and propagation. Every row is then labelled klass = "target", keeping one schema.
TARGET_TYPES = os.environ.get("TARGET_TYPES", "")
if TARGET_TYPES:
    if not os.path.exists(TARGET_TYPES):
        raise SystemExit(f"TARGET_TYPES={TARGET_TYPES} does not exist")
    want = [l.strip() for l in open(TARGET_TYPES) if l.strip()]
    eff = ann[ann["cell_type"].isin(want)].copy()
    eff["klass"] = "target"
    missing = sorted(set(want) - set(eff["cell_type"]))
    log(f"TARGET_TYPES: {len(want)} requested, {eff['cell_type'].nunique()} found, "
        f"{len(eff)} neurons" + (f"; ABSENT: {', '.join(missing)}" if missing else ""))
    if eff.empty:
        raise SystemExit("TARGET_TYPES matched no neuron -- refusing to write an empty matrix")
else:
    eff = ann[(ann["flow"] == "efferent") |
              ann["super_class"].isin(["motor","visceral_circulatory","ascending_visceral_circulatory"])].copy()
if not TARGET_TYPES:
    eff = eff[~eff["super_class"].str.contains("sensory", na=False)]
    # ascending_visceral_circulatory folds into visceral_circulatory (project convention)
    eff["klass"] = np.where(eff["super_class"].isin(["visceral_circulatory","ascending_visceral_circulatory"]),
                            "endocrine", np.where(eff["super_class"] == "motor", "motor", None))
    eff = eff[eff["klass"].notna() & eff["region"].isin(["central_brain","ventral_nerve_cord"])]
eff = eff[eff["root_id"].isin(ix)].drop_duplicates("root_id").reset_index(drop=True)
rows = eff["root_id"].map(ix).values
log("efferent rows in graph:\n" + eff.groupby(["klass","region"]).size().to_string())

# --- the matrix: efferent neurons x sensory classes -------------------------
cols, names = [], []
for c in sorted(groups):
    V = hop_influence(groups[c])
    if V is None: continue
    cols.append(V[rows]); names.append(c)
M = np.array(cols).T
log(f"influence matrix: {M.shape[0]} efferent neurons x {M.shape[1]} sensory classes")
# log1p: influence is heavy-tailed and the profile comparison is a rank one anyway
Ml = np.log1p(M)

out = pd.concat([eff[["root_id","klass","region","super_class","cell_class","cell_type"]].reset_index(drop=True),
                 pd.DataFrame(Ml, columns=[f"inf_{n}" for n in names])], axis=1)
out.to_csv(os.path.join(OUTD, f"efferent_sensory_influence{SUFFIX}.csv"), index=False)
log(f"wrote {OUTD}/efferent_sensory_influence{SUFFIX}.csv")

# --- the headline: within-class brain-vs-cord profile similarity ------------
def prof(mask): return Ml[mask.values].mean(0)
res = {}
for k in ("endocrine","motor"):
    b = prof((eff.klass == k) & (eff.region == "central_brain"))
    c = prof((eff.klass == k) & (eff.region == "ventral_nerve_cord"))
    rho = spearmanr(b, c).statistic
    res[k] = dict(rho=float(rho),
                  n_brain=int(((eff.klass==k)&(eff.region=="central_brain")).sum()),
                  n_cord=int(((eff.klass==k)&(eff.region=="ventral_nerve_cord")).sum()))
    log(f"{k:10s} brain-vs-cord Spearman = {rho:+.3f}  (n {res[k]['n_brain']} brain / {res[k]['n_cord']} cord)")
obs = res["endocrine"]["rho"] - res["motor"]["rho"]
log(f"observed difference (endocrine - motor) = {obs:+.3f}")

# --- null 1: shuffle REGION within class ------------------------------------
null = []
for _ in range(2000):
    d = {}
    for k in ("endocrine","motor"):
        sub = eff.index[eff.klass == k].values
        # convert to a plain object array: numpy may duplicate entries when shuffling an ArrowStringArray
        reg = np.asarray(eff.loc[sub, "region"], dtype=object); rng.shuffle(reg)
        bm = np.zeros(len(eff), bool); cm = np.zeros(len(eff), bool)
        bm[sub[reg == "central_brain"]] = True; cm[sub[reg == "ventral_nerve_cord"]] = True
        d[k] = spearmanr(Ml[bm].mean(0), Ml[cm].mean(0)).statistic
    null.append(d["endocrine"] - d["motor"])
null = np.array(null)
# Add-one permutation P, (b + 1) / (m + 1): a bare proportion is 0 when no shuffle reaches the
# observation. region_shuffle_exceed / _n record what it was computed from.
n_exceed = int((np.abs(null) >= abs(obs)).sum())
n_shuffle = int(null.size)
p = float((n_exceed + 1) / (n_shuffle + 1))
log(f"region-shuffle null: mean {null.mean():+.3f}, P = {p:.4g} "
    f"({n_exceed} of {n_shuffle} shuffles reached |obs|; add-one bound)")

# --- null 2: n-matched. Endocrine is far smaller; subsample motor to match ---
nb, nc = res["endocrine"]["n_brain"], res["endocrine"]["n_cord"]
mb = eff.index[(eff.klass=="motor") & (eff.region=="central_brain")].values
mc = eff.index[(eff.klass=="motor") & (eff.region=="ventral_nerve_cord")].values
sub_rhos = []
for _ in range(2000):
    bs = rng.choice(mb, min(nb, len(mb)), replace=False)
    cs = rng.choice(mc, min(nc, len(mc)), replace=False)
    sub_rhos.append(spearmanr(Ml[bs].mean(0), Ml[cs].mean(0)).statistic)
sub_rhos = np.array(sub_rhos)
log(f"motor subsampled to endocrine's n: rho {sub_rhos.mean():+.3f} "
    f"[{np.percentile(sub_rhos,2.5):+.3f}, {np.percentile(sub_rhos,97.5):+.3f}]")
log(f"  endocrine rho {res['endocrine']['rho']:+.3f} sits at percentile "
    f"{(sub_rhos < res['endocrine']['rho']).mean()*100:.1f} of that distribution")

res.update(dict(observed_difference=float(obs), region_shuffle_p=p,
                region_shuffle_exceed=n_exceed, region_shuffle_n=n_shuffle,
                motor_nmatched_mean=float(sub_rhos.mean()),
                motor_nmatched_lo=float(np.percentile(sub_rhos,2.5)),
                motor_nmatched_hi=float(np.percentile(sub_rhos,97.5)),
                endocrine_pctile_vs_nmatched=float((sub_rhos < res['endocrine']['rho']).mean()*100),
                sensory_classes=names, n_sensory_classes=len(names),
                # seed n per class, persisted so the panel can label rows: seed_n counts seeds IN THE
                # GRAPH (what the influence was computed from), seed_n_annotated the annotation total
                seed_n={c: len(groups[c]) for c in names},
                seed_n_annotated={c: int((sens[AXIS] == c).sum()) for c in names},
                seed_n_dropped=dropped))
json.dump(res, open(os.path.join(OUTD, f"efferent_sensory_influence{SUFFIX}_summary.json"), "w"), indent=1)
log("wrote summary json")
