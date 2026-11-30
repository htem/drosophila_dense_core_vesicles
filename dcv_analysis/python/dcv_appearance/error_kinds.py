#!/usr/bin/env python3
"""Which DCV kinds are error-prone: derived from the NEURON level, with the test on the verdict.

ASB, 2026-08-25: "looking at d, I am surprised these enriched clusters are not more dissociable,
given the extreme dissociation in f and g when considered at the neuron level. Perhaps using the
answers we get from f/g, and back-porting into d, would more clearly define the error classes?"

ASB, 2026-08-26: "in (d), I am surprised that cluster 5 is not an error class, though all the
clusters around it are? Also a large number of our clusters are error classes. You should review
how you detect an error class." -- and, separately, "perhaps as black dots, we should show the
locations of DCVs from the lower 10th percentile neurons", which is where the third target below
comes from.

WHAT WAS WRONG WITH THE OLD RULE, because it is the reason this file was rewritten
-----------------------------------------------------------------------------------
The live definition was `log2 odds > 0.05 on both targets`. Three defects, all fatal:

  1. A THRESHOLD CONSTANT STOOD IN FOR A TEST. CLAUDE.md: "any verdict field must carry the test
     and the p-value that produced it -- never a threshold constant". 0.05 had no null behind it
     and no confidence interval; kinds separated by less than the noise landed on opposite sides.
  2. NO EFFECT-SIZE FLOOR, over 22.5M detections. At that n every kind is significantly
     *something*: internal 13 was flagged on an enrichment of 1.06x. Significance was doing work
     that only effect size can do, which is exactly why 7 of 16 kinds came out flagged.
  3. THE FILE HAD NO PRODUCER. `data/derived/dcv_appearance/error_kinds.json` IS the definition every panel
     greys from. PROVENANCE.tsv declared this script as its producer at `exact` confidence and
     this script did not write it -- it wrote only the CSV and the sidecar, and its own internal
     rule (`> 0`) would have given a different set (eight kinds, including internal 10). The JSON
     was hand-authored. It is written here now, which is what makes the declared row true.

THE RULE THAT REPLACES IT
-------------------------
A kind qualifies on two conditions, and the second is the one that answers ASB:

  GATE     its enrichment CI excludes zero on all THREE targets, bootstrapped over NEURONS.
           Neurons, not detections: two DCVs in one soma are not independent draws, and a
           detection-level interval is narrow by a factor of sqrt(detections per neuron).

  SIZE     the set is the SMALLEST whose err_share separates the independently-known-bad neurons
           within one standard error of the best any nested set achieves (the 1-SE rule). Set
           size stops being a choice and becomes a measurement: kinds are added in rank order
           until adding more stops buying discrimination.

THREE TARGETS, and which of them may be used for what
-----------------------------------------------------
  family          the non-neuropeptidergic repertoire families, from the encoder's own census
  review          somata a human REJECTED in FAFB, matched per neuron by BANC fafb_match
  bottom_decile   the bottom decile of soma DCV density (ASB, 2026-08-26)

`family` is NOT independent of the kinds -- the families are built from kind counts, so ranking
on it would be partly circular. It is therefore used only in the GATE and reported as a
consistency check. RANKING and SIZE SELECTION use `review` and `bottom_decile`, neither of which
knows anything about the kinds.

WHAT THIS IS A PROPERTY OF, because the space is about to change
-----------------------------------------------------------------
the appearance space is a continuum (gap statistic never turns over, k-hat none over
k=2..40; adjacent-centroid valleys SHALLOWER than a covariance-matched continuum null), the 16
kinds are a quantisation of it, and ASB has chosen to widen the 282-neuron crop sample and move
to a continuum coordinate. So this rule is deliberately written as "the enrichment of a DCV
POPULATION in three neuron-level targets", where a population is a column of the count matrix.
A k-means label is today's population; a coordinate bin is tomorrow's. Nothing below is a
property of k-means.

Out: data/derived/dcv_appearance/error_kinds.json                     THE definition, written HERE
     data/derived/dcv_appearance/error_kind_backport.csv              per-kind odds + CI on all three targets
     data/derived/dcv_appearance/error_kind_selection_curve.csv       the nested-prefix AUC curve (S8 panel)
     figures/figure_2/links/figure_2_error_kind_backport_stats.txt
Run: python3 python/dcv_appearance/error_kinds.py [--census-tag v3_ct] [--boot 2000]
"""
from __future__ import annotations
import argparse, json, os, datetime
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DCV_APP = os.path.join(REPO, "data", "derived", "dcv_appearance")   # class display map, canaries, family tables (moved from figures/figure_2/, 2026-11-30)
DN = os.path.join(REPO, "data", "derived", "dcv_appearance")
F5 = os.path.join(REPO, "figures", "figure_2")
HAND_PICKED = [0, 4, 5, 6, 13]          # the hand-picked set, kept only to report the drift
PREVIOUS_LIVE = [0, 1, 4, 5, 6, 12, 13]  # what the hand-authored JSON held before this rewrite

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--census-tag", default="v3_ct")
ap.add_argument("--boot", type=int, default=2000, help="neuron-level bootstrap replicates; NOT "
                "reducible below ~1500 -- see _weighted_shares, the CI endpoint itself is noisy "
                "below that and the gate then moves with the seed")
ap.add_argument("--max-set", type=int, default=12, help="largest nested prefix scored")
ap.add_argument("--seed", type=int, default=42)
ap.add_argument("--soma-dcv-source", choices=("legacy", "canonical"), default="canonical",
                help="WHICH BANC soma DCV score the bottom-decile target uses, and it CHANGES "
                     "THE ANSWER. `legacy` = banc_somas_w_dcv_scores_cns_02262026.parquet, what "
                     "every other figure-5 python script reads, paired with the hardcoded 0.00883 "
                     "threshold. `canonical` = dcv/banc_888_soma_dcv_density_scores.parquet, what "
                     "banc_load_meta.R and the paper's whole R side read. The two agree on the "
                     "DCV-RICH call 98.9%% of the time but their BOTTOM DECILES overlap only "
                     "64.4%%, which is precisely the population this target is built from: on "
                     "legacy the rule selects 4 kinds, on canonical 3. Default is CANONICAL, the score "
                     "file the figure-5 python scripts read; `legacy` reproduces the call on the "
                     "legacy file.")
A = ap.parse_args()
RNG = np.random.default_rng(A.seed)

# ---- the count matrix: one column per DCV population --------------------------------------
nf = pd.read_csv(os.path.join(DN, f"{A.census_tag}_neuron_families.csv"),
                 dtype={"nucleus_id": str})
nf["nucleus_id"] = nf.nucleus_id.str.strip()
kc = sorted([c for c in nf.columns if c.startswith("log10n_class_")],
            key=lambda c: int(c.rsplit("_", 1)[1]))
C = 10 ** nf[kc].to_numpy(np.float64) - 1
K = C.shape[1]
TOT = np.maximum(C.sum(1), 1e-9)
print(f"{len(nf):,} neurons x {K} populations, {C.sum():,.0f} detections", flush=True)

# ---- target 1: the non-neuropeptidergic repertoire families (NOT kind-independent) ---------
ft = pd.read_csv(os.path.join(DCV_APP, f"family_nonnp_table_{A.census_tag}.csv"))
if "nonnp" not in ft:
    raise SystemExit(f"FATAL: family_nonnp_table_{A.census_tag}.csv has no `nonnp` column -- "
                     "the qualifying rule must be read from its own output, never re-typed here.")
NONNP = sorted(ft.family[ft.nonnp].tolist())
t_family = nf.family.isin(NONNP).to_numpy()

# ---- target 2: somata a human rejected in FAFB ---------------------------------------------
D = os.path.join(REPO, "data", "ground_truth", "dcv_detection_manual_review")
m = pd.read_csv(os.path.join(D, "1000_sample_meta_fafb.csv"), dtype={"root_783": str})
a = pd.read_csv(os.path.join(D, "DCV_assessment_SC_fafb.csv"), dtype={"root_783": str})
r = m.merge(a, on="root_783")
r["called"] = np.where(r.Yes == 1, "Yes", np.where(r.No == 1, "No", None))
r = r[r.called.notna()]
b = pd.read_feather(os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather"),
                    columns=["nucleus_id", "fafb_match"])
b["fafb_match"] = b.fafb_match.astype(str).str.strip()
b["nucleus_id"] = b.nucleus_id.astype(str).str.strip()
rev = dict(r.merge(b, left_on="root_783", right_on="fafb_match", how="inner")
           .drop_duplicates("nucleus_id")[["nucleus_id", "called"]].to_numpy())
called = np.array([rev.get(i_, "") for i_ in nf.nucleus_id], dtype=object)
scored = called != ""
t_review = called == "No"
print(f"human review: {len(r)} FAFB calls -> {int(scored.sum())} matched census neurons "
      f"({int(t_review.sum())} rejected, {int((called == 'Yes').sum())} confirmed)")
if scored.sum() < 200:
    print("  WARNING fewer than 200 reviewed neurons reached the census -- the `review` "
          "interval below will be wide and the gate may drop kinds for want of power, not "
          "for want of enrichment.")

# ---- target 3: the bottom decile of soma DCV density (ASB, 2026-08-26) ---------------------
# NB the superseded score file, matching what figure5_umap_sequence.py hands (f)/(g)/(h) today.
# Using a DIFFERENT score here would put this rule on a
# different footing from the panels it greys, which is worse than being consistently behind.
_canon = os.path.join(REPO, "data", "banc", "banc_888_soma_dcv_density_scores.parquet")
_legacy = os.path.join(REPO, "data", "banc", "banc_somas_w_dcv_scores_cns_02262026.parquet")
_sp, _fb = ((_canon, _legacy) if A.soma_dcv_source == "canonical" else (_legacy, _canon))
print(f"soma DCV score: --soma-dcv-source {A.soma_dcv_source} -> "
      f"{os.path.relpath(_sp, REPO)}")
if os.path.exists(_sp):
    sc = pd.read_parquet(_sp)
    # `dcv_density_score`, which banc_load_meta.R renames to banc_soma_dcv_density. It is NOT
    # `dcv_density_by_dcv_voxels`: that is the superseded file's column and this file does not
    # carry it, so a guess in the wrong order KeyErrors rather than falling back quietly.
    _dcol = next((c for c in ("dcv_density_score", "soma_dcv_density",
                              "dcv_density_by_dcv_voxels") if c in sc), None)
    if _dcol is None:
        raise SystemExit(f"FATAL: {_sp} carries none of the density columns this script knows "
                         f"({list(sc.columns)}). Check against banc_load_meta.R before guessing.")
    SCORE_SRC = os.path.relpath(_sp, REPO)
else:
    print(f"WARNING the requested score {os.path.relpath(_sp, REPO)} is ABSENT -- FALLING BACK "
          f"to {os.path.relpath(_fb, REPO)}. These two disagree on the bottom decile (only 64.4% "
          "overlap) and the selected kind set differs between them, so this is a CHANGED "
          "ANALYSIS, not a cosmetic substitution.")
    sc = pd.read_parquet(_fb)
    _dcol = "dcv_density_by_dcv_voxels"
    SCORE_SRC = os.path.relpath(_fb, REPO) + " (SUPERSEDED -- fallback)"
sc["nucleus_id"] = sc.nucleus_id.astype(str).str.strip()
sc = sc.groupby("nucleus_id", as_index=False)[_dcol].max()
dens = pd.Series(nf.nucleus_id.to_numpy()).map(sc.set_index("nucleus_id")[_dcol]).to_numpy(float)
have = np.isfinite(dens)
if have.mean() < 0.90:
    raise SystemExit(f"FATAL: only {100 * have.mean():.1f}% of census neurons carry a soma DCV "
                     "density -- check the nucleus_id types before trusting a decile of it.")
THR10 = float(np.nanquantile(dens[have], 0.10))
t_bottom = have & (dens <= THR10)
print(f"bottom decile of soma DCV density (<= {THR10:.6g}): {int(t_bottom.sum()):,} neurons, "
      f"from {SCORE_SRC}")

TARGETS = {"family": (t_family, np.ones(len(C), bool)),
           "review": (t_review, scored),
           "bottom_decile": (t_bottom, have)}
INDEPENDENT = ["review", "bottom_decile"]   # the two that know nothing about the kinds


# ---- log2 odds, and its NEURON-level bootstrap ----------------------------------------------
def log_odds(rows_t, rows_o):
    """log2 odds that a detection of population k sits in a target neuron rather than elsewhere."""
    a_, b_ = C[rows_t].sum(0), C[rows_o].sum(0)
    pa, pb = a_ / max(a_.sum(), 1), b_ / max(b_.sum(), 1)
    return np.log2((pa + 1e-9) / (pb + 1e-9))


def _weighted_shares(rows, n_boot, chunk=64):
    """Bootstrap the per-population share over NEURONS, as weighted column sums.

    The obvious loop -- resample indices, sum the rows -- costs 2 minutes at 2,000 replicates,
    and 2,000 is not optional: at 400 the 2.5th percentile is itself noisy enough that internal
    1 flipped in and out of the gate with the SEED (checked, seeds 1/7/99/2026). A verdict that
    moves with the RNG is not a verdict. So use the Poisson bootstrap -- weights ~ Poisson(1)
    per neuron instead of a multinomial resample, asymptotically the same interval -- which
    turns each replicate into one row of a matmul.
    """
    Cs = C[rows]
    out = np.empty((n_boot, K))
    for i0 in range(0, n_boot, chunk):
        w = RNG.poisson(1.0, size=(min(chunk, n_boot - i0), len(Cs))).astype(np.float64)
        s = w @ Cs
        out[i0:i0 + s.shape[0]] = s / np.maximum(s.sum(1, keepdims=True), 1)
    return out


def odds_ci(tmask, sel, n_boot):
    """Point estimate and 95% CI, resampling NEURONS -- detections within a soma are not
    independent, and a detection-level interval understates the width by ~sqrt(n_det)."""
    it, io = np.where(sel & tmask)[0], np.where(sel & ~tmask)[0]
    point = log_odds(it, io)
    draws = np.log2((_weighted_shares(it, n_boot) + 1e-9)
                    / (_weighted_shares(io, n_boot) + 1e-9))
    lo_, hi_ = np.percentile(draws, [2.5, 97.5], axis=0)
    return point, lo_, hi_


odds = {}
for name, (tm, sel) in TARGETS.items():
    odds[name] = odds_ci(tm, sel, A.boot)
    print(f"  bootstrapped {name} ({A.boot} neuron-level replicates)", flush=True)

# the gate: enriched, with the interval clear of zero, on ALL THREE targets
gate = np.ones(K, bool)
for name in TARGETS:
    gate &= odds[name][1] > 0

# ---- the SIZE, by nested-prefix AUC with a 1-SE rule ----------------------------------------
# Rank on the two kind-independent targets only. Then ask, for each nested prefix, how well a
# neuron's err_share separates the neurons we independently believe are bad. The curve goes flat
# once the kinds that carry the signal are in; the 1-SE rule takes the smallest set that reaches
# that plateau, so a kind enriched at 1.06x cannot buy its way in on significance alone.
rank = np.argsort(-np.mean([odds[n][0] for n in INDEPENDENT], axis=0))
disp = dict(pd.read_csv(os.path.join(DCV_APP, "class_display_order.csv"))
            [["class_id", "display_id"]].to_numpy())


def mean_auc(S, rows=None):
    es = C[:, S].sum(1) / TOT
    out = []
    for name in INDEPENDENT:
        tm, sel = TARGETS[name]
        s = sel if rows is None else (sel & rows)
        if len(np.unique(tm[s])) < 2:
            return np.nan
        out.append(roc_auc_score(tm[s], es[s]))
    return float(np.mean(out))


NMAX = min(A.max_set, K)
curve = []
for n in range(1, NMAX + 1):
    S = rank[:n]
    per = {}
    for name in INDEPENDENT:
        tm, sel = TARGETS[name]
        per[name] = float(roc_auc_score(tm[sel], (C[:, S].sum(1) / TOT)[sel]))
    curve.append({"n": n, "added_internal": int(rank[n - 1]),
                  "added_display": int(disp.get(int(rank[n - 1]), int(rank[n - 1]))),
                  **{f"auc_{k_}": round(v, 4) for k_, v in per.items()},
                  "auc_mean": round(float(np.mean(list(per.values()))), 4)})
cv = pd.DataFrame(curve)

# SE of the best point, bootstrapped over neurons -- the 1-SE rule needs a real SE, not a guess
n_best = int(cv.n[cv.auc_mean.idxmax()])
S_best = rank[:n_best]
_se = []
for _ in range(max(A.boot // 4, 50)):
    rows = np.zeros(len(C), bool)
    rows[RNG.choice(len(C), len(C), replace=True)] = True
    v = mean_auc(S_best, rows)
    if np.isfinite(v):
        _se.append(v)
SE = float(np.std(_se)) if _se else 0.0
floor = float(cv.auc_mean.max()) - SE
n_sel = int(cv.n[cv.auc_mean >= floor].min())
sel_set = sorted(int(k) for k in rank[:n_sel] if gate[k])
dropped_by_gate = sorted(int(k) for k in rank[:n_sel] if not gate[k])
print(f"\nAUC peaks at |S| = {n_best} ({cv.auc_mean.max():.4f}); SE {SE:.4f}; "
      f"1-SE floor {floor:.4f} -> smallest set reaching it is |S| = {n_sel}")
if dropped_by_gate:
    print(f"  {len(dropped_by_gate)} of those failed the CI gate and are OUT: {dropped_by_gate}")

# ---- outputs --------------------------------------------------------------------------------
out = pd.DataFrame({"kind_internal": range(K),
                    "kind_display": [int(disp.get(k, k)) for k in range(K)],
                    "share_of_detections": (C.sum(0) / C.sum()).round(4)})
for name in TARGETS:
    p_, l_, h_ = odds[name]
    out[f"log2odds_{name}"] = p_.round(3)
    out[f"log2odds_{name}_lo"] = l_.round(3)
    out[f"log2odds_{name}_hi"] = h_.round(3)
    out[f"enriched_{name}"] = l_ > 0
out["rank_independent"] = pd.Series(np.mean([odds[n][0] for n in INDEPENDENT], axis=0)) \
    .rank(ascending=False).astype(int)
out["gate_all_three"] = gate
out["selected"] = out.kind_internal.isin(sel_set)
out["hand_picked_248"] = out.kind_internal.isin(HAND_PICKED)
out["previous_live"] = out.kind_internal.isin(PREVIOUS_LIVE)
out = out.sort_values("rank_independent")
out.to_csv(os.path.join(DN, "error_kind_backport.csv"), index=False)
cv.to_csv(os.path.join(DN, "error_kind_selection_curve.csv"), index=False)

rho = {a_: {b_: round(float(spearmanr(odds[a_][0], odds[b_][0]).statistic), 3)
            for b_ in TARGETS if b_ != a_} for a_ in TARGETS}
json.dump({
    "error_kinds_internal": sel_set,
    "error_kinds_display": sorted(int(disp.get(k, k)) for k in sel_set),
    "rule": ("enrichment CI (95%, bootstrapped over NEURONS) clear of zero on all three "
             "neuron-level targets, AND membership of the smallest nested prefix whose "
             "err_share separates the kind-independent targets within 1 SE of the best "
             "(1-SE rule). Ranking and size use `review` and `bottom_decile` only -- `family` "
             "is built from kind counts and would be circular."),
    "targets": {"family": "non-neuropeptidergic repertoire families (encoder census; NOT "
                          "kind-independent -- gate and cross-check only)",
                "review": "somata a human rejected in FAFB, matched per neuron by fafb_match",
                "bottom_decile": f"bottom decile of soma DCV density (<= {THR10:.6g})"},
    "n_neurons": int(len(nf)), "n_detections": int(C.sum()),
    "n_reviewed_neurons": int(scored.sum()), "n_bottom_decile": int(t_bottom.sum()),
    "soma_dcv_score_source": SCORE_SRC,
    "auc_curve_peak_n": n_best, "auc_curve_peak": float(cv.auc_mean.max()),
    "auc_se": round(SE, 4), "auc_1se_floor": round(floor, 4), "selected_n": n_sel,
    "gate_failures_inside_selected_prefix": dropped_by_gate,
    "target_agreement_spearman": rho,
    "census_tag": A.census_tag, "bootstrap_replicates": A.boot, "seed": A.seed,
    "previous_live_internal": PREVIOUS_LIVE,
    "hand_picked_248_internal": HAND_PICKED,
    "added_vs_previous": sorted(set(sel_set) - set(PREVIOUS_LIVE)),
    "removed_vs_previous": sorted(set(PREVIOUS_LIVE) - set(sel_set)),
    "producer": "python/dcv_appearance/error_kinds.py",
    "roadmap": "310, 312, rewritten 332/334",
}, open(os.path.join(DN, "error_kinds.json"), "w"), indent=1)

sp = os.path.join(F5, "links", "figure_2_error_kind_backport_stats.txt")
with open(sp, "w") as fh:
    fh.write(f"Date: {datetime.date.today()}\n")   # staleness test (CLAUDE.md)
    fh.write(f"census tag: {A.census_tag}; non-NP families {NONNP}\n")
    fh.write(f"neurons {len(nf):,}; detections {C.sum():,.0f}; "
             f"bootstrap {A.boot} replicates over NEURONS; seed {A.seed}\n")
    fh.write(f"soma DCV score: {SCORE_SRC}\n")
    fh.write(f"human review calls reaching the census: {int(scored.sum())} "
             f"({int(t_review.sum())} rejected)\n")
    fh.write(f"bottom decile of soma DCV density: {int(t_bottom.sum()):,} neurons "
             f"(<= {THR10:.6g})\n")
    fh.write(f"target agreement (Spearman over {K} populations): {rho}\n\n")
    fh.write("SELECTED (the definition every panel greys from): "
             f"internal {sel_set} = display "
             f"{sorted(int(disp.get(k, k)) for k in sel_set)}\n")
    fh.write(f"  gate: 95% CI clear of zero on all three targets\n")
    fh.write(f"  size: 1-SE rule on the nested-prefix AUC curve -- peak {cv.auc_mean.max():.4f} "
             f"at |S| = {n_best}, SE {SE:.4f}, floor {floor:.4f}, smallest set reaching it "
             f"|S| = {n_sel}\n")
    fh.write(f"  was: {PREVIOUS_LIVE} (hand-authored JSON, rule `log2 odds > 0.05`); "
             f"hand-picked set {HAND_PICKED}\n")
    fh.write(f"  added {sorted(set(sel_set) - set(PREVIOUS_LIVE))}, "
             f"removed {sorted(set(PREVIOUS_LIVE) - set(sel_set))}\n\n")
    fh.write("nested-prefix AUC curve (rank order, kind-independent targets only)\n")
    fh.write(cv.to_string(index=False) + "\n\n")
    fh.write("per-population log2 odds with 95% neuron-level bootstrap CI\n")
    hdr = f"{'kind':>5s}{'disp':>6s}{'share':>7s}"
    for name in TARGETS:
        hdr += f"{name[:12]:>26s}"
    fh.write(hdr + f"{'gate':>6s}{'sel':>5s}\n")
    for _, w in out.iterrows():
        ln = (f"{w.kind_internal:>5d}{w.kind_display:>6d}"
              f"{100 * w.share_of_detections:>6.2f}%")
        for name in TARGETS:
            ln += (f"  {w[f'log2odds_{name}']:>+6.3f} "
                   f"[{w[f'log2odds_{name}_lo']:>+6.3f},{w[f'log2odds_{name}_hi']:>+6.3f}]")
        ln += f"{'yes' if w.gate_all_three else '':>6s}{'YES' if w.selected else '':>5s}"
        fh.write(ln + "\n")
print("\n" + open(sp).read())
print(f"wrote {os.path.relpath(sp, REPO)}, "
      f"{os.path.relpath(os.path.join(DN, 'error_kinds.json'), REPO)}, "
      f"error_kind_backport.csv, error_kind_selection_curve.csv")
