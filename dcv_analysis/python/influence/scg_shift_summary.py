#!/usr/bin/env python3
"""Which senses each shared connectivity group (SCG) moves drive toward, and where (Figure 7e, f; ASB 2026-11-22).

ASB: the SCG section should say "which drives are reallocated by which cell types/SCGs, and so how DCV-rich modulators act in
network-specific ways". This script only SUMMARIZES tables that already exist; it solves nothing.

Inputs
  data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv   (python/influence/neuromod_cluster_flow_unsigned_sil.py): for each SCG whose
      partners are gained, each sensory body part's share of each target group's sensory drive, before and after
  data/derived/influence/sensory_function_influence_to_dcv_rich_clusters_silenced.csv   influence of each sensory group onto each SCG (the upper
      bars of Figure 6d), other sensory channels silenced
  data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv   (python/influence/neuromod_screen_banc_sil.py): the per-cell-type screen of Figure 7d; used
      only for the share of cell types that move < 0.1% of drive (drive moved = sum_abs_pp / 2, as in panels_neuromod_screen_distribution.R)
Definitions
  shift        change in a sense's share of a target's drive (percentage points); drive moved at a target = half the summed |shift|
  mean shift   a sense's shift averaged over the 46 target groups, per SCG
  input specificity   a sense's share of the SCG's own sensory input minus that sense's mean share over the 35 SCGs
  alignment    Spearman correlation, over senses, of an SCG's input specificity with its mean shift (column-centred over SCGs, so a
               sense that every SCG raises or lowers does not count). Compared with the same correlation between MISMATCHED SCGs,
               and tested by permuting which SCG's inputs are paired with which SCG's shifts (10,000 permutations, seed 0).
  effective senses of a target   1 / sum of squared baseline shares
Pharyngeal sense organs in the input table are pooled as 'pharynx' to match the flow table's channel.

    python3 python/influence/scg_shift_summary.py
Writes data/derived/influence/scg_shift_by_scg.csv, scg_shift_by_target.csv, scg_shift_examples.csv, scg_shift_stats.csv,
scg_shift_alignment_long.csv (SCG x sense: input share, input specificity, mean shift; the table behind the alignment panel) and
scg_shift_alignment_null.csv (the matched and mismatched correlations)
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

D = os.path.join("data", "derived")
FLOW = os.path.join(D, "influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv")
SENS = os.path.join("data", "derived", "influence", "sensory_function_influence_to_dcv_rich_clusters_silenced.csv")
SCREEN = os.path.join(D, "influence/neuromod_screen_final_unsigned_sil_banc.csv")
for p in (FLOW, SENS, SCREEN):
    if not os.path.exists(p): sys.exit(f"missing {p}")
F = pd.read_csv(FLOW)
if not (F.status == "ok").all(): sys.exit("flow table has unsolved rows")
F["d"] = 100 * F.share_in_effector_change
if F.groupby(["cluster", "effector"]).d.sum().abs().max() > 1e-6: sys.exit("shares do not sum to zero change")
name = F.drop_duplicates("cluster").set_index("cluster").cluster_name
M = F.groupby(["cluster", "effector"]).d.apply(lambda v: 0.5 * v.abs().sum()).unstack()            # drive moved, SCG x target
Dm = F.groupby(["cluster", "sensory"]).d.mean().unstack()                                         # mean shift, SCG x sense
S = pd.read_csv(SENS)
canon = lambda s: "pharynx" if "pharynx" in str(s).lower() else str(s).strip().lower().replace(" ", "_")
Sin = S.assign(bp=S.source_body_part.map(canon)).groupby(["cluster", "bp"]).total_influence.sum().unstack(fill_value=0)
senses = [c for c in Dm.columns if c in Sin.columns]
missing = sorted(set(Dm.columns) - set(senses))
Sin = Sin.loc[Dm.index, senses]; share = Sin.div(Sin.sum(1), axis=0); spec = share - share.mean(0)
Dc = Dm[senses] - Dm[senses].mean(0)
R = np.array([[stats.spearmanr(spec.loc[a], Dc.loc[b])[0] for b in Dm.index] for a in Dm.index])
diag = np.diag(R); off = R[~np.eye(len(R), dtype=bool)]
rng = np.random.default_rng(0); n = len(R)
perm = np.array([np.mean(R[np.arange(n), rng.permutation(n)]) for _ in range(10000)])
lg = pd.concat([share.stack().rename("input_share"), spec.stack().rename("input_specificity"), Dm[senses].stack().rename("mean_shift_pp"),
                Dc.stack().rename("mean_shift_centred_pp")], axis=1).reset_index()
lg.columns = ["cluster", "sense"] + list(lg.columns[2:]); lg.insert(1, "cluster_name", lg.cluster.map(name))
lg.to_csv(os.path.join(D, "scg_shift_alignment_long.csv"), index=False)
ii, jj = np.indices(R.shape)
pd.DataFrame({"input_scg": Dm.index[ii.ravel()], "shift_scg": Dm.index[jj.ravel()], "rho": R.ravel(), "matched": (ii == jj).ravel()}).to_csv(
    os.path.join(D, "influence/scg_shift_alignment_null.csv"), index=False)
sc = pd.read_csv(SCREEN); sc = sc[sc.status == "ok"]; sc_moved = sc.sum_abs_pp / 2
base = F.drop_duplicates(["sensory", "effector"]).pivot(index="effector", columns="sensory", values="share_in_effector_baseline")
enc = 1 / (base ** 2).sum(1)
by_scg = pd.DataFrame({"name": name[M.index], "mean_moved_pp": M.mean(axis=1), "median_moved_pp": M.median(axis=1), "max_moved_pp": M.max(axis=1),
                       "max_target": M.idxmax(axis=1), "top_input": share.idxmax(axis=1), "most_specific_input": spec.idxmax(axis=1),
                       "sense_gaining_most": Dm.idxmax(axis=1), "gain_pp": Dm.max(axis=1), "sense_losing_most": Dm.idxmin(axis=1), "loss_pp": Dm.min(axis=1),
                       "alignment_rho": diag}).sort_values("mean_moved_pp", ascending=False)
by_scg.to_csv(os.path.join(D, "influence/scg_shift_by_scg.csv"))
by_t = pd.DataFrame({"mean_moved_pp": M.mean(axis=0), "effective_senses": enc[M.columns], "top_sense": base.idxmax(axis=1)[M.columns],
                     "top_share": base.max(axis=1)[M.columns], "n_scg_largest_here": M.idxmax(axis=1).value_counts().reindex(M.columns).fillna(0).astype(int)})
by_t.sort_values("mean_moved_pp", ascending=False).to_csv(os.path.join(D, "scg_shift_by_target.csv"))
# Examples the Results and the Figure 7 legend name, in the refit clustering (laptop1 2d3579ff2; ASB: new clusters, new
# names, nothing inherited). Ids are those of the refit; values are re-solved. Chosen 2026-11-29 as the refit groups that carry the same
# effect the text names (antennal lobe local C32; proboscis motor and leg premotor C8; pharyngeal and neurosecretory C2; the
# neurosecretory groups C1, C13, C12 at the retrocerebral complex; abdominal C4, C5; accessory medulla clock C14).
EX = [("C32", "antenna", "CX output"), ("C32", "antenna", "circadian neurons"), ("C32", "antenna", "corpus_allatum (visceral)"), ("C32", "retina", "CX input"),
      ("C8", "middle_leg", "CX output"), ("C8", "antenna", "CX output"),
      ("C2", "anterior_digestive_tract", "crop (motor)"), ("C2", "pharynx", "crop (motor)"), ("C2", "antenna", "PAM DANs"),
      ("C1", "antenna", "retrocerebral_complex (visceral)"), ("C13", "antenna", "retrocerebral_complex (visceral)"), ("C12", "antenna", "retrocerebral_complex (visceral)"),
      ("C4", "abdomen", "reproductive_tract (visceral)"), ("C5", "abdomen", "reproductive_tract (visceral)"), ("C14", "retina", "circadian neurons")]
ex = pd.concat([F[(F.cluster == c) & (F.sensory == s) & (F.effector == e)] for c, s, e in EX])
if len(ex) != len(EX): sys.exit("an example row is missing")
ex = ex.assign(before_pct=100 * ex.share_in_effector_baseline, after_pct=100 * ex.share_in_effector_perturbed)[["cluster", "cluster_name", "sensory", "effector", "before_pct", "after_pct", "d"]]
ex.to_csv(os.path.join(D, "influence/scg_shift_examples.csv"), index=False)
cx = by_t.loc[["CX output", "CX input"], "n_scg_largest_here"].sum()
st = [("n_scg", n, "SCGs"), ("n_targets", M.shape[1], "target groups"), ("n_senses", Dm.shape[1], "sensory body parts"),
      ("n_senses_in_alignment", len(senses), "senses with an input-influence row (missing: %s)" % (", ".join(missing) or "none")),
      ("pairs_under_1pp_pct", 100 * (M.values < 1).mean(), "percent of SCG-target pairs with < 1 pp of drive moved"),
      ("pairs_over_10pp_pct", 100 * (M.values > 10).mean(), "percent with > 10 pp moved"),
      ("max_over_median_target", float((M.max(axis=1) / M.median(axis=1)).median()), "median over SCGs of (largest target / median target) drive moved"),
      ("alignment_matched_median", float(np.median(diag)), "median alignment rho, an SCG's inputs with its own shifts"),
      ("alignment_mismatched_median", float(np.median(off)), "median rho between one SCG's inputs and another's shifts"),
      ("alignment_n_positive", int((diag > 0).sum()), "SCGs with positive alignment"),
      ("alignment_perm_p", float((np.sum(perm >= diag.mean()) + 1) / (len(perm) + 1)), "permutation P, mean matched rho against shuffled pairings"),
      ("n_scg_largest_at_cx", int(cx), "SCGs whose largest effect is on central complex input or output neurons"),
      ("target_effective_senses_rho", float(stats.spearmanr(by_t.effective_senses, by_t.mean_moved_pp)[0]), "Spearman, a target's effective number of senses vs mean drive moved"),
      ("screen_types_solved", len(sc), "DCV-rich cell types solved in the per-cell-type screen (Figure 7d)"),
      ("screen_types_under_0p1_pct", 100 * float((sc_moved < 0.1).mean()), "percent of those that move < 0.1% of central-brain sensory drive"),
      ("n_scg_antenna_loses_most", int((by_scg.sense_losing_most == "antenna").sum()), "SCGs for which the antenna loses most"),
      ("n_scg_retina_loses_most", int((by_scg.sense_losing_most == "retina").sum()), "SCGs for which the retina loses most")]
pd.DataFrame(st, columns=["key", "value", "note"]).to_csv(os.path.join(D, "influence/scg_shift_stats.csv"), index=False)
print(pd.DataFrame(st, columns=["key", "value", "note"])[["key", "value"]].to_string(index=False)); print(ex.round(1).to_string(index=False))
