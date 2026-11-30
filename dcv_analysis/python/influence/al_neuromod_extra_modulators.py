"""Figure 7c: solve extra antennal-lobe modulators on the SAME operator as the 20 (ASB 2026-11-12).

TRN_VP3b is the one antennal receptor-neuron type whose axonal cell-DCV density clears the sensory DCV-rich threshold
(data/thresholds/cell_dcv_threshold.rds: 22.3 vs 17.1 DCVs per um^3 of axon; 2 neurons). ASB: "Aren't there more DCV-rich RNs to
add to c?" -> add it. It is gained like ORN_DM1/DM5 in their source form: row gain x1.3416 on its direct postsynaptic
partners (python/influence/al_neuromod_sweeps_sil.py SETS["<type>_src"]), on the unsigned, silenced operator pinned at the signed
radius (0.852), solved by influence_common.silenced_steady -- exactly the recipe of the cached amp_<mod>_1.3416 arrays.

Importing al_neuromod_sweeps_sil builds the network at module level and would rewrite data/derived/al_neuromod_unsigned_ladder_sil.csv
(its conservative full-operator ladder, x1.2); that write is suppressed and the file checked byte-identical afterwards.
Check: re-solves lLN2P_b at x1.3416 and compares with the cached amp_lLN2P_b_1.3416 (must agree to 1e-8 absolute; amplitudes
reach 0.52, so that is ~2e-8 relative. 1e-9 until 2026-11-29: the cache re-built that day by al_neuromod_sil_unsigned_ladder2.py in
worker processes differed from a main-process re-solve by 4.2e-9 in one run and 6.6e-11 in the next: solver round-off,
not a different operator).
Also the DCV-rich lateral-horn types onto PNs, pooled by Figure 6 cluster (see the block below).
Out: handoff/f7_extra_mods_unsigned_sil.npz (amp_<mod>_1.3416 arrays over the same readout rows, n_set per modulator),
     data/derived/al_neuromod_extra_modulators.csv (modulator, cell_type, n_neurons, n_partners, rho at x1.3416).
Run from the repo root: python3 python/influence/al_neuromod_extra_modulators.py
"""
import hashlib
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic  # noqa: E402

B = ic.B
LADDER = B + "data/derived/al_neuromod_unsigned_ladder_sil.csv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
before = md5(LADDER)
# Suppress the module's import-time writes, as python/influence/neuromod_sensitivity_al_mip.py does (its ladder CSV is not ours to rewrite).
_to_csv = pd.DataFrame.to_csv
def _no_write(self, path=None, *a, **k):
    if isinstance(path, str) and ("data/derived/" in path or "handoff/" in path):
        print("  [guard] suppressed import-time write to", path, flush=True); return None
    return _to_csv(self, path, *a, **k)
pd.DataFrame.to_csv = _no_write
try:
    import al_neuromod_sweeps_sil as SW  # noqa: E402  (builds the network, SETS and op at import)
finally:
    pd.DataFrame.to_csv = _to_csv
if md5(LADDER) != before:
    sys.exit(f"{LADDER} changed on import of al_neuromod_sweeps_sil: restore it (git checkout) and investigate")

GAIN = 1.3416
EXTRA = ["TRN_VP3b"]
U = np.load(B + "handoff/f6_sweeps22_unsigned_sil.npz", allow_pickle=True)
assert np.array_equal(np.asarray(U["ro"]), np.asarray(SW.ro)), "readout rows differ from the cached sweep"


def solve(m):
    A = SW.op(SW.Wu, GAIN, m)
    r = ic.rho(A)
    if r >= 1:
        rk = max(ic.spectral_radius(ic.channel_operator(A, SW.sens, SW.CN[k])) for k in range(len(SW.CN)))
        assert rk < 1, (m, rk)
        r = rk
    return np.abs(ic.silenced_steady(A, SW.S, SW.sens, SW.CN)[SW.ro]), float(r)


X, _ = solve("lLN2P_b")
err = np.abs(X - np.abs(U["amp_lLN2P_b_1.3416"])).max()
print(f"re-solve check lLN2P_b x{GAIN}: max |diff| vs cache {err:.2e}", flush=True)
if err > 1e-8:
    sys.exit("re-solve does not reproduce the cached lLN2P_b solve: stop")

# ---- DCV-rich lateral horn types onto PNs, pooled by Figure 6 cluster (ASB 2026-11-12: "add the LH ones by figure 6 cluster";
# PPL203, the one mushroom-body candidate, excluded). Candidate: a lateral-horn cell class (FAFB meta cell_class), DCV-rich in FAFB
# (Supplemental Data 1 census, fafb_rich), with >= 5% of its >= 5-synapse output onto antennal-lobe projection neurons. A type's
# cluster is the majority cluster of its neurons in data/derived/clusters/fafb_neuron_clusters.csv; types with no cluster are left out.
# Most of these neurons are NOT nodes of the olfactory network, and adding them would change its input normalisation (and every
# cached solve), so a pool acts through its partners: the network nodes that receive >= 3 synapses from any pool neuron in the
# full FAFB edgelist (the network's own edge threshold), excluding pool neurons, gained x1.3416 on their rows like every modulator.
PN_FRAC = 0.05
meta = pd.read_csv(B + "data/fafb/fafb_783_meta_np.csv", low_memory=False)
meta = meta[meta.fafb_id.notna()].copy(); meta["fid"] = meta.fafb_id.astype("Int64").astype(str)
cls_of = meta.set_index("fid").cell_class; typ_of = meta.set_index("fid").cell_type
E = pd.read_feather(B + "data/fafb/fafb_783_simple_edgelist.feather")
E5 = E[E["count"] >= 5].copy()
E5["pre_cls"] = E5.pre.map(cls_of); E5["post_cls"] = E5.post.map(cls_of); E5["pre_type"] = E5.pre.map(typ_of)
cen = pd.read_csv(B + "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
rich = set(cen.loc[cen.fafb_rich.astype(str).str.upper() == "TRUE", "cell_type"])
lh = E5.pre_cls.fillna("").str.contains("lateral_horn")
out_tot = E5[lh].groupby("pre_type")["count"].sum()
to_pn = E5[lh & (E5.post_cls == "antennal_lobe_projection_neuron")].groupby("pre_type")["count"].sum()
frac = (to_pn / out_tot).dropna()
cand = sorted(t for t, f in frac.items() if f >= PN_FRAC and t in rich and t != "PPL203")
CL = pd.read_csv(B + "data/derived/clusters/fafb_neuron_clusters.csv", low_memory=False)
clus = CL.groupby("cell_type").cluster.agg(lambda x: x.value_counts().index[0])
pools = {}
for t in cand:
    if t in clus.index:
        pools.setdefault(str(clus[t]), []).append(t)
print(f"LH candidates (DCV-rich, >= {PN_FRAC:.0%} of output onto PNs): {len(cand)}; clustered {sum(map(len, pools.values()))}; "
      f"unclustered {sorted(set(cand) - set(clus.index))}", flush=True)
node_ix = {str(n): i for i, n in enumerate(SW.G["nodes"])}
E3 = E[E["count"] >= 3]
pool_rows = []
for cname, types in sorted(pools.items(), key=lambda kv: int(kv[0][1:])):
    members = set(meta.loc[meta.cell_type.isin(types), "fid"])
    post = sorted({node_ix[q] for q in E3.loc[E3.pre.isin(members), "post"] if q in node_ix and q not in members})
    m = f"LH_{cname}"
    SW.SETS[m] = (np.array(post), "row", np.array(post))
    pool_rows.append(dict(modulator=m, cell_type="; ".join(types), n_neurons=len(members), n_partners=len(post)))

out, rows = {}, []
for pr in pool_rows:
    m = pr["modulator"]
    if pr["n_partners"] == 0:
        print(f"{m}: no partners in the olfactory network, skipped", flush=True); continue
    X, r = solve(m)
    out[f"amp_{m}_{GAIN}"] = X
    rows.append(dict(pr, rho=r))
    print(f"{m}: {pr['cell_type']} | {pr['n_neurons']} neurons, {pr['n_partners']} partners in the network, rho {r:.4f}", flush=True)
for t in EXTRA:
    if not (SW.ctype == t).any():
        sys.exit(f"{t} is not in the antennal-lobe subnetwork")
    own, post = ic.partners(SW.Wp, SW.ctype, t)
    m = t + "_src"
    SW.SETS[m] = (post, "row", post)
    X, r = solve(m)
    out[f"amp_{m}_{GAIN}"] = X
    rows.append(dict(modulator=m, cell_type=t, n_neurons=int(len(own)), n_partners=int(len(post)), rho=r))
    print(f"{m}: {len(own)} neurons, {len(post)} partners, rho {r:.4f}", flush=True)
np.savez_compressed(B + "handoff/f7_extra_mods_unsigned_sil.npz", mods=np.array([r["modulator"] for r in rows]),
                    n_set=np.array([r["n_partners"] for r in rows]), ro=SW.ro, **out)
pd.DataFrame(rows).to_csv(B + "data/derived/al_neuromod_extra_modulators.csv", index=False)
print("wrote handoff/f7_extra_mods_unsigned_sil.npz and data/derived/al_neuromod_extra_modulators.csv")
