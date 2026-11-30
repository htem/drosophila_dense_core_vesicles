"""Figure 7g: signed, silenced gain x1.3416 influence fields for the AL modulators, kept per neuron.

Operator: the signed W of influence_common.build_al_network. The first channel's baseline is re-solved and
must match the cached XB in handoff/f6_sweeps22_sil.npz before anything else runs. Each modulator is gained
on its OWN axis from the setup cache (axis_<m>; "row" = gain on the set's inputs, D_g @ W), exactly as
al_neuromod_sweeps_sil.op() does for the unsigned fields (ASB decision D1).
Writes handoff/f6_sweeps22_signed_gain134_sil.npz.
"""
import os
import sys, time, numpy as np, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import influence_common as IC
from common.dcv_paths import REPO
B = REPO + "/"; G = 1.3416
C = np.load(B+"handoff/f6_sweeps22_sil.npz", allow_pickle=True); S = np.load(B+"handoff/f6_setup22_sil.npz", allow_pickle=True)
mods = [str(m) for m in C["mods"] if not str(m).endswith("_rcp")]
net = IC.build_al_network(extra_types=[str(x) for x in S["extra_types"]])
W = net["W"].tocsr(); ro, chans, chan_nodes, sens = net["ro"], [str(c) for c in net["chans"]], net["chan_nodes"], net["sensory"]
nodes = [str(n) for n in net["nodes"]]; pos = {n: i for i, n in enumerate(nodes)}
assert len(ro) == C["XB"].shape[0] and len(chans) == C["XB"].shape[1], (len(ro), C["XB"].shape)
t0 = time.time()
def solve_k(Wmat, j):
    Wk = IC.channel_operator(Wmat, sens, chan_nodes[j]); s = np.zeros(W.shape[0]); s[chan_nodes[j]] = 1.0
    x, res = IC.solve_channel(Wk, s); assert res < 1e-8; return x[ro]
x0 = solve_k(W, 0); dev = np.abs(x0 - C["XB"][:, 0]).max() / max(np.abs(C["XB"][:, 0]).max(), 1e-300)
print("baseline check, channel %s: max rel dev vs cached XB = %.2e" % (chans[0], dev), flush=True)
assert dev < 1e-6, "operator does not reproduce the cached signed baseline"
out = {}
for m in mods:
    # sets are stored as NODE INDICES into the setup's node order; assert that order is this network's
    sidx = np.asarray(S["set_%s" % m], dtype=int)
    if m == mods[0]: assert [str(n) for n in S["nodes"]] == nodes, "node order differs from the setup cache"
    cols = sidx
    axis = str(S["axis_%s" % m]); assert axis in ("row", "col"), (m, axis)
    d = np.ones(W.shape[0]); d[cols] = G
    Wg = ((sp.diags(d) @ W) if axis == "row" else (W @ sp.diags(d))).tocsr()   # ASB D1: the sweeps' own axis
    if axis != "row": print("  WARNING: %s uses a COLUMN gain (axis_%s = %s)" % (m, m, axis), flush=True)
    A = np.zeros_like(C["XB"])
    for j in range(len(chans)): A[:, j] = solve_k(Wg, j)
    out["amp_%s_1.3416" % m] = A
    print("  %-14s set %4d axis %s (%.0fs)" % (m, len(cols), axis, time.time() - t0), flush=True)
np.savez_compressed(B+"handoff/f6_sweeps22_signed_gain134_sil.npz", XB=C["XB"], ro=ro, is_kc=C["is_kc"], mods=np.array(mods), GL=np.array(chans), gain=G, basis="signed", silenced=True, **out)
print("wrote handoff/f6_sweeps22_signed_gain134_sil.npz in %.0fs" % (time.time() - t0), flush=True)
