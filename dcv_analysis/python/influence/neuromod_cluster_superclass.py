"""Figure 7i column bar: the most common super_class among each DCV-rich connectivity cluster's neurons.

Cluster members as in neuromod_cluster_flow_unsigned_sil.py (neuromod_cluster_sensory_effector_flow.banc_members():
the BANC rows of the cluster membership table); their BANC neurons are counted by super_class from data/banc/banc_888_annotations_cache.feather.
Writes data/derived/influence/neuromod_cluster_superclass.csv: cluster, n_neurons, top super_class and its share, and the
runner-up, so a mixed cluster shows as a low share.
"""
import os
import sys, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from neuromod_cluster_sensory_effector_flow import MEMB, banc_members
from common.dcv_paths import REPO
B = REPO + "/"
memb = pd.read_csv(MEMB); mb = banc_members(memb)
a = pd.read_feather(B + "data/banc/banc_888_annotations_cache.feather", columns=["cell_type", "super_class"])
a = a[a.cell_type.notna()]; a["cell_type"] = a.cell_type.astype(str); a["super_class"] = a.super_class.astype(str)
rows = []
for c, g in mb.groupby("cluster"):
    n = a[a.cell_type.isin(set(g.cell_type.astype(str)))].super_class.value_counts()
    rows.append(dict(cluster=c, cluster_name=g.cluster_name.iloc[0], n_neurons=int(n.sum()),
                     super_class=n.index[0], share=round(n.iloc[0] / n.sum(), 3),
                     runner_up=n.index[1] if len(n) > 1 else "", runner_up_share=round(n.iloc[1] / n.sum(), 3) if len(n) > 1 else 0.0))
D = pd.DataFrame(rows).sort_values("cluster", key=lambda s: s.str[1:].astype(int))
D.to_csv(B + "data/derived/influence/neuromod_cluster_superclass.csv", index=False)
print(D[["cluster", "n_neurons", "super_class", "share", "runner_up", "runner_up_share"]].to_string(index=False))
