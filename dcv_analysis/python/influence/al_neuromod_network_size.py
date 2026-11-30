"""Size of the FAFB olfactory subnetwork that Figure 7's antennal-lobe model solves on, written to a small committed table.

The network is built by the same call the sweeps make (python/influence/al_neuromod_sweeps_sil.py): influence_common.build_al_network()
with the DCV-rich antennal-lobe centrifugal types that lie outside the class-defined subnetwork added as extra types
(data/derived/influence/al_neuromod_centrifugal_pool.csv: >= 40% of >= 3-synapse output onto the antennal lobe, >= 200 output synapses).
The sweeps' solve caches (handoff/*.npz) are not committed, so numbers.R reads the neuron count from here.

Inputs (gitignored, large): data/fafb/fafb_783_meta_np.csv, data/fafb/fafb_783_simple_edgelist.feather.
Writes: data/derived/influence/al_neuromod_network_size.json
Run: python3 python/influence/al_neuromod_network_size.py   (about a minute)
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from influence import influence_common as ic

B = ic.B
pool = pd.read_csv(B + "data/derived/influence/al_neuromod_centrifugal_pool.csv")
pool9 = pool[(pool.frac_output_into_AL >= 0.40) & (pool.out_synapses >= 200) & pool.dcv_rich].cell_type.tolist()
extra = pool[pool.cell_type.isin(pool9) & ~pool.in_subnetwork].cell_type.tolist()
assert len(pool9) == 9, pool9   # the sweeps assert the same

G = ic.build_al_network(extra_types=extra)
out = {
    "n_neurons": int(len(G["nodes"])),
    "n_edges": int(G["n_edges"]),
    "n_sensory_neurons": int(G["sensory"].sum()),
    "n_sensory_channels": int(len(G["chans"])),
    "n_readout_neurons": int(len(G["ro"])),
    "n_kenyon_cells_in_readout": int(G["is_kc"].sum()),
    "extra_types": extra,
    "n_neurons_of_extra_types": {t: int((G["ctype"] == t).sum()) for t in extra},
    "rule": ("cell_class matching '%s' plus the extra types; edges with >= 3 synapses inside the set; "
             "neurons with no such edge dropped" % ic.AL_CLASS_RE),
    "inputs": ["data/fafb/fafb_783_meta_np.csv", "data/fafb/fafb_783_simple_edgelist.feather",
               "data/derived/influence/al_neuromod_centrifugal_pool.csv"],
}
p = B + "data/derived/influence/al_neuromod_network_size.json"
with open(p, "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps({k: out[k] for k in ("n_neurons", "n_edges", "n_sensory_channels")}), "->", p)
