#!/usr/bin/env python3
"""Is aMe4 closer to CHROMATIC than to ACHROMATIC photoreceptor input?

Checks a claim in the figure 8 optic-lobe paragraph: aMe4 is closer to chromatic
(R7/R8) than to achromatic (R1-6) photoreceptor input.

Metric: `norm` in the FAFB simple edgelist is the fraction of a neuron's input from one
partner. Propagating a seed indicator through W[i,j] = norm(i->j) for k hops gives the
fraction of each neuron's input traceable to the seed along k-step paths. Input fractions,
not synapse counts, because R1-6 outnumber R7/R8 about threefold. Reported per hop for the
chromatic, achromatic and eyelet seeds, on aMe4 and nearby cells, for both hemispheres
together and each side separately.

    python3 python/connectivity/ame4_chromatic_input.py
Output: data/derived/vignettes/ame4_photoreceptor_input.csv
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "data/derived/vignettes/ame4_photoreceptor_input.csv")

SEEDS = {"chromatic": ["R7", "R8"], "achromatic": ["R1-6"], "eyelet": ["HBeyelet"]}
TARGETS = ["aMe4", "aMe10", "Mi15", "l-LNv", "Tm5c"]
HOPS = 3


def main() -> None:
    m = pd.read_feather(os.path.join(ROOT, "data/fafb/fafb_783_meta.feather"))
    e = pd.read_feather(pinned_input(os.path.join(ROOT, "data/fafb/fafb_783_simple_edgelist.feather")))
    # 18-digit root ids as strings: as doubles they lose precision and every join misses.
    m["fafb_783_id"] = m["fafb_783_id"].astype(str)
    e["pre"] = e["pre"].astype(str)
    e["post"] = e["post"].astype(str)

    ids = pd.Index(pd.unique(pd.concat([e["pre"], e["post"]])))
    ix = {k: i for i, k in enumerate(ids)}
    n = len(ids)
    W = sp.csr_matrix((e["norm"].values,
                       (e["pre"].map(ix).values, e["post"].map(ix).values)), shape=(n, n))

    mm = m.set_index("fafb_783_id")

    def idxof(types, side=None):
        s = mm[mm["cell_type"].isin(types)]
        if side is not None:
            s = s[s["side"] == side]
        return [ix[i] for i in s.index if i in ix]

    rows = []
    for side in [None, "left", "right"]:
        tgt = {t: idxof([t], side) for t in TARGETS}
        for sname, stypes in SEEDS.items():
            sidx = idxof(stypes, side)
            if not sidx:
                continue
            x = np.zeros(n)
            x[sidx] = 1.0
            for hop in range(1, HOPS + 1):
                x = W.T.dot(x)
                for t, tix in tgt.items():
                    if not tix:
                        continue
                    rows.append(dict(side=side or "both", seed=sname, n_seed=len(sidx),
                                     target=t, n_target=len(tix), hop=hop,
                                     mean_input_frac=float(np.mean(x[tix]))))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    df.to_csv(OUT, index=False)

    piv = (df[(df.target == "aMe4") & (df.seed != "eyelet")]
           .pivot_table(index=["side", "hop"], columns="seed", values="mean_input_frac"))
    piv["ratio_chromatic_over_achromatic"] = piv["chromatic"] / piv["achromatic"].replace(0, np.nan)
    print(piv.round(5).to_string())
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
