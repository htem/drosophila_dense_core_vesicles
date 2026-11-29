#!/usr/bin/env python3
"""Do DCV-rich intrinsic BANC neurons wire to DCV-rich targets, beyond where they live?

Figure 6 heatmap: synapses between neurons binned by soma-DCV percentile bracket (pre x post),
observed against a neuropil-composition expectation. DCV-rich neurons cluster in particular
neuropils and neurons wire locally, so a raw matrix shows diagonal enrichment regardless:

    p_k[j] = share of synapses in neuropil k whose POST is in bracket j
    c[i,k] = synapses from a bracket-i PRE that land in neuropil k
    E[i,j] = sum_k  c[i,k] * p_k[j]
    report  O[i,j] / E[i,j]

i.e. given only WHERE a bracket-i neuron's outputs land, how many bracket-j partners to expect.
O and E come from the same streaming pass over the BANC v888 synapse parquet on GCS (only rows
with both partners in data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv are kept).

Output: data/derived/dcv_appearance/banc_dcv_percentile_connectivity.csv. The Poisson test (BH q, in log space)
is done downstream in R/figures/panels_dcv_percentile_connectivity.R. A permutation null would
need this stream re-run per draw; do not fake one from the aggregates.

    python3 python/connectivity/dcv_percentile_connectivity.py [--by-region] [--syn <local parquet>]

--syn reads a local copy of that same GCS parquet (on O2:
/n/data1/hms/neurobio/wilson/dcv_ssl/review_2026_10_15/o9/banc_888_synapses_v2_enriched.parquet,
10,324,724,529 bytes) instead of streaming it; without it the GCS object is streamed. Either way
the source is printed, so a log says which file a table came from.
"""

from __future__ import annotations

import csv
import os
import sys
from collections import defaultdict

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BRACKETS = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_intrinsic_dcv_brackets.csv")
OUT = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_dcv_percentile_connectivity.csv")
# --by-region (figure 4a region facets): the same accumulation per region, counting a synapse
# only when BOTH partners are in that region, plus the whole CNS. Writes OUT_REGION only.
REGIONS = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_intrinsic_dcv_regions.csv")
OUT_REGION = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_dcv_percentile_connectivity_by_region.csv")
SYN = ("brain-and-nerve-cord_exports/processed_data/banc/banc_888/"
       "banc_888_synapses_v2_enriched.parquet")
ORDER = ["<1st", "1-5", "5-25", "25-50", "50-75", "75-95", "95-99", ">99"]


def main() -> int:
    args = sys.argv[1:]
    by_region = "--by-region" in args
    syn_local = args[args.index("--syn") + 1] if "--syn" in args else None
    # smoke tests: read only the first N row groups and write somewhere other than data/derived/dcv_appearance,
    # so a test output can never be mistaken for (or committed as) the real table
    max_rg = int(args[args.index("--max-row-groups") + 1]) if "--max-row-groups" in args else None
    out_dir = args[args.index("--out-dir") + 1] if "--out-dir" in args else None
    if max_rg is not None and out_dir is None:
        sys.exit("--max-row-groups without --out-dir would overwrite the real table with a partial "
                 "one; give --out-dir for a smoke test.")
    out = os.path.join(out_dir, os.path.basename(OUT)) if out_dir else OUT
    out_region = os.path.join(out_dir, os.path.basename(OUT_REGION)) if out_dir else OUT_REGION
    if not os.path.exists(BRACKETS):
        sys.exit(f"{BRACKETS} ABSENT -- run build_banc_intrinsic_dcv_brackets() first. "
                 "Refusing to invent a bracket assignment.")
    with open(BRACKETS) as fh:
        bracket = {r["root_id"]: r["bracket"] for r in csv.DictReader(fh)}
    labels = [b for b in ORDER if b in set(bracket.values())]
    idx = {b: i for i, b in enumerate(labels)}
    n = len(labels)
    print(f"{len(bracket):,} intrinsic scored neurons over {n} brackets", flush=True)
    region = {}
    if by_region:
        if not os.path.exists(REGIONS):
            sys.exit(f"{REGIONS} ABSENT -- run build_banc_intrinsic_dcv_regions() first.")
        with open(REGIONS) as fh:
            region = {r["root_id"]: r["region"] for r in csv.DictReader(fh) if r["region"]}
    groups = ["whole CNS"] + (sorted(set(region.values())) if by_region else [])

    import pyarrow.parquet as pq

    if syn_local:
        if not os.path.exists(syn_local):
            sys.exit(f"--syn {syn_local} ABSENT")
        print(f"synapses: LOCAL copy {syn_local} ({os.path.getsize(syn_local):,} bytes)", flush=True)
        pf = pq.ParquetFile(syn_local)
    else:
        import gcsfs
        print(f"synapses: streaming gs://{SYN}", flush=True)
        fs = gcsfs.GCSFileSystem(token="google_default")
        pf = pq.ParquetFile(fs.open(SYN, "rb"))
    print(f"  {pf.metadata.num_rows:,} rows in {pf.metadata.num_row_groups} row groups", flush=True)

    # one (O, C, P) set per group; "whole CNS" is the original analysis
    OG = {g: np.zeros((n, n), dtype=np.int64) for g in groups}
    CG = {g: defaultdict(lambda: np.zeros(n, dtype=np.int64)) for g in groups}
    PG = {g: defaultdict(lambda: np.zeros(n, dtype=np.int64)) for g in groups}
    O, C, P = OG["whole CNS"], CG["whole CNS"], PG["whole CNS"]
    kept = seen = 0

    n_rg = pf.metadata.num_row_groups if max_rg is None else min(max_rg, pf.metadata.num_row_groups)
    if n_rg < pf.metadata.num_row_groups:
        print(f"WARNING: SMOKE TEST, reading {n_rg} of {pf.metadata.num_row_groups} row groups", flush=True)
    for g in range(n_rg):
        t = pf.read_row_group(g, columns=["pre_root_id", "post_root_id", "neuropil"])
        pre = t.column("pre_root_id").to_pylist()
        post = t.column("post_root_id").to_pylist()
        npl = t.column("neuropil").to_pylist()
        seen += len(pre)
        for a, b, k in zip(pre, post, npl):
            ba = bracket.get(str(a))
            if ba is None:
                continue
            bb = bracket.get(str(b))
            if bb is None:
                continue
            ia, ib = idx[ba], idx[bb]
            O[ia, ib] += 1
            kk = k if k is not None else "NA"
            C[kk][ia] += 1
            P[kk][ib] += 1
            kept += 1
            if by_region:
                ra = region.get(str(a))
                if ra is not None and ra == region.get(str(b)):
                    OG[ra][ia, ib] += 1
                    CG[ra][kk][ia] += 1
                    PG[ra][kk][ib] += 1
        if g % 100 == 0:
            print(f"  row group {g}/{pf.metadata.num_row_groups}  "
                  f"{seen:,} scanned, {kept:,} kept", flush=True)

    if not kept:
        sys.exit("no synapse had BOTH partners among the scored intrinsic neurons -- that is "
                 "an id-key mismatch, not a biological result. Refusing to write an empty "
                 "matrix that would plot as a valid heatmap.")

    def expect(Cg, Pg):
        """E[i,j] = sum_k C[k][i] * P[k][j] / sum_j P[k][j]."""
        E = np.zeros((n, n), dtype=float)
        for k, cvec in Cg.items():
            pvec = Pg[k].astype(float)
            s = pvec.sum()
            if s <= 0:
                continue
            E += np.outer(cvec.astype(float), pvec / s)
        return E
    E = expect(C, P)

    if by_region:
        with open(out_region, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["region", "pre_bracket", "post_bracket", "observed", "expected", "log2_oe"])
            for g in groups:
                Eg, Og = expect(CG[g], PG[g]), OG[g]
                for i, a in enumerate(labels):
                    for j, b in enumerate(labels):
                        e = Eg[i, j]
                        w.writerow([g, a, b, int(Og[i, j]), f"{e:.3f}",
                                    f"{np.log2(Og[i, j] / e):.4f}" if (e > 0 and Og[i, j] > 0) else ""])
                print(f"  {g}: {int(Og.sum()):,} synapses", flush=True)
        print(f"kept {kept:,} of {seen:,} synapses; wrote {out_region} "
              f"(the whole-CNS file {os.path.relpath(OUT, REPO)} was NOT rewritten)")
        return 0

    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pre_bracket", "post_bracket", "observed", "expected", "log2_oe"])
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                e = E[i, j]
                w.writerow([a, b, int(O[i, j]), f"{e:.3f}",
                            f"{np.log2(O[i, j] / e):.4f}" if (e > 0 and O[i, j] > 0) else ""])
    print(f"kept {kept:,} of {seen:,} synapses; wrote {out}")
    print("diagonal O/E:", [f"{O[i,i]/E[i,i]:.2f}" if E[i, i] > 0 else "na"
                            for i in range(n)])
    return 0


if __name__ == "__main__":
    sys.exit(main())
