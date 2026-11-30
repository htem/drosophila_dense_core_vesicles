#!/usr/bin/env python3
"""Is proctolin ENRICHED in motor neurons, in brain and nerve-cord transcriptomes? (Figure 4a)

Microscopy shows proctolin is present in motor neurons; enrichment needs a comparison with
other neurons (ASB, 2026-09-01). Two independent transcriptomes:

  BRAIN  Allen et al. 2026 adult central brain, per-cell cache (allen_percell_expr_brain.csv.gz)
  CORD   Cachero et al. 2026 pupal nerve cord, raw counts from VNC.neurons.loom

Motor call = the manuscript's: rhea AND futsch AND twit detected (>= 1 read; Nguyen et al. 2024),
as in motor_neuron_peptides.py and allen_brain_peptides.R. The motor call does NOT use the
detection threshold below: it stays the manuscript's definition of a motor neuron.

DETECTION THRESHOLD. A panel gene counts as detected in a cell when it has at least `--min-reads`
reads there (default 1, the Figure 4a rule; ASB 2026-11-24 compared 10 and kept 1). The threshold is applied to the raw counts (frac_mn, frac_other, enrichment) and to
the DEPTH-MATCHED counts (the `_ds` columns, which the panel draws and the ranking uses). Depth
matching binomially thins every cell to a common library size D (the 10th percentile of nUMI in
each atlas; cells shallower than D are left out of the matched comparison, never counted as
negatives), so a rule above 1 read after thinning is stricter than on raw counts: 10 reads means
10 out of D UMI. D is printed and written to the CSV (`ds_depth_umi`).

Every panel neuropeptide (and, separately, amine/packaging genes) is scored and ranked on the
depth-matched enrichment, so Proc is read against the field.

  python3 python/connectivity/proctolin_motor_enrichment.py [--min-reads 1] [--out CSV]
Writes: data/derived/single_cell/proctolin_motor_enrichment.csv  (one row per gene per region)
"""
import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join("data", "derived", "single_cell", "proctolin_motor_enrichment.csv")
MOTOR = ["rhea", "futsch", "twit"]
DS_DEPTH_Q = 0.10        # target depth = this quantile of nUMI, as in both atlas builders
AMINES = {"Vmat", "VGlut", "VAChT", "Gad1", "Ddc", "Tbh", "Tdc1", "Tdc2", "Trh", "ple", "Hn"}


def _ext(key, fname):
    """Resolve an external atlas path the way dcv_ext() does, without R."""
    p = os.path.join("data", "private", "paths.csv")
    roots = {}
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            roots[r["key"]] = r["path"]
    env = os.environ.get("DCV_" + key.upper())
    root = env or roots.get(key + "_root") or roots.get(key)
    if not root:
        raise SystemExit(f"cannot resolve the {key} root; add it to data/private/paths.csv")
    return os.path.join(root, fname)


def _panel_genes():
    """Neuropeptide precursors from data/reference/np_gene_panel.csv (both spellings), and alt -> gene."""
    panel = list(csv.DictReader(open(os.path.join(REPO, "data", "reference", "np_gene_panel.csv"))))
    peptides, alt = set(), {}
    for r in panel:
        for k in ("gene", "alt"):
            if (r.get(k) or "").strip():
                peptides.add(r[k].strip())
        if (r.get("alt") or "").strip():
            alt[r["alt"].strip()] = r["gene"].strip()
    return peptides, alt


def _row(region, atlas, gene, cls, is_mn, dm, det_raw, det_ds, depth):
    """One gene's motor-vs-other detection, raw and depth-matched. Ratios are NaN when the
    other group has no detecting cell (an unscoreable ratio, not an infinite one)."""
    fm, fo = float(det_raw[is_mn].mean()), float(det_raw[~is_mn].mean())
    fm_ds, fo_ds = float(det_ds[is_mn & dm].mean()), float(det_ds[~is_mn & dm].mean())
    return dict(region=region, atlas=atlas, gene=gene, gene_class=cls,
                n_mn=int(is_mn.sum()), n_other=int((~is_mn).sum()),
                n_mn_ds=int((is_mn & dm).sum()), n_other_ds=int((~is_mn & dm).sum()),
                frac_mn=fm, frac_other=fo,
                enrichment=(fm / fo) if fo > 0 else float("nan"),
                frac_mn_ds=fm_ds, frac_other_ds=fo_ds,
                enrichment_ds=(fm_ds / fo_ds) if fo_ds > 0 else float("nan"),
                ds_depth_umi=depth)


def brain_rows(min_reads, peptides):
    """Allen central brain. The expression cache stores log1p CP10K levels; counts are recovered
    exactly as expm1(level) * library / 1e4 (raw: library = nUMI; depth-matched `dsexpr_`:
    library = D, the thinning draw allen_brain_peptides.R made with set.seed(1))."""
    allen = _ext("allen", "allen_percell_expr_brain.csv.gz")
    hdr = pd.read_csv(allen, nrows=0).columns.tolist()
    genes = [c[len("expr_"):] for c in hdr if c.startswith("expr_")]
    score = [g for g in genes if g not in MOTOR and (g in peptides or g in AMINES)]
    if len(score) < 20:
        raise SystemExit(f"only {len(score)} panel genes in the Allen cache -- too few to rank against")
    if not set(MOTOR) <= set(genes):
        raise SystemExit(f"Allen cache lacks motor markers {set(MOTOR) - set(genes)}; refusing to guess")
    miss_ds = [g for g in score if "dsexpr_" + g not in hdr]
    if miss_ds:
        raise SystemExit(f"Allen cache has no dsexpr_ column for {miss_ds}: no depth-matched counts")
    use = ["nUMI", "depth_matched"] + ["expr_" + g for g in MOTOR + score] + ["dsexpr_" + g for g in score]
    pc = pd.read_csv(allen, usecols=use, low_memory=False)
    numi = pc["nUMI"].to_numpy(float)
    depth = float(np.quantile(numi[numi > 0], DS_DEPTH_Q))     # R quantile type 7 == numpy linear
    dm = pc["depth_matched"].astype(str).str.upper().isin(["TRUE", "1", "T"]).to_numpy()
    if int(dm.sum()) != int((numi >= depth).sum()):
        raise SystemExit(f"recomputed target depth {depth:.0f} does not reproduce the cache's "
                         "depth_matched flag -- the dsexpr_ counts cannot be recovered")

    def counts(col, lib):
        x = np.expm1(pc[col].to_numpy(float)) * lib / 1e4
        return np.rint(np.nan_to_num(x, nan=0.0))   # NaN = too shallow to thin; excluded via dm

    is_mn = np.ones(len(pc), bool)
    for m in MOTOR:
        is_mn &= counts("expr_" + m, numi) >= 1      # the manuscript's call, any read
    print(f"brain: {int(is_mn.sum())} motor of {len(pc)} cells; depth-matched to D = {depth:,.0f} "
          f"UMI ({int(dm.sum()):,} cells retained); detection >= {min_reads} read(s)")
    rows = []
    for g in score:
        rows.append(_row("brain", "Allen et al. 2026", g, "amine" if g in AMINES else "neuropeptide",
                         is_mn, dm, counts("expr_" + g, numi) >= min_reads,
                         counts("dsexpr_" + g, depth) >= min_reads, depth))
    return rows


def cord_rows(min_reads, alt):
    """Cachero nerve cord, all stages, mature neurons: raw counts from the loom, thinned to D
    with the same generator and seed as motor_neuron_peptides.py. Genes are those of the cord
    summary the panel has drawn (motor_neuron_gene_summary_cachero.csv, all_stages), minus Arc1."""
    import h5py
    from single_cell import motor_neuron_peptides as mnp
    summ = pd.read_csv(_ext("cachero", "motor_neuron_gene_summary_cachero.csv"))
    summ = summ[(summ["subset"] == "all_stages") & summ["kind"].isin(["peptide", "monoamine", "packaging"])
                & (summ["gene"].str.lower() != "arc1")]
    kind = dict(zip(summ["gene"], summ["kind"]))
    f = h5py.File(mnp._resolve_loom(), "r")
    genes = mnp.decode(f["row_attrs"]["Gene"])
    res = mnp.resolve_gene_symbols(MOTOR + list(kind), genes, context="Cachero VNC loom")
    idx = dict(res.index)
    lost = [g for g in kind if g not in idx]
    if lost:
        raise SystemExit(f"cord genes in the summary but not resolvable in the loom: {lost}")
    order = sorted({i: g for g, i in idx.items() if g in MOTOR or g in kind}.items())
    rows_i = np.array([i for i, _ in order])
    name_of = [g for _, g in order]
    mat = f["matrix"][rows_i, :].T.astype(np.int64)   # cells x genes, raw counts
    ca = f["col_attrs"]
    numi = np.asarray(ca["nUMI"][:], float)
    mature = pd.Series(mnp.decode(ca["maturation"])).str.lower().str.startswith("mature").to_numpy()
    f.close()
    depth = float(np.nanquantile(numi[numi > 0], DS_DEPTH_Q))
    dm_all = numi >= depth
    p = np.where(dm_all, depth / np.maximum(numi, 1), 0.0)
    thinned = np.random.default_rng(1).binomial(mat, p[:, None])
    col = {g: j for j, g in enumerate(name_of)}
    is_mn = np.ones(len(numi), bool)
    for m in MOTOR:
        is_mn &= mat[:, col[m]] >= 1                  # the manuscript's call, any read
    sel = mature
    print(f"cord: {int((is_mn & sel).sum())} motor of {int(sel.sum())} mature cells; depth-matched to "
          f"D = {depth:,.0f} UMI ({int((dm_all & sel).sum()):,} mature cells retained); "
          f"detection >= {min_reads} read(s)")
    rows = []
    for g in kind:
        j = col[g]
        rows.append(_row("nerve cord", "Cachero et al. 2026", alt.get(g, g),
                         "neuropeptide" if kind[g] == "peptide" else "amine",
                         is_mn[sel], dm_all[sel], mat[sel, j] >= min_reads,
                         thinned[sel, j] >= min_reads, depth))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--min-reads", type=int, default=1,
                    help="reads a gene needs in a cell to count as detected (default 1, Figure 4a)")
    ap.add_argument("--out", default=OUT, help=f"output CSV (default {OUT})")
    a = ap.parse_args(argv)
    if a.min_reads < 1:
        raise SystemExit("--min-reads must be >= 1")
    peptides, alt = _panel_genes()
    df = pd.DataFrame(brain_rows(a.min_reads, peptides) + cord_rows(a.min_reads, alt))
    df["min_reads"] = a.min_reads
    # `expressed` (detected in >= 1% of motor neurons) is a flag only; the ranking runs over every gene.
    df["expressed"] = df["frac_mn"] >= 0.01
    # Genes found in motor neurons but in NO other depth-matched cell have no finite ratio; they
    # are not ranked, so say which, since any of them could otherwise read as outranking Proc.
    inf = df[(df["frac_other_ds"] == 0) & (df["frac_mn_ds"] > 0)]
    if len(inf):
        print("WARNING unranked (detected in motor neurons, in no other depth-matched cell): "
              + ", ".join(f"{r.region}/{r.gene} ({r.frac_mn_ds * r.n_mn_ds:.0f} motor cells)"
                          for r in inf.itertuples()), file=sys.stderr)
    df["rank_enrichment"] = (df.groupby(["region", "gene_class"])["enrichment_ds"]
                             .rank(ascending=False, method="min"))
    df = df.sort_values(["region", "enrichment_ds"], ascending=[True, False])
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    df.to_csv(a.out, index=False)
    print(f"wrote {a.out} ({len(df)} rows)")
    for reg in df.region.unique():
        for cls in ("neuropeptide", "amine"):
            d = df[(df.region == reg) & (df.gene_class == cls)].sort_values("rank_enrichment")
            n_ranked = int(d.enrichment_ds.notna().sum())
            print(f"\n{reg}: {len(d)} {cls} gene(s), {n_ranked} with a finite depth-matched ratio")
            p = d[d.gene.str.lower() == "proc"]
            if len(p):
                r = p.iloc[0]
                print(f"  Proc  depth-matched {100*r.frac_mn_ds:.2f}% of motor vs {100*r.frac_other_ds:.3f}% "
                      f"of other = {r.enrichment_ds:.3g}x (raw {r.enrichment:.3g}x), rank "
                      f"{int(r.rank_enrichment)} of {n_ranked}")
            print("  top 5:", ", ".join(f"{x.gene} {x.enrichment_ds:.3g}x" for x in d.head(5).itertuples()))


if __name__ == "__main__":
    main()
