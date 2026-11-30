#!/usr/bin/env python3
"""Per-hemilineage pseudobulk expression of every peptide and machinery gene in the nerve cord
(Cachero et al. 2026 VNC.neurons.loom), for the figure 3 gene-by-gene follow-on to the
machinery composite.

Mature cells only, hemilineages with >= MIN_CELLS cells. Per (hemilineage, gene), computed per
developmental stage and then combined so unevenly sampled stages get equal footing (ASB, 2026-09-03):
  * pseudobulk -- per stage, summed counts / summed nUMI x 1e4; summed over stages.
  * mean_cp10k -- per stage, mean of each cell's cp10k; summed over stages (a robustness check).
  * frac_pos   -- per stage, fraction of cells with any count; averaged over stages.
  * n_cells, n_stages.
Only the wanted gene rows of the matrix are read (the full matrix is ~51 GB dense).

  python3 python/single_cell/cachero_hemilineage_gene_dcv.py
Writes: data/single_cell/cachero_hemilineage_gene_expression.csv

  python3 python/single_cell/cachero_hemilineage_gene_dcv.py --s4e      (figure S7 b, ASB 2026-11-10)
Writes: data/single_cell/cachero_hemilineage_gene_expression_s4e.csv -- the same quantities for the
S4e volcano hits only (rows of data/derived/single_cell/expression_added_genes.csv whose `source` starts "S4e"), family
"s4e_hit". One gene of the main table (CHECK_GENE) is recomputed with them and compared, so a change
in the recipe stops the run instead of writing values on a different footing. The main table is not
touched.
"""
from __future__ import annotations
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import os
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "python"))
from np_expression_vs_atlas import gene_table  # noqa: E402  the one curated gene list

OUT = os.path.join(REPO, "data", "single_cell", "cachero_hemilineage_gene_expression.csv")
OUT_S4E = os.path.join(REPO, "data", "single_cell", "cachero_hemilineage_gene_expression_s4e.csv")
S4E_SRC = os.path.join(REPO, "data", "derived", "single_cell", "expression_added_genes.csv")
CHECK_GENE = "Pal2"   # a main-table gene recomputed in --s4e mode, to prove the recipe is unchanged
MIN_CELLS = 20   # matches R/analysis/brain_hemilineage_machinery.R, so the two arms agree


def cachero_dir() -> str:
    """Resolve the external Cachero directory through the repo's own path config."""
    r = subprocess.run(
        ["Rscript", "-e",
         'suppressMessages(source("R/startup/load_light.R")); '
         'cat(dirname(dcv_ext("cachero_et_al_2026","x")))'],
        capture_output=True, text=True, cwd=REPO)
    d = r.stdout.strip()
    if not d or not os.path.isdir(d):
        sys.exit("cachero_hemilineage_gene_dcv: cannot resolve cachero_et_al_2026 "
                 "(see data/private/paths.csv). Rscript said: %r" % r.stdout)
    return d


def attr(f, name):
    """A loom column attribute as a numpy array of str."""
    v = f["col_attrs/" + name][:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v])


def s4e_rows(symbols_available: set[str]):
    """(gene, "s4e_hit", atlas_symbol) for the S4e volcano hits, plus CHECK_GENE (family "check")."""
    from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402
    a = pd.read_csv(S4E_SRC)
    want = a.gene[a.source.astype(str).str.startswith("S4e")].tolist()
    if not want:
        sys.exit("cachero_hemilineage_gene_dcv --s4e: no S4e rows in %s" % S4E_SRC)
    res = resolve_gene_symbols(want + [CHECK_GENE], sorted(symbols_available), context="Cachero loom, S4e hits")
    miss = [g for g in want if g not in res]
    if miss:
        print("  WARNING: S4e hits NOT in the loom, absent from the companion table: %s" % ", ".join(miss))
    if CHECK_GENE not in res:
        sys.exit("cachero_hemilineage_gene_dcv --s4e: check gene %s not in the loom" % CHECK_GENE)
    return [(g, "s4e_hit", res[g]) for g in want if g in res] + [(CHECK_GENE, "check", res[CHECK_GENE])]


def main() -> int:
    s4e = "--s4e" in sys.argv[1:]
    p = os.path.join(cachero_dir(), "VNC.neurons.loom")
    if not os.path.exists(p):
        sys.exit("cachero_hemilineage_gene_dcv: %s ABSENT" % p)

    with h5py.File(p, "r") as f:
        genes = np.array([x.decode() if isinstance(x, bytes) else x
                          for x in f["row_attrs/Gene"][:]])
        if s4e:
            gene_rows, missing = s4e_rows(set(genes)), []
        else:
            gene_rows, missing = gene_table(set(genes))
        if missing:
            print("  peptide genes NOT in the atlas: %s" % ", ".join(missing))
        hemi = attr(f, "hemilineage")
        mature = attr(f, "maturation") == "mature"
        stage = attr(f, "Stage")
        umi = f["col_attrs/nUMI"][:].astype(np.float64)

        # Mature cells only: precursors have not switched on their peptide programme yet.
        ok = mature & (hemi != "") & (hemi != "NA") & ~pd.isna(hemi) & (umi > 0)
        tab = pd.Series(hemi[ok]).value_counts()
        keep = sorted(tab.index[tab >= MIN_CELLS])
        print("  %d mature cells; %d hemilineages with >= %d cells (of %d)"
              % (ok.sum(), len(keep), MIN_CELLS, tab.size))

        idx = {g: k for k, g in enumerate(genes)}
        # Per stage, then summed (ASB, 2026-09-03): capture is uneven across the four stages, so
        # one pooled pseudobulk would weight each hemilineage by whichever stage sampled it most.
        # Matches figure 3's machinery composite.
        stages = sorted(set(stage[ok]))
        print("  stages: %s" % ", ".join("%s (n=%d)" % (t, int((ok & (stage == t)).sum()))
                                         for t in stages))
        rows = []
        for name, fam, sym in gene_rows:
            v = f["matrix"][idx[sym], :].astype(np.float64)
            cp = v / umi * 1e4
            for h in keep:
                m = ok & (hemi == h)
                pb_t, mc_t, fp_t, n_t = [], [], [], []
                for t in stages:
                    mt = m & (stage == t)
                    if not mt.any():
                        continue
                    denom = umi[mt].sum()
                    if denom <= 0:
                        continue
                    pb_t.append(v[mt].sum() / denom * 1e4)
                    mc_t.append(cp[mt].mean())
                    fp_t.append((v[mt] > 0).mean())
                    n_t.append(int(mt.sum()))
                if not pb_t:
                    continue
                rows.append({
                    "hemilineage": h, "gene": name, "family": fam, "atlas_symbol": sym,
                    "n_cells": int(m.sum()),
                    "n_stages": len(pb_t),
                    # Summed over stages.
                    "pseudobulk": float(sum(pb_t)),
                    "mean_cp10k": float(sum(mc_t)),
                    # A proportion, so averaged over stages (a sum could exceed 1).
                    "frac_pos": float(sum(fp_t) / len(fp_t)),
                })
            print("    %s" % name, end="", flush=True)
        print()

    out = pd.DataFrame(rows)
    dest = OUT
    if s4e:
        # THE RECIPE CHECK: CHECK_GENE recomputed here must equal the main table's values.
        main_t = pd.read_csv(OUT)
        chk = out[out.family == "check"].merge(main_t[main_t.gene == CHECK_GENE], on="hemilineage",
                                               suffixes=("", "_main"))
        if len(chk) != (main_t.gene == CHECK_GENE).sum() or len(chk) == 0:
            sys.exit("cachero_hemilineage_gene_dcv --s4e: %s hemilineages differ from %s (%d vs %d)"
                     % (CHECK_GENE, OUT, len(chk), (main_t.gene == CHECK_GENE).sum()))
        dif = max(abs(chk.pseudobulk - chk.pseudobulk_main).max(), abs(chk.mean_cp10k - chk.mean_cp10k_main).max())
        if dif > 1e-9:
            sys.exit("cachero_hemilineage_gene_dcv --s4e: %s differs from %s by up to %g -- recipe changed, "
                     "nothing written" % (CHECK_GENE, OUT, dif))
        print("  %s check vs %s: max |diff| %.2g over %d hemilineages" % (CHECK_GENE, OUT, dif, len(chk)))
        out = out[out.family != "check"]
        dest = OUT_S4E
    out.to_csv(dest, index=False)
    print("  wrote %s (%d rows, %d hemilineages x %d genes)"
          % (dest, len(out), out.hemilineage.nunique(), out.gene.nunique()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
