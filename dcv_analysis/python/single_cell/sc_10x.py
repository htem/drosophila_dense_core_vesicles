"""Shared helpers for the 10X single-cell arms: read a 10X matrix, thin it to a common depth, and
locate the Seroka et al. 2022 embryo matrices (GEO GSE202987).

Used by python/single_cell/developmental_arms.py (the figure S5d larva and embryo arms, whose embryo rows
figure S5h also draws).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/, for the shared packages
import os
import sys

import numpy as np
import pandas as pd
import scipy.io as sio

from common.dcv_paths import dcv_path

# Seroka et al. 2022 (Dev Biol, doi 10.1016/j.ydbio.2022.05.018), GEO GSE202987: whole embryos at
# stages 12, 14 and 16. GSE202987_RAW.tar holds one aggregated 10X matrix per stage.
SEROKA_DIR = os.path.join(dcv_path("singlecell_root"), "GSE202987_seroka_2022_et_al")
SEROKA_SAMPLES = [("stg12", "GSM6145582"), ("stg14", "GSM6145584"), ("stg16", "GSM6145586")]


def seroka_files(stg, gsm):
    """-> (matrix, features) paths for one Seroka stage."""
    return (os.path.join(SEROKA_DIR, f"{gsm}_{stg}_aggregated_matrix.mtx.gz"),
            os.path.join(SEROKA_DIR, f"{gsm}_{stg}_aggregated_features.tsv.gz"))


def thin(mat, gi, cols, totals, target, seed):
    """Binomial down-sample the named genes to `target` UMI over `cols`.

    Cells below target are EXCLUDED upstream, never passed in: a thinned call on a cell that cannot
    be thinned does not exist.
    """
    rng = np.random.default_rng(seed)
    prob = np.clip(target / totals[cols], 0, 1)
    return {g: rng.binomial(
        np.asarray(mat[gi[g], cols].todense()).ravel().astype(np.int64), prob) > 0
        for g in gi}


def load_10x(mtx, features, want):  # -> (CSR genes x cells, {symbol: row}, UMI per cell); exits if a gene is absent
    if os.path.getsize(mtx) == 0:
        sys.exit(f"{mtx} is EMPTY (a 0-byte cloud placeholder?); re-fetch it from GEO.")
    gf = pd.read_csv(features, sep="\t", header=None)
    sym = (gf.iloc[:, 1] if gf.shape[1] > 1 else gf.iloc[:, 0]).astype(str)
    M = sio.mmread(mtx).tocsr()
    gi = {s: int(i) for i, s in enumerate(sym) if s in want}
    miss = [g for g in want if g not in gi]
    if miss:
        sys.exit(f"genes absent from {os.path.basename(mtx)}: {miss}")
    return M, gi, np.asarray(M.sum(axis=0)).ravel()
