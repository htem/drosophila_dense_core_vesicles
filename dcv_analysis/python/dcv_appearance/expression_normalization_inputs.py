#!/usr/bin/env python3
"""Inputs for the figure S6 normalization check: housekeeping-gene expression per cell type, per atlas.

Figure S6's test ranks each gene's pooled type-mean cp10k (`pseudobulk_type` in
data/single_cell/np_celltype_expr_fold.csv, python/single_cell/np_expression_vs_atlas.py) against DCV density. The
fold table does not carry housekeeping genes, so this reads them from the source atlases with the SAME
cell masks and the SAME pooled estimator (sum of counts / sum of library sizes, x 1e4; an equal-cell
mean in ORN, which stores no library size).

A control gene (amon, Pal2, sNPF) goes through the same code and R/analysis/expression_normalization_check.R
compares it with the committed fold table, so a mask or estimator that differs from S6 fails loudly.
`__ALL__` is the pooled sum over ALL genes: 1e4 in the cell atlases, 1e6 in MB (TPM). The library-size arm needs it as the denominator.

Arms read here: ORN (GSE162121), PN (GSE161228), OPTIC (GSE156455), MB (Aso 2019 xlsx). The CX arm is an
R object, so R/analysis/expression_normalization_check.R --extract-cx reads it.

  python3 python/dcv_appearance/expression_normalization_inputs.py --orn <h5ad> --pn <h5ad> --optic-dir <dir> --mb <xlsx> --out <csv>
Run 2026-11-04: ORN, PN and OPTIC on O2 from GEO files (the Dropbox copies are 0-byte placeholders on the
laptop), in agent_scratch/s6norm; MB on the laptop from the same xlsx mb_aso_np_expression.py reads.

Any arm may be omitted; rows for arms not read are kept from --out if it exists. Output columns:
arm, cell_type, gene, pb_cp10k, n_cells, median_lib (median per-cell raw library size if the atlas stores
one, else NaN; for MB, median mapped reads). All are public GEO files; see the PROVENANCE row.
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

HK = ["Act5C", "Gapdh1", "alphaTub84B", "RpL32", "RpS17"]
CONTROL = ["amon", "Pal2", "sNPF"]
WANT = HK + CONTROL
MIN_CELLS_PN = 5        # as np_expression_vs_atlas.py
MIN_CELLS_OPTIC = 50    # as np_expression_vs_atlas.py
CHUNK = 5_000_000
MB_ALIASES = {"\u03b1Tub84B": "alphaTub84B"}   # the Aso xlsx writes the Greek letter


def decode_obs(f, key):  # an obs column of an h5ad as strings (same decoding as np_expression_vs_atlas.py)
    import h5py
    o = f["obs"][key]
    if isinstance(o, h5py.Group) and "categories" in o:
        cats = [x.decode() if isinstance(x, bytes) else str(x) for x in o["categories"][:]]
        codes = o["codes"][:]
    else:
        cats = [x.decode() if isinstance(x, bytes) else str(x) for x in f["obs"]["__categories"][key][:]]
        codes = o[:]
    return np.array([cats[c] if c >= 0 else "nan" for c in codes])


def col_index(symbols, context):
    """Exact symbol match only. A gene the atlas lacks is named, never substituted."""
    idx = {s: i for i, s in enumerate(symbols)}
    missing = [g for g in WANT if g not in idx]
    if missing:
        print(f"WARNING {context}: not in the atlas, so absent from the output: {missing}", flush=True)
    return {g: idx[g] for g in WANT if g in idx}


def pooled_rows(arm, types, type_of, lin, totals, cols, med_lib=None):
    """lin = cells x genes cp10k over the whole atlas; pooled = sum(cp10k * total) / sum(total).
    totals = None gives the equal-cell mean."""
    if totals is None:
        totals = np.ones(len(type_of))
    rows = []
    for t in types:
        m = type_of == t
        tot = totals[m]
        lib = float(np.median(med_lib[m])) if med_lib is not None else np.nan
        pooled_all = float((lin[m].sum(1) * tot).sum() / tot.sum())
        rows.append((arm, t, "__ALL__", pooled_all, int(m.sum()), lib))
        for g, k in cols.items():
            rows.append((arm, t, g, float((lin[m][:, k] * tot).sum() / tot.sum()), int(m.sum()), lib))
    return rows


def arm_h5ad(path, arm):
    import h5py
    f = h5py.File(path, "r")
    genes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["_index"][:]]
    cols = col_index(genes, arm)
    stage = decode_obs(f, "stage")
    obs_keys = list(f["obs"].keys())
    print(f"{arm}: obs keys {obs_keys}", flush=True)
    raw = next((k for k in ("n_counts", "nCount_RNA", "n_UMI", "nUMI", "total_counts") if k in obs_keys), None)
    med_lib = f["obs"][raw][:].astype(float) if raw else None
    print(f"{arm}: raw library column = {raw}", flush=True)
    if arm == "ORN":
        lab = np.array([re.sub(r"\*$", "", g) for g in decode_obs(f, "matched_decoded")])
        ok = (stage == "adult") & ~np.isin(lab, ["unmatched_or_unannotated", "nan"]) & \
            ~np.char.startswith(lab.astype(str), "MARS_")
        type_of = np.where(ok, lab, "")
        types = sorted(set(type_of[ok]))
    else:
        pn = decode_obs(f, "PN_type")
        bad = re.compile(r"^MARS_| or | and ")
        ok = (stage == "adult") & (pn != "nan") & np.array([not bad.search(t) for t in pn])
        type_of = np.where(ok, pn, "")
        n = pd.Series(type_of[ok]).value_counts()
        types = sorted(n.index[n >= MIN_CELLS_PN])
    # X is log2(CPM + 1), as in h5ad_cp10k() of np_expression_vs_atlas.py, whose docstring gives the test.
    full = f["X"][:].astype(np.float64)
    cpm_total = (2.0 ** full - 1).sum(1)
    if np.abs(cpm_total / 1e6 - 1).max() > 0.05:
        sys.exit(f"{arm}: X is not log2(CPM + 1): per-cell totals span {cpm_total.min():.4g}-{cpm_total.max():.4g}")
    keep = np.isin(type_of, types)
    lin = (2.0 ** full[keep] - 1) / 100
    # keep the pooled sum over all genes without carrying every gene: pooled_rows sums lin along axis 1
    return pooled_rows(arm, types, type_of[keep], lin, med_lib[keep] if med_lib is not None else None, cols,
                       med_lib[keep] if med_lib is not None else None)


def arm_optic(d):
    feats = os.path.join(d, "GSE156455_features_main.tsv.gz")
    bcs = os.path.join(d, "GSE156455_barcodes_main.tsv.gz")
    meta_f = os.path.join(d, "GSE156455_metadata_main.tsv.gz")
    mtx = os.path.join(d, "GSE156455_matrix_main.mtx.gz")
    symbols = [line.rstrip("\n").split("\t")[1] for line in gzip.open(feats, "rt")]
    cols = col_index(symbols, "OPTIC")
    barcodes = [line.strip() for line in gzip.open(bcs, "rt")]
    meta = pd.read_csv(meta_f, sep="\t", index_col=0, low_memory=False).reindex(barcodes)
    lut = np.full(len(symbols) + 1, -1, dtype=np.int64)
    names = list(cols)
    for k, g in enumerate(names):
        lut[cols[g] + 1] = k           # mtx rows are 1-indexed
    n_umi = np.zeros(len(barcodes), dtype=np.int64)
    counts = np.zeros((len(barcodes), len(names)), dtype=np.int64)
    reader = pd.read_csv(mtx, sep=" ", header=None, names=["r", "c", "v"], skiprows=2,
                         dtype={"r": np.int32, "c": np.int32, "v": np.int32}, chunksize=CHUNK, engine="c")
    for ch in reader:
        r, c, v = ch.r.to_numpy(), ch.c.to_numpy() - 1, ch.v.to_numpy()
        n_umi += np.bincount(c, weights=v, minlength=len(barcodes)).astype(np.int64)
        k = lut[r]
        hit = k >= 0
        np.add.at(counts, (c[hit], k[hit]), v[hit])
    neuron = meta["class"].astype(str).to_numpy() == "N"
    t = meta["type"].astype(str).to_numpy()
    n_type = pd.Series(t[neuron]).value_counts()
    types = sorted(n_type.index[n_type >= MIN_CELLS_OPTIC])
    rows = []
    for ty in types:
        m = neuron & (t == ty)
        tot = n_umi[m].sum()
        lib = float(np.median(n_umi[m]))
        rows.append(("OPTIC", ty, "__ALL__", 1e4, int(m.sum()), lib))
        for k, g in enumerate(names):
            rows.append(("OPTIC", ty, g, float(counts[m, k].sum() / tot * 1e4), int(m.sum()), lib))
    print(f"OPTIC: {neuron.sum()} neurons, {len(types)} types with >= {MIN_CELLS_OPTIC} cells", flush=True)
    return rows


def arm_mb(path):
    """Aso bulk. Mirrors mb_aso_np_expression.py: transcripts summed per gene symbol per sample, then a
    mean over the type's samples. `__ALL__` is the same mean of the sum over every transcript row (1e6)."""
    import openpyxl
    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).worksheets[0]
    rows = ws.iter_rows(values_only=True)
    header = []
    for row in rows:
        header.append(row)
        if row and str(row[1] or "").strip() == "transcript_id":
            break
    drv, ctype = header[0], header[14]
    sample_type, last = {}, None
    for j in range(11, max(len(drv), len(ctype))):
        c = ctype[j] if j < len(ctype) else None
        if c:
            last = str(c).strip()
        if j < len(drv) and drv[j]:
            sample_type[j] = last
    mapped = {j: float(header[10][j]) for j in sample_type}
    per = {g: dict.fromkeys(sample_type, 0.0) for g in WANT}
    total = dict.fromkeys(sample_type, 0.0)
    total_sym = dict.fromkeys(sample_type, 0.0)
    seen = set()
    for row in rows:
        sym = str(row[4]).strip() if len(row) > 4 and row[4] is not None else None
        for j in sample_type:
            v = row[j] if j < len(row) else None
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            total[j] += v
            if sym:
                total_sym[j] += v
                sym = MB_ALIASES.get(sym, sym)
                if sym in per:
                    per[sym][j] += v
                    seen.add(sym)
    tab = pd.DataFrame({"type": pd.Series(sample_type), "total": pd.Series(total),
                        "total_sym": pd.Series(total_sym), "mapped": pd.Series(mapped)})
    print("MB: per-sample total over all rows: median %.4g, CV %.3f; over symbol rows: median %.4g; "
          "mapped reads median %.4g, CV %.3f; rho(total, mapped) %.3f" % (
              tab.total.median(), tab.total.std() / tab.total.mean(), tab.total_sym.median(),
              tab.mapped.median(), tab.mapped.std() / tab.mapped.mean(),
              tab.total.corr(tab.mapped, method="spearman")), flush=True)
    if set(WANT) - seen:   # a gene the xlsx spells differently must not read as zero expression
        print(f"WARNING MB: not in the atlas, so absent from the output: {sorted(set(WANT) - seen)}", flush=True)
    out = []
    for t, sub in tab.groupby("type"):
        # The denominator is every row (TPM sums to 1e6), not the rows that carry a gene symbol.
        out.append(("MB", t, "__ALL__", float(sub.total.mean()), len(sub), float(sub.mapped.median())))
        for g in sorted(seen):
            out.append(("MB", t, g, float(np.mean([per[g][j] for j in sub.index])), len(sub),
                        float(sub.mapped.median())))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orn"); ap.add_argument("--pn"); ap.add_argument("--optic-dir"); ap.add_argument("--mb")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    if a.orn:
        rows += arm_h5ad(a.orn, "ORN")
    if a.pn:
        rows += arm_h5ad(a.pn, "PN")
    if a.optic_dir:
        rows += arm_optic(a.optic_dir)
    if a.mb:
        rows += arm_mb(a.mb)
    if not rows:
        sys.exit("no arm requested")
    new = pd.DataFrame(rows, columns=["arm", "cell_type", "gene", "pb_cp10k", "n_cells", "median_lib"])
    if os.path.exists(a.out):
        old = pd.read_csv(a.out)
        new = pd.concat([old[~old.arm.isin(new.arm.unique())], new], ignore_index=True)
    new.sort_values(["arm", "cell_type", "gene"]).to_csv(a.out, index=False, float_format="%.6g")
    print("wrote", a.out, len(new), "rows; arms", sorted(new.arm.unique()))


if __name__ == "__main__":
    main()
