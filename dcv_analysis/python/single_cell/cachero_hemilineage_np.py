#!/usr/bin/env python3
"""Cachero et al. 2026 VNC transcriptome -> per-hemilineage neuropeptide expression.

Stream the neuropeptide-gene rows + hemilineage/maturation cell annotations from the (HDF5) loom and
aggregate mean expression + fraction-expressing per predicted hemilineage, for MATURE neurons. Writes a
tidy per-(hemilineage, peptide) table that the R side joins to BANC per-hemilineage DCV density.

  <venv>/python python/single_cell/cachero_hemilineage_np.py
Reads:  <cachero_root>/VNC.neurons.loom
Writes: <cachero_root>/cachero_hemilineage_np_expression.csv   (hemilineage, mean_expr, frac_expr, n_cells, peptide_gene, z_expr)
        <cachero_root>/cachero_hemilineage_np_summary.csv      (hemilineage, n_mature, total_norm_expr, max_frac_expr,
                                                                n_np_expressed, n_np_specific)
"""
import h5py, numpy as np, pandas as pd, re, sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)

# Resolve the external Cachero atlas root exactly as R's dcv_ext("cachero_et_al_2026") does
# (DCV_CACHERO env var, then data/private/paths.csv, then data/single_cell/cachero_et_al_2026), so input and
# output live where the consumers read.
def _cachero(fname=""):
    import csv as _csv
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    repo = os.path.dirname(here)
    p = os.path.join(repo, "data", "private", "paths.csv")
    roots = {}
    if os.path.exists(p):
        for r in _csv.DictReader(open(p)):
            roots[r["key"]] = r["path"]
    root = (os.environ.get("DCV_CACHERO") or roots.get("cachero_root") or roots.get("cachero")
            or os.path.join(repo, "data", "single_cell", "cachero_et_al_2026"))
    return os.path.join(root, fname) if fname else root


LOOM = _cachero("VNC.neurons.loom")
# Neuropeptide gene symbols (FlyBase) for the ground-truth peptides; aliases tried in order.
# Orcokinin has no "Orco" alias (that is the odorant co-receptor); SIFa is kept distinct from sNPF.
NP_GENES = {
    "amn": ["amn"], "arc1": ["Arc1"], "asta": ["AstA"], "astc": ["AstC", "AstC-ORF"], "burs": ["burs", "Burs"],
    "capa": ["Capa", "capa"], "ccap": ["Ccap", "CCAP"], "ccha1": ["CCHa1"], "cnma": ["CNMa"], "crz": ["Crz"],
    "dh31": ["Dh31"], "dh44": ["Dh44"], "dsk": ["Dsk"], "eh": ["Eh"], "fmrfa": ["Fmrf", "FMRFa", "FMRFamide"],
    "hug": ["hug", "Hug"], "ilp2": ["Ilp2"], "ilp3": ["Ilp3"], "ilp5": ["Ilp5"], "itp": ["Itp", "ITP"],
    "lk": ["Lk", "Lk-1"], "mip": ["Mip"], "ms": ["Ms", "Ms-1"], "natalisin": ["Nat", "Natalisin"],
    "npf": ["npf", "Npf"], "nplp1": ["Nplp1"], "orcokinin": ["Orcokinin"], "pdf": ["Pdf"],
    "proc": ["Proc"], "sifa": ["SIFa", "SIFamide"], "snpf": ["sNPF"], "spab": ["SP", "spab"],
    "tk": ["Tk", "Tk-1"], "trissin": ["Trissin"],
}


def decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])


def main():
    f = h5py.File(LOOM, "r")
    ra, ca = f["row_attrs"], f["col_attrs"]
    gkey = next((k for k in ra.keys() if k.lower() in ("gene", "genes", "var_names", "name", "symbol", "accession")), None)
    if gkey is None: sys.exit(f"no gene-name row_attr in {list(ra.keys())}")
    genes = decode(ra[gkey])
    def pick(keys, cands):
        return next((k for k in keys if any(c in k.lower() for c in cands)), None)
    hkey = pick(ca.keys(), ["hemilineage"]); mkey = pick(ca.keys(), ["maturation", "mature", "precursorstype", "precursor"])
    ukey = pick(ca.keys(), ["numi", "n_umi", "total_counts"])
    print(f"gene key '{gkey}' ({len(genes)} genes); hemilineage '{hkey}'; maturation '{mkey}'; nUMI '{ukey}'", flush=True)
    hemi = decode(ca[hkey]) if hkey else np.array(["NA"] * f["matrix"].shape[1])
    matur = decode(ca[mkey]) if mkey else np.array(["mature"] * f["matrix"].shape[1])
    nUMI = np.asarray(ca[ukey][:], float) if ukey else None

    mat_mask = np.array([bool(re.search("mature|neuron", m, re.I)) and not re.search("immature|precursor|gmc|neuroblast", m, re.I) for m in matur])
    if mat_mask.sum() < 500: mat_mask = np.ones(len(matur), bool)
    print(f"mature cells: {mat_mask.sum()} / {len(matur)}", flush=True)
    h = hemi[mat_mask]
    # library-size factor for CP10K normalisation (matrix is RAW UMI counts, so normalise per cell)
    if nUMI is None:
        sys.exit("no nUMI col_attr for normalisation")
    lib = nUMI[mat_mask]; lib[lib <= 0] = np.nan

    # The project gene-symbol rule (resolve_gene_symbols, ASB 2026-11-04): exact over each peptide's
    # aliases first (the atlas has case-distinct duplicates, a real `Phm` and an all-zero `phm`), then
    # a case-insensitive match only if it is unique. Missing and ambiguous peptides are named.
    first = {pep: al[0] for pep, al in NP_GENES.items()}
    res = resolve_gene_symbols(list(first.values()), genes,
                               aliases={al[0]: al[1:] for al in NP_GENES.values()},
                               context="Cachero VNC loom")
    rows, missing = [], []
    for pep in NP_GENES:
        idx = res.index.get(first[pep])
        if idx is None:
            missing.append(pep); continue
        raw = f["matrix"][idx, :][mat_mask]                       # raw UMI for this peptide
        norm = np.log1p(raw / lib * 1e4)                          # log1p CP10K (standard scRNA normalisation)
        df = pd.DataFrame({"hemilineage": h, "raw": raw, "norm": norm})
        g = df.groupby("hemilineage").agg(
            mean_expr=("norm", "mean"),                           # log-normalised mean expression
            frac_expr=("raw", lambda v: float((v > 0).mean())),  # fraction of cells expressing (scale-free)
            n_cells=("raw", "size")).reset_index()
        g["peptide_gene"] = pep
        rows.append(g)
        print(f"  {pep} -> {genes[idx]} (row {idx})", flush=True)
    if missing:
        print(f"WARNING: no gene row for {missing} -- these peptides are absent from the panel", flush=True)
    out = pd.concat(rows, ignore_index=True)
    out = out[~out.hemilineage.isin(["NA", "nan", "", "Unclassified"])]
    # per-peptide z-score of mean_expr across hemilineages -> which hemilineage is SPECIFICALLY enriched
    out["z_expr"] = out.groupby("peptide_gene")["mean_expr"].transform(lambda v: (v - v.mean()) / (v.std(ddof=0) + 1e-9))
    out.to_csv(_cachero("cachero_hemilineage_np_expression.csv"), index=False)

    # Per-hemilineage summary: summed mean expression over peptides, the highest single-peptide
    # detection fraction, # peptides detected in > 20% of cells, and # peptides with z > 1.
    summ = out.groupby("hemilineage").agg(
        n_mature=("n_cells", "max"),
        total_norm_expr=("mean_expr", "sum"),
        max_frac_expr=("frac_expr", "max"),
        n_np_expressed=("frac_expr", lambda v: int((v > 0.2).sum())),
        n_np_specific=("z_expr", lambda v: int((v > 1).sum()))).reset_index()
    summ.to_csv(_cachero("cachero_hemilineage_np_summary.csv"), index=False)
    print(f"\nwrote cachero_hemilineage_np_expression.csv ({len(out)} rows) + _summary.csv ({len(summ)} hemilineages).", flush=True)
    print("top hemilineages by normalised total NP expression:", flush=True)
    print(summ.sort_values("total_norm_expr", ascending=False).head(12).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
