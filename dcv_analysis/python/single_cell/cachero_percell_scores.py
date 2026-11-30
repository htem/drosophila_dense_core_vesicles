#!/usr/bin/env python3
"""Cachero VNC atlas -> PER-CELL peptidergic scores + DCV/peptide machinery genes.

Neuropeptide expression is combinatorial (every hemilineage co-expresses several), so the readouts are:
  1. ALL curated peptides together      -> pep_sum (log-norm total), n_pep (count expressed), any_pep
  2. the highest-expressed peptide PER CELL -> pep_max  (not per hemilineage)
  3. the peptide MACHINERY / fate genes  -> dimm (bHLH master regulator of the peptidergic phenotype),
     amon (PC2 convertase), Phm, svr (CPD), 7B2 (PC2 chaperone), Pal1/Pal2, Cadps, IA-2
  4/5. per-CELL values so R can compare DISTRIBUTION SHAPE per hemilineage and propose neuron-to-neuron
     correspondences (rather than only hemilineage medians).

Sequencing depth: CP10K corrects expression LEVEL but not DETECTION RATE (`n_pep`, `frac_any_pep`
rise with library size, which varies by hemilineage). So a depth-matched set (`_ds` columns) is
also written, after binomially downsampling every panel gene to a common library size D (the 10th
percentile of nUMI; cells below D are excluded from it).

Also emitted per cell: nUMI, nGene, Stage (6/24/36/48 h APF) so R can (i) partial out depth and
(ii) test whether the DCV correspondence strengthens towards the adult-adjacent 48 h stage.

Gene lookup is exact-symbol first and fails loudly: the loom has a real `Phm` and an all-zero
`phm`, and FMRFamide is `FMRFa` here, not `Fmrf`.

  <venv>/python python/single_cell/cachero_percell_scores.py
Writes: <cachero_root>/cachero_percell_scores.csv.gz    (one row per mature cell)
        <cachero_root>/cachero_hemilineage_metrics.csv   (per-hemilineage summary)
        <cachero_root>/cachero_hemilineage_metrics_by_stage.csv  (same, split by Stage)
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
OUT = _cachero()
# curated neuropeptides (same panel as cachero_hemilineage_np.py). Symbols as they appear in this atlas.
PEPTIDES = ["amn", "Arc1", "AstA", "AstC", "burs", "Capa", "Ccap", "CCHa1", "CNMa", "Crz", "Dh31",
            "Dh44", "Dsk", "Eh", "FMRFa", "hug", "Ilp2", "Ilp3", "Ilp5", "ITP", "Lk", "Mip", "Ms",
            "natalisin", "NPF", "Nplp1", "Orcokinin", "Pdf", "Proc", "SIFa", "sNPF", "SP", "Tk", "Trissin"]
# DCV / peptide-processing machinery + the peptidergic fate regulator. NB `Phm`, not `phm`.
# Keep new genes at the END: the depth-matching RNG is drawn gene by gene in list order, so
# appending leaves earlier genes' downsampled counts unchanged.
MACHINERY = ["dimm", "amon", "Phm", "svr", "7B2", "Pal1", "Pal2", "Cadps", "IA-2", "CrebA"]
ALIASES = {"FMRFa": ["Fmrf", "FMRFamide"], "natalisin": ["Nat", "Natalisin"], "Phm": []}
# genes legitimately absent from this atlas may be listed here; everything else is a hard error
OPTIONAL = {"Ilp2", "Ilp3", "natalisin", "Orcokinin", "SP", "Trissin", "amn"}
DS_DEPTH_Q = 0.10   # depth-match target = this quantile of nUMI among included cells
RNG = np.random.default_rng(1)


def decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])


def main():
    f = h5py.File(LOOM, "r")
    genes = decode(f["row_attrs"]["Gene"]); ca = f["col_attrs"]
    hemi = decode(ca["hemilineage"]); matur = decode(ca["maturation"])
    stage = decode(ca["Stage"])
    nUMI = np.asarray(ca["nUMI"][:], float); nGene = np.asarray(ca["nGene"][:], float)
    mask = np.array([bool(re.search("mature", m, re.I)) and not re.search("immature", m, re.I) for m in matur])
    print(f"mature cells: {mask.sum()} / {len(matur)}", flush=True)
    lib = nUMI[mask].copy(); lib[lib <= 0] = np.nan

    # depth-match target and the cells that clear it
    D = float(np.nanquantile(lib, DS_DEPTH_Q))
    keep_ds = np.isfinite(lib) & (lib >= D)
    print(f"depth-match target D = {D:.0f} UMI ({DS_DEPTH_Q:.0%} quantile); "
          f"{keep_ds.sum()}/{len(lib)} cells retained for the matched set", flush=True)

    def fetch(names):
        """-> {name: (lognorm CP10K, raw, lognorm depth-matched, depth-matched counts)}, found names."""
        out, found, missing = {}, [], []
        # The project gene-symbol rule (exact incl. ALIASES, then a unique case-insensitive match).
        res = resolve_gene_symbols(names, genes, aliases=ALIASES, context="Cachero VNC loom")
        for n in names:
            i = res.index.get(n)
            if i is None:
                missing.append(n); continue
            raw = f["matrix"][i, :][mask]
            ds = RNG.binomial(raw.astype(np.int64), np.where(keep_ds, D / np.where(lib > 0, lib, np.inf), 0.0))
            out[n] = (np.log1p(raw / lib * 1e4), raw, np.log1p(ds / D * 1e4), ds)
            found.append(n)
        hard = [m for m in missing if m not in OPTIONAL]
        if hard:
            sys.exit(f"gene symbols not found in the atlas: {hard} — fix the panel, do not skip silently")
        if missing:
            print(f"  (absent from atlas, allowed: {missing})", flush=True)
        return out, found

    pep, pep_found = fetch(PEPTIDES)
    mac, mac_found = fetch(MACHINERY)
    print(f"peptides used: {len(pep_found)}/{len(PEPTIDES)}; machinery: {mac_found}", flush=True)

    P = np.vstack([pep[n][0] for n in pep_found])                  # peptides x cells (log-norm)
    Praw = np.vstack([pep[n][1] for n in pep_found])
    Pds = np.vstack([pep[n][2] for n in pep_found])
    Pdsr = np.vstack([pep[n][3] for n in pep_found])
    df = pd.DataFrame({
        "hemilineage": hemi[mask], "Stage": stage[mask],
        "nUMI": nUMI[mask], "nGene": nGene[mask], "depth_ok": keep_ds.astype(int),
        "pep_sum": P.sum(axis=0),                                  # (1) all peptides together
        "pep_max": P.max(axis=0),                                  # (2) highest peptide per CELL
        "pep_top": [pep_found[i] for i in P.argmax(axis=0)],
        "n_pep": (Praw > 0).sum(axis=0),                           # how many peptides this cell expresses
        "any_pep": (Praw > 0).any(axis=0).astype(int),
        # depth-matched counterparts (only meaningful where depth_ok == 1)
        "pep_sum_ds": Pds.sum(axis=0), "pep_max_ds": Pds.max(axis=0),
        "n_pep_ds": (Pdsr > 0).sum(axis=0), "any_pep_ds": (Pdsr > 0).any(axis=0).astype(int),
    })
    for n in mac_found:                                            # (3) machinery / fate genes
        df[n] = mac[n][0]; df[n + "_ds"] = mac[n][2]
    df = df[~df.hemilineage.isin(["NA", "nan", "", "Unclassified"])]
    df.to_csv(f"{OUT}/cachero_percell_scores.csv.gz", index=False)
    print(f"wrote cachero_percell_scores.csv.gz: {len(df)} mature cells", flush=True)

    def skew(v):
        v = np.asarray(v, float); s = v.std()
        return float(((v - v.mean()) ** 3).mean() / s ** 3) if s > 0 else np.nan

    def summarise(d):
        """per-hemilineage summary, incl. DISTRIBUTION SHAPE of the per-cell peptidergic score (4),
        library-depth covariates, and the depth-matched (_ds) metric set."""
        agg = {"n_mature": ("pep_sum", "size"),
               "med_nUMI": ("nUMI", "median"), "mean_nUMI": ("nUMI", "mean"),
               "med_nGene": ("nGene", "median"),
               "frac_any_pep": ("any_pep", "mean"),
               "mean_n_pep": ("n_pep", "mean"),
               "med_pep_sum": ("pep_sum", "median"),
               "mean_pep_sum": ("pep_sum", "mean"),
               "q90_pep_sum": ("pep_sum", lambda v: float(np.quantile(v, 0.90))),
               "cv_pep_sum": ("pep_sum", lambda v: float(v.std() / v.mean()) if v.mean() else np.nan),
               "skew_pep_sum": ("pep_sum", skew),
               "med_pep_max": ("pep_max", "median"),
               "mean_pep_max": ("pep_max", "mean")}
        for n in mac_found:
            agg[f"mean_{n}"] = (n, "mean")
            agg[f"frac_{n}"] = (n, lambda v: float((v > 0).mean()))
        s = d.groupby("hemilineage").agg(**agg).reset_index()
        dd = d[d.depth_ok == 1]
        agg_ds = {"n_mature_ds": ("pep_sum_ds", "size"),
                  "frac_any_pep_ds": ("any_pep_ds", "mean"),
                  "mean_n_pep_ds": ("n_pep_ds", "mean"),
                  "med_pep_sum_ds": ("pep_sum_ds", "median"),
                  "q90_pep_sum_ds": ("pep_sum_ds", lambda v: float(np.quantile(v, 0.90))),
                  "cv_pep_sum_ds": ("pep_sum_ds", lambda v: float(v.std() / v.mean()) if v.mean() else np.nan),
                  "skew_pep_sum_ds": ("pep_sum_ds", skew),
                  "mean_pep_max_ds": ("pep_max_ds", "mean")}
        for n in mac_found:
            agg_ds[f"mean_{n}_ds"] = (n + "_ds", "mean")
        return s.merge(dd.groupby("hemilineage").agg(**agg_ds).reset_index(), on="hemilineage", how="left")

    summ = summarise(df)
    summ.to_csv(f"{OUT}/cachero_hemilineage_metrics.csv", index=False)
    print(f"wrote cachero_hemilineage_metrics.csv: {len(summ)} hemilineages, {summ.shape[1]} metrics", flush=True)

    # (g) PUPAL vs ADULT: same summary split by developmental stage, so R can ask whether the
    # correspondence with the adult connectome strengthens towards 48 h APF.
    bys = pd.concat([summarise(d).assign(Stage=st) for st, d in df.groupby("Stage")], ignore_index=True)
    bys.to_csv(f"{OUT}/cachero_hemilineage_metrics_by_stage.csv", index=False)
    print(f"wrote cachero_hemilineage_metrics_by_stage.csv: {len(bys)} hemilineage x stage rows", flush=True)
    print(summ.sort_values("frac_any_pep", ascending=False)
          [["hemilineage", "n_mature", "med_nUMI", "frac_any_pep", "frac_any_pep_ds",
            "med_pep_sum", "med_pep_sum_ds", "mean_dimm", "mean_Phm"]]
          .head(10).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
