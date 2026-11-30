#!/usr/bin/env python3
"""Do adult motor neurons express neuropeptides and monoamine machinery?  (Cachero VNC atlas)

The connectome shows motor neurons carry a lot of DCV, so the manuscript checks peptide and
monoamine expression in motor vs other neurons in the Cachero et al. 2026 nerve-cord atlas
(the brain half is allen_brain_peptides.R, same output schema).

Motor-neuron call (the manuscript's): rhea > 0 AND futsch > 0 AND twit > 0 (Nguyen et al. 2024).
The atlas is PUPAL (6/24/36/48 h APF), so everything is also reported for 48 h APF alone; quote
the stage rather than call it adult. Motor neurons are sequenced deeper, so quote the
depth-matched (`_ds`) columns.
Gene symbols follow the project rule (resolve_gene_symbols): the atlas spells `Trh`, not the manuscript's `TrH`, and has
all-zero case duplicates, so lookup is exact first and case-insensitive only when unique.

  python3 python/single_cell/motor_neuron_peptides.py [--write] [--out DIR]
Writes (to a compare directory under $TMPDIR by default; to the Cachero root with --write):
        motor_neuron_percell_cachero.csv.gz   (one row per neuron)
        motor_neuron_gene_summary_cachero.csv (per gene, MN vs non-MN; read by numbers.R)
        motor_neuron_summary_cachero.csv      (headline numbers)
"""
import os
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "python"))
from single_cell.build_single_cell_np_tables import resolve_gene_symbols  # noqa: E402  (the project gene-symbol rule)

# Inputs and outputs resolve to the EXTERNAL Cachero root, as R's dcv_ext() does (a repo copy of
# the loom is tried first); the chosen path is printed.
TAG = "cachero"


def _ext_root(key):
    """The external atlas root, resolved the way dcv_ext() does, without R."""
    import csv as _csv
    p = os.path.join("data", "private", "paths.csv")
    roots = {}
    if os.path.exists(p):
        for r in _csv.DictReader(open(p)):
            roots[r["key"]] = r["path"]
    env = os.environ.get("DCV_" + key.upper())
    root = env or roots.get(key + "_root") or roots.get(key)
    if not root:
        raise SystemExit(f"cannot resolve the {key} root; add it to data/private/paths.csv")
    return root


def _resolve_loom():
    repo = "data/single_cell/cachero_et_al_2026/VNC.neurons.loom"
    if os.path.exists(repo):
        return repo
    ext = os.path.join(_ext_root("cachero"), "VNC.neurons.loom")
    if os.path.exists(ext):
        print(f"loom: {ext}  (the repo path {repo} does not exist)")
        return ext
    raise SystemExit(f"VNC.neurons.loom is at neither {repo} nor {ext}")

# Larval motor-neuron markers (Nguyen et al. 2024), used exactly as the manuscript states.
MN_MARKERS = ["rhea", "futsch", "twit"]

# Neuropeptide panel from data/reference/np_gene_panel.csv (ASB, 2026-08-31), both `gene` and atlas
# `alt` spellings. Arc1 is excluded: it is a Gag-like capsid protein, not a neuropeptide.
import csv as _csv
with open("data/reference/np_gene_panel.csv") as _f:
    _np52 = list(_csv.DictReader(_f))
PEPTIDES = sorted({r["gene"] for r in _np52} | {r["alt"] for r in _np52 if r["alt"]})

# Monoamine biosynthesis, as listed in the manuscript. `TrH` there is `Trh` here -- the
# manuscript spelling would silently resolve to nothing.
MONOAMINE = {
    "Trh": "serotonin synthesis (tryptophan hydroxylase; manuscript writes TrH)",
    "Hn": "pterin cofactor synthesis (henna)",
    "Ddc": "dopamine + serotonin synthesis (DOPA decarboxylase)",
    "ple": "dopamine synthesis (tyrosine hydroxylase, pale)",
    "Tbh": "octopamine synthesis (tyramine beta-hydroxylase)",
    "Tdc1": "tyramine synthesis (peripheral)",
    "Tdc2": "tyramine synthesis (neuronal)",
}
PACKAGING = {
    "Vmat": "vesicular monoamine transporter",
    # Fast-transmitter genes (present in the loom), classed as packaging as in the
    # brain arm. The pathway calls below name their genes explicitly, so are unaffected.
    "VGlut": "vesicular glutamate transporter",
    "VAChT": "vesicular acetylcholine transporter",
    "Gad1": "GABA synthesis (glutamic acid decarboxylase)",
}

# Pathway-complete calls: a neuron can only make the amine if it has the pathway AND can
# package it. Reporting single genes alone overstates the claim -- Ddc in particular is shared.
PATHWAYS = {
    "dopamine": ["ple", "Ddc"],
    "serotonin": ["Trh", "Ddc"],
    "octopamine": ["Tdc2", "Vmat"],     # NOT Tdc2+Tbh -- see TBH_UNRELIABLE below
}

OPTIONAL = {"Ilp2", "Ilp3", "natalisin", "Orcokinin", "SP", "Trissin", "amn"}

# Sequencing depth: motor neurons are sequenced deeper, and detection rate rises with library
# size (CP10K fixes level, not detection). So every panel gene is binomially downsampled to a
# common depth D before calling detection; cells shallower than D are dropped from the matched set.
DS_DEPTH_Q = 0.10       # target depth = this quantile of nUMI across included cells
RNG = np.random.default_rng(1)

# `Tbh` is not trusted as an octopamine marker here (detected at ambient-like rates; disagrees with
# Tdc2 / Vmat / the amine annotation): reported, but the octopamine call uses Tdc2 + Vmat.
TBH_UNRELIABLE = True


def decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a[:]])


def main(argv=None):
    # Compare by default, write only with --write: the gene summary feeds numbers.R, and the
    # committed copy predates the current peptide panel, so a re-run would move quoted numbers.
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true",
                    help="write into the Cachero root, replacing the committed tables")
    ap.add_argument("--out", default=None,
                    help="directory to write into (default: a compare directory under /tmp, "
                         "or the Cachero root with --write)")
    A = ap.parse_args(argv)
    global OUT
    OUT = A.out or (_ext_root("cachero") if A.write
                    else os.path.join(os.environ.get("TMPDIR", "/tmp"), "cachero_compare"))
    os.makedirs(OUT, exist_ok=True)
    print(("WRITING to " if A.write else "COMPARE run, writing to ") + OUT)

    f = h5py.File(_resolve_loom(), "r")
    genes = decode(f["row_attrs"]["Gene"])
    ca = f["col_attrs"]
    n_cells = f["matrix"].shape[1]

    meta = pd.DataFrame({
        "cell_id": decode(ca["CellID"]),
        "hemilineage": decode(ca["hemilineage"]),
        "stage": decode(ca["Stage"]),
        "maturation": decode(ca["maturation"]),
        "neurotransmitter": decode(ca["neurotransmitter"]),
        "soma_neuromere": decode(ca["soma_neuromere"]),
        "nUMI": np.asarray(ca["nUMI"][:], float),
        "nGene": np.asarray(ca["nGene"][:], float),
    })

    wanted = MN_MARKERS + PEPTIDES + list(MONOAMINE) + list(PACKAGING)
    # The project gene-symbol rule (exact first -- the atlas has case-distinct duplicates, one
    # empty -- then a UNIQUE case-insensitive match); the resolver names rescues and absences.
    res = resolve_gene_symbols(wanted, genes, context="Cachero VNC loom")
    idx = dict(res.index)
    missing = [g for g in dict.fromkeys(wanted) if g not in idx]
    hard = [g for g in missing if g not in OPTIONAL]
    if hard:
        sys.exit(f"FATAL: genes absent from the atlas and not marked optional: {hard}")
    if missing:
        print(f"  absent (optional, dropped): {sorted(missing)}")

    # Two panel spellings can resolve to one loom row, and h5py needs strictly increasing row
    # indices, so collapse duplicates. The canonical (`gene`) spelling wins, because later code
    # addresses columns by canonical name.
    _canon = {r["gene"] for r in _np52} | set(MN_MARKERS) | set(MONOAMINE) | set(PACKAGING)
    order = sorted(idx.items(), key=lambda kv: (kv[1], kv[0] not in _canon, kv[0]))
    seen, dedup, aliases = set(), [], []
    for g, i in order:
        if i in seen:
            aliases.append((g, next(k for k, j in dedup if j == i)))
            continue
        seen.add(i)
        dedup.append((g, i))
    if aliases:
        print("  alias spellings collapsed onto one atlas row (kept name second): "
              + ", ".join(f"{a}->{b}" for a, b in aliases))
    order = dedup
    rows = np.array([i for _, i in order])
    assert np.all(np.diff(rows) > 0), "row indices must be strictly increasing for h5py"
    mat = f["matrix"][rows, :]                    # raw counts, genes x cells
    name_of = [g for g, _ in order]
    expr = pd.DataFrame(mat.T, columns=name_of)   # cells x genes
    f.close()

    # Detection (>0) is what the manuscript's claims rest on.
    depth = meta["nUMI"].to_numpy().astype(float)
    detected = expr > 0

    # ---- depth-matched detection ------------------------------------------------------
    # Binomially thin each cell's panel counts to a common depth D. A count of k in a cell of
    # library size N, read instead at depth D, is Binomial(k, D/N). Cells with N < D cannot be
    # thinned up and are excluded from the matched set.
    D = float(np.nanquantile(depth[depth > 0], DS_DEPTH_Q))
    keep_ds = depth >= D
    p = np.where(keep_ds, D / np.maximum(depth, 1), 0.0)
    counts = expr.to_numpy()
    thinned = RNG.binomial(counts.astype(np.int64), p[:, None])
    detected_ds = pd.DataFrame(thinned > 0, columns=expr.columns)
    detected_ds.loc[~keep_ds, :] = False        # excluded, never counted as a negative
    meta["depth_matched"] = keep_ds
    print(f"  depth-matching to D = {D:,.0f} UMI: {keep_ds.sum():,} of {n_cells:,} cells retained")

    # ---- the motor-neuron call ------------------------------------------------------
    is_mn = np.ones(n_cells, bool)
    for m in MN_MARKERS:
        is_mn &= detected[m].to_numpy()
    meta["is_motor_neuron"] = is_mn
    # Mature neurons only, matching the rest of the Cachero analyses.
    mature = meta["maturation"].str.lower().str.startswith("mature").to_numpy()
    meta["mature"] = mature

    peps = [p for p in PEPTIDES if p in expr.columns]
    meta["n_peptides"] = detected[peps].sum(axis=1).to_numpy()
    meta["any_peptide"] = meta["n_peptides"] > 0
    for g in list(MONOAMINE) + list(PACKAGING):
        meta[f"expr_{g}"] = detected[g].to_numpy()
    for amine, need in PATHWAYS.items():
        ok = np.ones(n_cells, bool)
        for g in need:
            ok &= detected[g].to_numpy()
        meta[f"pathway_{amine}"] = ok
        meta[f"pathway_{amine}_vmat"] = ok & detected["Vmat"].to_numpy()

    # per-cell peptide detail, for the dot plot
    for p in peps:
        meta[f"pep_{p}"] = detected[p].to_numpy()

    meta.to_csv(f"{OUT}/motor_neuron_percell_{TAG}.csv.gz", index=False)
    print(f"wrote motor_neuron_percell_{TAG}.csv.gz  ({len(meta):,} cells)")

    # ---- per-gene summary: MN vs the rest, whole atlas and 48 h APF ------------------
    def frac(mask, gene):
        return float(detected.loc[mask, gene].mean()) if mask.sum() else np.nan

    def frac_ds(mask, gene):
        m = mask & keep_ds
        return float(detected_ds.loc[m, gene].mean()) if m.sum() else np.nan

    recs = []
    for label, sel in [("all_stages", mature), ("48h_APF", mature & (meta["stage"] == "48"))]:
        mn = sel & is_mn
        other = sel & ~is_mn
        for g in peps + list(MONOAMINE) + list(PACKAGING):
            recs.append({
                "subset": label, "gene": g,
                "kind": "peptide" if g in peps else ("packaging" if g in PACKAGING else "monoamine"),
                "n_mn": int(mn.sum()), "n_other": int(other.sum()),
                "n_mn_ds": int((mn & keep_ds).sum()), "n_other_ds": int((other & keep_ds).sum()),
                "frac_mn": frac(mn, g), "frac_other": frac(other, g),
                "frac_mn_ds": frac_ds(mn, g), "frac_other_ds": frac_ds(other, g),
            })
    gs = pd.DataFrame(recs)
    gs["enrichment"] = gs["frac_mn"] / gs["frac_other"].replace(0, np.nan)
    # The number to quote. Raw enrichment is inflated by motor neurons being sequenced deeper.
    gs["enrichment_ds"] = gs["frac_mn_ds"] / gs["frac_other_ds"].replace(0, np.nan)
    gs = gs.sort_values(["subset", "kind", "frac_mn_ds"], ascending=[True, True, False])
    gs.to_csv(f"{OUT}/motor_neuron_gene_summary_{TAG}.csv", index=False)
    print(f"wrote motor_neuron_gene_summary_{TAG}.csv")

    # ---- headline numbers, the ones the manuscript quotes ----------------------------
    out = []
    for label, sel in [("all_stages", mature), ("48h_APF", mature & (meta["stage"] == "48"))]:
        mn = sel & is_mn
        if not mn.sum():
            continue
        sub = gs[(gs.subset == label) & (gs.kind == "peptide")].sort_values("frac_mn_ds", ascending=False)
        top = sub.iloc[0] if len(sub) else None
        # The manuscript's claim is that proctolin is "one of the highest and most broadly
        # expressed" peptides in motor neurons. Two different questions, so report both: the
        # most PREVALENT peptide (highest fraction, which Nplp1 wins simply by being near
        # universal) and the most MOTOR-NEURON-SPECIFIC one (highest depth-matched enrichment).
        enr = sub.dropna(subset=["enrichment_ds"]).sort_values("enrichment_ds", ascending=False)
        most_specific = enr.iloc[0] if len(enr) else None
        out.append({
            "subset": label,
            "n_neurons": int(sel.sum()),
            "n_motor_neurons": int(mn.sum()),
            "frac_motor_neurons": float(mn.sum() / sel.sum()),
            "mn_frac_any_peptide": float(meta.loc[mn, "any_peptide"].mean()),
            "mn_median_n_peptides": float(meta.loc[mn, "n_peptides"].median()),
            "other_frac_any_peptide": float(meta.loc[sel & ~is_mn, "any_peptide"].mean()),
            "top_peptide": None if top is None else top["gene"],
            "top_peptide_frac_mn": None if top is None else float(top["frac_mn_ds"]),
            "most_enriched_peptide": None if most_specific is None else most_specific["gene"],
            "most_enriched_peptide_ds": None if most_specific is None else float(most_specific["enrichment_ds"]),
            "proc_enrichment_ds": float(
                gs[(gs.subset == label) & (gs.gene == "Proc")]["enrichment_ds"].iloc[0]),
            "mn_frac_dopamine_pathway": float(meta.loc[mn, "pathway_dopamine"].mean()),
            "mn_frac_serotonin_pathway": float(meta.loc[mn, "pathway_serotonin"].mean()),
            "mn_frac_octopamine_pathway": float(meta.loc[mn, "pathway_octopamine"].mean()),
            "mn_frac_Vmat": float(meta.loc[mn, "expr_Vmat"].mean()),
            "mn_frac_Proc": float(detected.loc[mn, "Proc"].mean()) if "Proc" in detected else np.nan,
            "median_nUMI_mn": float(meta.loc[mn, "nUMI"].median()),
            "median_nUMI_other": float(meta.loc[sel & ~is_mn, "nUMI"].median()),
        })
    hs = pd.DataFrame(out)
    hs.to_csv(f"{OUT}/motor_neuron_summary_{TAG}.csv", index=False)
    print(f"wrote motor_neuron_summary_{TAG}.csv")
    print(hs.to_string(index=False))

    cols = ["gene", "frac_mn", "frac_other", "enrichment", "frac_mn_ds", "frac_other_ds", "enrichment_ds"]
    print("\nTop peptides in motor neurons (48 h APF, adult-adjacent). Quote the _ds columns:")
    print(gs[(gs.subset == "48h_APF") & (gs.kind == "peptide")].head(12)[cols].to_string(index=False))
    print("\nRanked by depth-matched ENRICHMENT (motor-neuron specificity, not prevalence):")
    print(gs[(gs.subset == "48h_APF") & (gs.kind == "peptide")]
          .sort_values("enrichment_ds", ascending=False).head(8)[cols].to_string(index=False))
    print("\nMonoamine machinery in motor neurons (48 h APF):")
    print(gs[(gs.subset == "48h_APF") & (gs.kind != "peptide")][cols].to_string(index=False))
    if TBH_UNRELIABLE:
        print("\nNB Tbh is reported but NOT used for the octopamine pathway call: it is detected at")
        print("   ambient-like rates in this atlas and disagrees with Tdc2 / Vmat / the amine")
        print("   annotation. The octopamine call uses Tdc2 + Vmat.")


if __name__ == "__main__":
    main(sys.argv[1:])
