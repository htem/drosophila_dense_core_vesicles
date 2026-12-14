"""Why do descending neurons crowd the labels of Figure 7h (f7sd_distribution)?

Figure 7h ranks every stable DCV-rich BANC cell type by the share of central-brain sensory drive its
partners' gain change moves between sensory body parts. Six of the ten known-peptide types it labels
are descending neurons (DNs). This script asks what, besides partner number, puts them there:

  1. SAMPLING: how many of the screen's known-peptide types are DNs, against the DN share of the screen.
  2. PARTNER NUMBER: DN partners against other types (the screen's n_part, >= 3 synapses).
  3. PER-PARTNER EFFECT: log10(drive reallocated) ~ log10(partners) + is_DN, and the same with the
     fraction of a type's partners that are ascending neurons (they carry body sensory drive to the
     brain), to see how much of the DN excess that fraction absorbs.
  4. DIRECTION: the sign of the antenna's share change (olf_pp) for DNs ranked in the top 300.

Reads data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv (python/influence/neuromod_screen_banc_sil.py),
data/derived/influence/neuromod_screen_known_peptide_types_banc.csv, and the BANC edgelist and annotation cache that
the screen itself reads (python/influence/neuromod_function_shifts_banc.py: EDGES, ANN; edges >= 3 synapses). Super
class of a pooled cell type is the mode over its neurons. Writes data/derived/neuromod_screen_descending_check.txt.
"""
import os, sys
import numpy as np, pandas as pd
import pyarrow.feather as ft
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

B = REPO + "/"
SCREEN = B + "data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv"
KNOWN = B + "data/derived/influence/neuromod_screen_known_peptide_types_banc.csv"
EDGES = B + "data/banc/banc_888_edgelist_simple_v3.feather"
ANN = B + "data/banc/banc_888_annotations_cache.feather"
OUT = B + "data/derived/neuromod_screen_descending_check.txt"
pool_ct = lambda s: s.fillna("nan").astype(str).str.replace(r"_[a-z]$", "", regex=True)

# the screen, as the panel draws it: stable types, y = half the summed |share change| (percentage points)
d = pd.read_csv(SCREEN)
d = d[d.status == "ok"].copy()
d["realloc"] = d.sum_abs_pp / 2
d = d.sort_values("realloc", ascending=False)
d["rank"] = np.arange(1, len(d) + 1)

a = ft.read_feather(ANN).dropna(subset=["root_id"]).drop_duplicates("root_id")
a["fid"] = a.root_id.astype(str)
a["ct"] = pool_ct(a.cell_type)
type_sc = a.groupby("ct").super_class.agg(lambda s: s.mode().iat[0] if s.notna().any() else "NA")
d["super_class"] = d.cell_type.map(type_sc).fillna("NA")
d["is_dn"] = (d.super_class == "descending").astype(int)
kp = pd.read_csv(KNOWN)
d["peptides"] = d.cell_type.map(dict(zip(kp.cell_type, kp.peptides)))

# partner composition: direct postsynaptic partners at >= 3 synapses, excluding the type's own neurons
el = ft.read_feather(pinned_input(EDGES), columns=["pre", "post", "count"])
el = el[el["count"] >= 3]
ct_of = dict(zip(a.fid, a.ct))
sc_of = dict(zip(a.fid, a.super_class.astype(str)))
el = pd.DataFrame({"pre_ct": el.pre.astype(str).map(ct_of), "post": el.post.astype(str)})
el = el[el.pre_ct.isin(set(d.cell_type)) & (el.post.map(ct_of) != el.pre_ct)].drop_duplicates()
el["post_sc"] = el.post.map(sc_of)
comp = el.groupby("pre_ct").post_sc.agg(lambda s: (s == "ascending").mean()).rename("asc_frac")
d = d.join(comp, on="cell_type")
if d.asc_frac.isna().any():
    print(f"WARNING: {d.asc_frac.isna().sum()} screen types have no partner row here; asc_frac set to 0 for them")
    d["asc_frac"] = d.asc_frac.fillna(0)
d["lp"] = np.log10(d.n_part)
d["ly"] = np.log10(d.realloc.clip(lower=1e-4))   # the panel's floor

L = []
n, n_dn = len(d), int(d.is_dn.sum())
L.append(f"Figure 7h (f7sd_distribution): {n} stable DCV-rich BANC cell types, {n_dn} of them descending ({100*n_dn/n:.1f}%).")
k = d[d.peptides.notna()]
L.append(f"1. SAMPLING. Known-peptide (protein-level) types in the screen: {len(k)}, of which {int(k.is_dn.sum())} are DNs "
         f"({100*k.is_dn.mean():.0f}%). Labelled on the panel (known peptide, rank <= 300): "
         f"{int(((k['rank'] <= 300) & (k.is_dn == 1)).sum())} DNs of {int((k['rank'] <= 300).sum())}.")
odds, p = fisher_exact(pd.crosstab(d.is_dn, d.peptides.notna()).values)
L.append(f"   DN vs other, share with a known peptide: Fisher OR {odds:.1f}, p = {p:.1e}.")
L.append(f"   Median rank of known-peptide types: DNs {k.loc[k.is_dn == 1, 'rank'].median():.0f}, others {k.loc[k.is_dn == 0, 'rank'].median():.0f}.")
for N in (100, 200, 300):
    t = d.head(N); kk = int(t.is_dn.sum())
    o, pp = fisher_exact([[kk, N - kk], [n_dn - kk, n - N - (n_dn - kk)]])
    L.append(f"   top {N}: {kk} DNs (expected {N*n_dn/n:.1f}); Fisher OR {o:.1f}, p = {pp:.1e}")
mw = mannwhitneyu(d.n_part[d.is_dn == 1], d.n_part[d.is_dn == 0])
L.append(f"2. PARTNER NUMBER. Median partners: DNs {d.n_part[d.is_dn == 1].median():.0f}, others "
         f"{d.n_part[d.is_dn == 0].median():.0f} (Mann-Whitney p = {mw.pvalue:.1e}).")
m0 = smf.ols("ly ~ lp", d).fit()
m1 = smf.ols("ly ~ lp + is_dn", d).fit()
m2 = smf.ols("ly ~ lp + asc_frac + is_dn", d).fit()
L.append(f"3. PER-PARTNER EFFECT. log10 partners alone: R2 = {m0.rsquared:.3f}.")
L.append(f"   + is_DN: DN coefficient {m1.params.is_dn:+.3f} log10 = {10**m1.params.is_dn:.2f}-fold at equal partner number, "
         f"p = {m1.pvalues.is_dn:.1e}.")
L.append(f"   Median partner fraction that is ascending: DNs {d.asc_frac[d.is_dn == 1].median():.3f}, "
         f"others {d.asc_frac[d.is_dn == 0].median():.3f}.")
L.append(f"   + asc_frac: asc coefficient {m2.params.asc_frac:+.2f} (p = {m2.pvalues.asc_frac:.1e}); DN coefficient "
         f"falls to {m2.params.is_dn:+.3f} ({10**m2.params.is_dn:.2f}-fold, p = {m2.pvalues.is_dn:.1e}), i.e. ascending "
         f"partners absorb {100*(1 - m2.params.is_dn/m1.params.is_dn):.0f}% of the DN excess.")
t = d[(d.is_dn == 1) & (d["rank"] <= 300)]
L.append(f"4. DIRECTION. DNs ranked <= 300: {len(t)}; antenna share lowered by {int((t.olf_pp < 0).sum())}, raised by "
         f"{int((t.olf_pp > 0).sum())} ({', '.join(t.loc[t.olf_pp > 0, 'cell_type'])}).")
L.append("   DNs ranked <= 300: " + "; ".join(f"{r.rank} {r.cell_type} ({r.n_part} partners, asc {r.asc_frac:.2f}"
                                               + (f", {r.peptides}" if isinstance(r.peptides, str) else "") + ")"
                                               for r in t.itertuples()))
txt = "\n".join(L) + "\n"
print(txt)
open(OUT, "w").write(txt)
