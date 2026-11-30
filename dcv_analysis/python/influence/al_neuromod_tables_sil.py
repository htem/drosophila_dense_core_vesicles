"""Rebuild the figure 7 AL review tables under the SILENCING RULE on the 22-modulator pool, for either basis.

  python al_neuromod_tables_sil.py signed     reads handoff/f6_sweeps22_sil.npz           writes data/derived/influence/al_neuromod_<name>_sil.csv
  python al_neuromod_tables_sil.py unsigned   reads handoff/f6_sweeps22_unsigned_sil.npz  writes data/derived/influence/al_neuromod_<name>_unsigned_sil.csv

Schemas match the existing output tables (asserted on every write). Modulator classes go in a separate
data/derived/al_neuromod_modulator_classes{,_unsigned}_sil.csv. Gain level per modulator: signed, the highest level
passing the per-channel stability gate (data/derived/al_neuromod_stability_sil.csv); unsigned, the ladder top.
Unsigned main set is 20, not 22: under silencing the receptor-side forms
(ORN_DM1_rcp, ORN_DM5_rcp) act only inside their own channel's solve, so they are dropped from every
unsigned table (the classes table lists all 22 with `in_main`). Signed tables keep all 22.
Gain statistic (settings/influence_convention.csv `gain_statistic`): 1 - Spearman(|x'|, |x|) over
(readout neuron x channel) pairs, and Spearman of |x| patterns between conditions, the same family as the
time constant (Spearman on latency). The older cosine on sign(x)(log|x| + 24) is dominated by the +24 and
blind to gain changes. Gain profile tables (suffix _logfold) hold mean log|x| over reached pairs,
manipulated minus baseline. Tau profile tables (suffix _tau): mean latency to half-max over REACHED pairs at
tau x3 minus baseline, in base time constants, averaged over a category's channels (pct_base / pct_gain /
pp_shift hold baseline / manipulated / difference). Unreachable pairs record latency 0 and are excluded.
The gain x tau grid is written only where the cache holds one (unsigned).
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import os
import numpy as np, pandas as pd, json, sys
from scipy.stats import spearmanr, linregress, wilcoxon, rankdata
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
from common.dcv_paths import REPO
B = REPO + "/"
OUT = B + "data/derived/"
BASIS = sys.argv[1] if len(sys.argv) > 1 else "unsigned"
assert BASIS in ("signed", "unsigned")
SUF = "_sil" if BASIS == "signed" else "_unsigned_sil"
U  = np.load(B+"handoff/f6_sweeps22_%s.npz" % ("sil" if BASIS == "signed" else "unsigned_sil"), allow_pickle=True)
CH = np.load(B+"handoff/f6_channels62.npz", allow_pickle=True)
assert [str(g) for g in U["GL"]] == [str(c) for c in CH["chan"]]
keep = CH["keep"]
chan = np.array([str(c) for c in CH["chan"]])[keep]
fn   = np.array([str(c) for c in CH["fn"]])[keep]
ccls = np.array([str(c) for c in CH["chan_cls"]])[keep]
MODAL = {"olfactory_receptor_neuron": "olfactory", "hygrosensory_receptor_neuron": "hygrosensory",
         "thermosensory_receptor_neuron": "thermosensory"}
modal = np.array([MODAL[c] for c in ccls])
is_kc = U["is_kc"]; lh, kc = np.flatnonzero(~is_kc), np.flatnonzero(is_kc)
XB, LB = U["XB"][:, keep], U["LB"][:, keep]
assert XB.shape[1] == 61
if BASIS == "unsigned":
    assert (XB >= 0).all()
MODS_ALL = [str(m) for m in U["mods"]]; assert len(MODS_ALL) == 22
RCP = [m for m in MODS_ALL if m.endswith("_rcp")]; assert len(RCP) == 2
DROP_RCP = BASIS == "unsigned"
MODS = [m for m in MODS_ALL if not (DROP_RCP and m in RCP)]
GAINS = [float(g) for g in U["gains"]]; TAUS = [float(t) for t in U["taus"]]
TOP_T = max(TAUS)
# zip against MODS_ALL, the order n_set is stored in (zipping the filtered MODS shifts set sizes)
NSET = {m: int(n) for m, n in zip(MODS_ALL, U["n_set"])}
def top_gain(m):  # highest gain level cached for modulator m
    have = [g for g in GAINS if "amp_%s_%s" % (m, round(g, 4)) in U.files]
    assert have, m
    return max(have)
TOPG = {m: top_gain(m) for m in MODS}
TOP_G = max(TOPG.values())
AMP = {m: U["amp_%s_%s" % (m, round(TOPG[m], 4))][:, keep] for m in MODS}
LAT = {m: U["lat_%s_%s" % (m, round(TOP_T, 4))][:, keep] for m in MODS}
CONDS = ["baseline"] + MODS
pd.DataFrame(dict(modulator=MODS_ALL, modulator_class=[str(c) for c in U["mod_class"]],
                  n_set=[int(n) for n in U["n_set"]],
                  gain_level_used=[top_gain(m) for m in MODS_ALL], basis=BASIS, silenced=True,
                  in_main=[m in MODS for m in MODS_ALL],
                  drop_reason=["" if m in MODS else "receptor-side form: under silencing acts only inside its own channel's solve" for m in MODS_ALL])).to_csv(
    OUT+"al_neuromod_modulator_classes_sil.csv" if BASIS == "signed" else OUT+"al_neuromod_modulator_classes_unsigned_sil.csv", index=False)
print("basis %s: %d modulators in the tables (of 22; dropped %s); gain levels used %s; tau x%.4g"
      % (BASIS, len(MODS), RCP if DROP_RCP else "none", sorted(set(TOPG.values())), TOP_T), flush=True)

def schema(name):  # columns of the existing UNSIGNED output table (the schema reference), or None
    # schema reference = this script's own current output
    f = B + "data/derived/influence/al_neuromod_%s_unsigned_sil.csv" % name
    return list(pd.read_csv(f, nrows=0).columns) if os.path.exists(f) else None
def write(df, name, suffix=SUF):  # write data/derived/al_neuromod_<name><suffix>.csv, asserting the existing schema
    cols = schema(name)
    assert cols is None or list(df.columns) == cols, (name, list(df.columns), cols)
    df.to_csv(OUT+"influence/al_neuromod_%s%s.csv" % (name, suffix), index=False)

def adj(x):
    """sign(x) * max(log|x| + 24, 0); on a non-negative x this is max(log(x) + 24, 0)."""
    with np.errstate(divide="ignore"):
        a = np.log(np.abs(x)) + 24
    a[~np.isfinite(a)] = 0
    return np.sign(x) * np.maximum(a, 0)
def spear(a, b):  # Spearman over pairs finite in both
    a, b = a.ravel(), b.ravel(); ok = np.isfinite(a) & np.isfinite(b)
    return float(spearmanr(a[ok], b[ok]).statistic)
def arr(knob, cond):  # |x| (gain) or latency (tau) field of a condition
    if knob == "gain":
        return np.abs(XB) if cond == "baseline" else np.abs(AMP[cond])
    return LB if cond == "baseline" else LAT[cond]
def lab(c):
    return "unmanipulated" if c == "baseline" else "%s (%d)" % (c, NSET[c])
def nset(c):
    return 0 if c == "baseline" else NSET[c]
ADJ_LABEL = "signed adjusted influence" if BASIS == "signed" else "adjusted influence"
STAT = {"gain": "Spearman, |influence|", "time constant": "Spearman, latency to half max"}
READ = [("lateral horn", lh), ("Kenyon cell", kc)]

# ---- 1. matrices --------------------------------------------------------------------------------
rows = []; SIM = {}
for knob in ["gain", "time constant"]:
    for rl, ix in READ:
        M = np.eye(len(CONDS))
        for i, a in enumerate(CONDS):
            for j, b in enumerate(CONDS):
                if j > i:
                    A, Bv = arr(knob, a)[ix], arr(knob, b)[ix]
                    M[i, j] = M[j, i] = spear(A, Bv)   # both knobs: Spearman (|x| for gain, latency for tau)
        SIM[(knob, rl)] = M
        for i, a in enumerate(CONDS):
            for j, b in enumerate(CONDS):
                rows.append(dict(knob=knob, readout=rl, cond_a=a, cond_b=b, rho=M[i, j],
                                 statistic=STAT[knob], lab_a=lab(a), lab_b=lab(b), n_a=nset(a), n_b=nset(b)))
MAT = pd.DataFrame(rows); write(MAT, "matrices")

# ---- 2. Ward order ------------------------------------------------------------------------------
rows = []
for knob in ["gain", "time constant"]:
    D = 1 - (SIM[(knob, "lateral horn")] + SIM[(knob, "Kenyon cell")]) / 2
    np.fill_diagonal(D, 0)
    order = leaves_list(linkage(squareform(D, checks=False), method="ward"))
    for pos, i in enumerate(order):
        rows.append(dict(knob=knob, cond=CONDS[i], ward_pos=pos, n_set=nset(CONDS[i])))
write(pd.DataFrame(rows), "ward_order")

# ---- 3-5. impact, rankslope, pathway fits -------------------------------------------------------
rows = []
for knob in ["gain", "time constant"]:
    for m in MODS:
        i = CONDS.index(m)
        k_ = 1 - SIM[(knob, "Kenyon cell")][i, 0]; l_ = 1 - SIM[(knob, "lateral horn")][i, 0]
        rows.append(dict(knob=knob, modulator=m, n_set=NSET[m], kc=k_, lhon=l_, kc_over_lhon=k_/l_))
IMP = pd.DataFrame(rows); write(IMP, "lhon_vs_kc_impact")
rows = []
for knob in ["gain", "time constant"]:
    s = IMP[IMP.knob == knob].copy(); s["pooled"] = (s.kc + s.lhon) / 2
    s["rank"] = rankdata(-s.pooled).astype(int)
    for _, r in s.iterrows():
        rows.append(dict(modulator=r.modulator, n_set=r.n_set, axis=knob, rank=int(r["rank"]), value=r.pooled))
write(pd.DataFrame(rows), "rankslope")
rows = []
for knob in ["gain", "time constant"]:
    s = IMP[IMP.knob == knob]; lr = linregress(s.lhon, s.kc)
    rows.append(dict(knob=knob, slope=lr.slope, intercept=lr.intercept, r2=lr.rvalue**2, n=len(s)))
write(pd.DataFrame(rows), "pathway_fits")

# ---- departure_by_modulator (sole writer since the R copy, f7al_write_departure_table, was deleted 2026-10-27) ----
b = MAT[(MAT.cond_b == "baseline") & (MAT.cond_a != "baseline")]
D = pd.DataFrame(dict(modulator=b.cond_a.values, n_set=b.n_a.values, knob=b.knob.values, metric=b.statistic.values,
                      readout=b.readout.values, similarity=b.rho.values, departure=1 - b.rho.values))
D = D.sort_values(["knob", "modulator", "readout"]).reset_index(drop=True)
key = D.knob + " " + D.modulator
dk = dict(zip(key[D.readout == "Kenyon cell"], D.departure[D.readout == "Kenyon cell"]))
dl = dict(zip(key[D.readout == "lateral horn"], D.departure[D.readout == "lateral horn"]))
D["kenyon_minus_lateral_horn"] = [dk[k] - dl[k] for k in key]
D["more_disrupted"] = np.where(D.kenyon_minus_lateral_horn > 0, "Kenyon cell", "lateral horn")
write(D, "departure_by_modulator")

# ---- 6-8. shares (100% of reached pairs unsigned) and the adjusted-influence variant -----------
reach = np.abs(XB) > 0
def shares(Mx, ix):  # % of each channel's reached readout pairs with x > 0
    sub, rm = Mx[ix], reach[ix]
    num = (sub > 0).sum(0).astype(float); den = rm.sum(0).astype(float)
    return 100*np.divide(num, den, out=np.full(len(num), np.nan), where=den > 0)
def mean_log(Mx, ix):
    """Mean log|x| per channel over the readout's REACHED pairs (no constant; the difference between
    conditions is the mean log-fold)."""
    with np.errstate(divide="ignore"):
        L_ = np.log(np.abs(Mx[ix]))
    return np.nanmean(np.where(reach[ix], L_, np.nan), 0)
CAT_G = {("unlabelled","olfactory"): "unlabelled", ("cooling","hygrosensory"): "cooling (hygro)",
         ("dry","hygrosensory"): "dry (hygro)", ("humid","hygrosensory"): "humid (hygro)",
         ("evaporation","thermosensory"): "evaporation (therm)", ("heating","thermosensory"): "heating (therm)",
         ("cooling","thermosensory"): "cooling (therm)"}
CAT_O = dict(CAT_G); CAT_O.update({("evaporation","thermosensory"): "evaporation (thermo)",
                                   ("heating","thermosensory"): "heating (thermo)",
                                   ("cooling","thermosensory"): "cooling (thermo)"})
def nice(f, mo, table):  # display label from `table`, else the prettified function name
    return table.get((f, mo), f.replace("_volatile", "").replace("_", " "))
grp = {}
for j in range(len(chan)):
    grp.setdefault((fn[j], modal[j]), []).append(j)

def mean_lat(Mx, ix):
    """Mean latency to half-maximum per channel over the readout's REACHED pairs (tau arm)."""
    return np.nanmean(np.where(reach[ix], Mx[ix], np.nan), 0)

def profile_tables(stat, suffix, base=XB, cond=None):  # per-category profile and flavour tables for one statistic
    cond = AMP if cond is None else cond
    gl_rows, od_rows = [], []; PP_LH = {}
    for rl, ix in READ:
        pb = stat(base, ix)
        for m in MODS:
            pg = stat(cond[m], ix); pp = pg - pb
            if rl == "lateral horn":
                PP_LH[m] = pp
            for j in range(len(chan)):
                gl_rows.append(dict(readout=rl, modulator=m, n_set=NSET[m], channel=chan[j], category=fn[j],
                                    modality=modal[j], pct_base=pb[j], pct_gain=pg[j], pp_shift=pp[j],
                                    cat=nice(fn[j], modal[j], CAT_G)))
            for j in range(len(chan)):
                if fn[j] == "unlabelled":
                    continue
                js = grp[(fn[j], modal[j])]
                # one row per CATEGORY, not per channel (panels_al_modulator_flavour.R z-scores by position)
                if js[0] != j:
                    continue
                od_rows.append(dict(readout=rl, modulator=m, n_set=NSET[m], category=fn[j], modality=modal[j],
                                    n_chan=len(js), cat=nice(fn[j], modal[j], CAT_O),
                                    pct_base=pb[js].mean(), pct_gain=pg[js].mean(), pp_shift=pp[js].mean()))
    GLP, ODP = pd.DataFrame(gl_rows), pd.DataFrame(od_rows)
    write(GLP, "glomerulus_profiles", suffix); write(ODP, "odour_profiles", suffix)
    # flavour: z within modulator at the lateral horn (sd ddof=1); zero spread -> z = 0
    Zm = np.array([(PP_LH[m] - PP_LH[m].mean()) / (PP_LH[m].std(ddof=1) or np.nan) for m in MODS])
    Zm = np.nan_to_num(Zm)
    zmean = Zm.mean(0)
    cats = np.array([nice(fn[j], modal[j], CAT_G) for j in range(len(chan))])
    blk = {c: zmean[cats == c].mean() for c in set(cats)}
    order = sorted(range(len(chan)), key=lambda j: (blk[cats[j]], zmean[j]))
    chan_order = {chan[j]: p for p, j in enumerate(order)}
    rows = []
    for i, m in enumerate(MODS):
        for j in range(len(chan)):
            rows.append(dict(channel=chan[j], modulator=m, z=Zm[i, j], cat=cats[j], modality=modal[j],
                             chan_order=chan_order[chan[j]], mod_mean=PP_LH[m].mean()))
    FL = pd.DataFrame(rows); write(FL, "glomerulus_flavour", suffix)
    return GLP, ODP, FL

GLP, ODP, FL = profile_tables(shares, SUF)
print("share tables: pp_shift max |.| = %.3g (expected 0: every reached pair is excited unsigned)"
      % np.nanmax(np.abs(ODP.pp_shift)), flush=True)
GLP2, ODP2, FL2 = profile_tables(mean_log, SUF+"_logfold")
print("log-fold flavour variant (gain x%.4g, reached pairs): lLN2P_b lateral-horn mean log-fold %+.3f; range over modulators %+.3f..%+.3f"
      % (TOP_G, ODP2[(ODP2.modulator == "lLN2P_b") & (ODP2.readout == "lateral horn")].pp_shift.mean(),
         ODP2[ODP2.readout == "lateral horn"].groupby("modulator").pp_shift.mean().min(),
         ODP2[ODP2.readout == "lateral horn"].groupby("modulator").pp_shift.mean().max()), flush=True)
GLP3, ODP3, FL3 = profile_tables(mean_lat, SUF+"_tau", base=LB, cond=LAT)
print("tau flavour variant (tau x%.3g, reached pairs): lLN2P_b lateral-horn mean latency shift %+.3f tau; range over modulators %+.3f..%+.3f"
      % (TOP_T, ODP3[(ODP3.modulator == "lLN2P_b") & (ODP3.readout == "lateral horn")].pp_shift.mean(),
         ODP3[ODP3.readout == "lateral horn"].groupby("modulator").pp_shift.mean().min(),
         ODP3[ODP3.readout == "lateral horn"].groupby("modulator").pp_shift.mean().max()), flush=True)

# ---- 9. exemplar ladders -------------------------------------------------------------------------
EX = "lLN2P_b"
rows = []
for rl, ix in READ:
    for knob, levels, base, get, meas in [
            ("gain", GAINS, adj(XB), lambda g: adj(U["amp_%s_%s" % (EX, round(g, 4))][:, keep]), ADJ_LABEL),
            ("time constant", TAUS, LB, lambda t: U["lat_%s_%s" % (EX, round(t, 4))][:, keep], "latency to half max")]:
        for lv in levels:
            Xm = get(lv)
            for j in range(len(chan)):
                if fn[j] == "unlabelled":
                    continue
                js = grp[(fn[j], modal[j])]
                v, bse = np.nanmean(Xm[ix][:, js]) - np.nanmean(base[ix][:, js]), np.nanmean(base[ix][:, js])
                rows.append(dict(readout=rl, knob=knob, level=round(lv, 4), category=fn[j], modality=modal[j],
                                 cat_nice=nice(fn[j], modal[j], CAT_O), value=v, baseline=bse, measure=meas))
EL = pd.DataFrame(rows)
# Category order for panel (d): by the Kenyon-cell effect of the PRIMARY knob (gain on the signed basis,
# the time constant on the unsigned basis), mean over the four levels, i.e. the ladder's net asymmetry.
ORDER_KNOB = "time constant" if BASIS == "unsigned" else "gain"
kcg = EL[(EL.readout == "Kenyon cell") & (EL.knob == ORDER_KNOB)].drop_duplicates(["cat_nice", "level"]).groupby("cat_nice").value.mean()
co = {c: int(r) - 1 for c, r in kcg.rank().items()}
EL["cat_order"] = EL.cat_nice.map(co)
write(EL, "exemplar_ladders")

if any(k.startswith('grid_') for k in U.files):
    # ---- 10. gain x tau grid -------------------------------------------------------------------------
    patched = {(round(float(g), 4), round(float(t), 4)): bool(p) for g, t, p in U["grid_patched"]}
    rows = []
    for g in GAINS + [1.0]:
        for t in TAUS + [1.0]:
            G = U["grid_%s_%s" % (round(g, 4), round(t, 4))][:, keep]
            for rl, ix in READ:
                nn = int(np.isnan(G[ix]).sum()); p = patched[(round(g, 4), round(t, 4))]
                rows.append(dict(gain=round(g, 4), tau=round(t, 4), readout=rl, rho=spear(G[ix], LB[ix]), n_nan=nn,
                                 pct_nan=100*nn/G[ix].size, tmax_tau=400.0 if p else 150.0, patched=p, quantity="latency"))
    write(pd.DataFrame(rows), "gain_tau_grid")


# ---- counts --------------------------------------------------------------------------------------
def counts(imp):
    out = {}
    for knob, side in [("gain", "kc"), ("time constant", "lhon")]:
        s = imp[imp.knob == knob]; diff = s.kc.values - s.lhon.values
        n_more = int((diff > 0).sum()) if side == "kc" else int((diff < 0).sum())
        out[knob] = dict(n=len(s), count=n_more, p_wilcoxon=float(wilcoxon(s.kc, s.lhon).pvalue),
                         median_ratio=float(np.median(s.kc_over_lhon)),
                         exceptions=s.modulator[(diff <= 0) if side == "kc" else (diff >= 0)].tolist())
    return out
print("counts on %d (%s, silenced):" % (len(MODS), BASIS), json.dumps(counts(IMP), indent=1))
print("wrote the %s tables to data/derived/" % SUF)
