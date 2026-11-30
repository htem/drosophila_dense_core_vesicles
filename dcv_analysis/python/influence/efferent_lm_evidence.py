#!/usr/bin/env python3
"""Light-microscopy evidence table separating KNOWN motor from KNOWN visceral/circulatory (neuroendocrine)
efferent cell types in BANC.

The manuscript's endocrine-vs-motor DCV claim is only worth testing on cells whose identity does not come
from the connectome being measured. So the split uses the per-page `citation_keys` frontmatter of the
cell-type knowledge vault (drosophila_cell_functions), keeping light microscopy / IHC / driver-line papers
and the FANC flagship papers, and discounting every EM-connectome citation (ASB's rule). The vault's
annotations.tsv functional layer is NOT usable: every row cites this paper's own BANC curation.
What is independent: WHETHER a type has non-connectome evidence (from published citations). What is only
partly independent: WHICH WAY it points (motor vs endocrine), read from the vault page's own
`parent_terms` / `peripheral_target_type` / `cell_function`, filled in by the same curator as BANC. So the
printed confusion table is a consistency check, where a DISAGREEMENT is the informative outcome.
`evidence_class == lm_motor` means "a motor neuron whose identity is attested by light microscopy or a FANC
flagship paper", not "light microscopy proved it is motor rather than endocrine".
Output: data/derived/influence/efferent_lm_evidence.csv
  cell_type, banc_class, n_neurons, citation_keys, retained_keys, discounted_keys, evidence_class, basis
"""

import os
import re
import sys
import glob
import csv
import unicodedata
import collections

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import dcv_path  # noqa: E402
VAULT = os.path.join(dcv_path("cell_functions_root"), "vault", "cell_type")
FEATHER = os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather")
OUT_CSV = os.path.join(REPO, "data", "derived", "influence", "efferent_lm_evidence.csv")

# BANC super_class values that make a neuron an efferent (ascending_visceral_circulatory is folded
# into visceral_circulatory project-wide).
EFFERENT_SUPERCLASSES = {"motor", "visceral_circulatory", "ascending_visceral_circulatory"}


# ---------------------------------------------------------------------------
# citation triage
# ---------------------------------------------------------------------------
# DISCOUNTED: EM connectome studies, incl. dataset and companion annotation papers (ASB's rule): a type
# "known" only from a connectome paper is not independent evidence for a claim tested on a connectome.
DISCOUNT_KEYS = {
    "bates_et_al_2026",        # BANC flagship (this paper's own dataset)
    "bates_et_al_2025",        # BANC preprint
    "takemura_et_al_2024",     # MANC
    "schlegel_et_al_2024",     # FAFB/FlyWire annotation
    "schlegel_et_al_2016",     # FAFB EM
    "cheong_et_al_2024",       # MANC / FAFB descending+efferent annotation
    "marin_et_al_2024",        # FAFB/FlyWire
    "scheffer_et_al_2020",     # hemibrain
    "dorkenwald_et_al_2024",   # FlyWire flagship
    "sturner_et_al_2025",      # FAFB (Stuerner); unicode spelling normalised below
    "stuerner_et_al_2025",     # same paper, alternate transliteration
    "nern_et_al_2024",         # maleCNS / optic lobe EM
    "mckim_et_al_2024",        # maleCNS EM
    "miroschnikow_et_al_2018", # larval EM connectome
    "huckesfeld_et_al_2021",   # larval EM connectome (also spelled hueckesfeld/hückesfeld)
    # Ehrhardt: a MANC companion paper typing VNC efferents from the EM volume, so DISCOUNTED despite its
    # driver-line work. Both years appear in the vault.
    "ehrhardt_et_al_2023",
    "ehrhardt_et_al_2025",
}

# RETAINED: FANC flagship papers (ASB's carve-out): they establish motor-neuron identity by matching EM
# morphology to named muscles and light-level driver lines.
RETAIN_FANC = {
    "azevedo_et_al_2024",
    "phelps_et_al_2021",
    "gorko_et_al_2024",
}

# RETAINED: pure light microscopy / immunohistochemistry / genetic driver-line studies.
RETAIN_LM = {
    "monastirioti_et_al_1995",
    "mckellar_et_al_2020",
    "schwarz_et_al_2017",
    "luan_et_al_2006",
    "cao_et_al_2001",
    "deng_et_al_2019",
    "zandawala_et_al_2021",
    "nassel_et_al_2020",       # also spelled nässel
    "lacin_et_al_2019",
    "lacin_truman_2016",
    "reinhard_et_al_2023",
    "croset_et_al_2018",
    "siegmund_et_al_2001",
    "broughton_et_al_2005",
    "mattaliano_et_al_2007",
    # Cury & Axel 2023 (Nat Neurosci): CMU identified by driver lines, VGlut immunostaining of its
    # uterine terminals, optogenetics and calcium imaging -- light level, no EM (ASB, 2026-10-12).
    "cury_et_al_2023",
}
RETAIN_KEYS = RETAIN_FANC | RETAIN_LM


def norm_key(key):
    """Normalise a citation key for case- and unicode-insensitive matching (NFKD, combining marks
    stripped), so 'stürner'/'sturner', 'hückesfeld'/'huckesfeld', 'nässel'/'nassel' match."""
    k = unicodedata.normalize("NFKD", str(key).strip().lower())
    k = "".join(ch for ch in k if not unicodedata.combining(ch))
    k = k.replace("ue", "u") if k.startswith("hueckesfeld") else k
    return k


NORM_DISCOUNT = {norm_key(k) for k in DISCOUNT_KEYS}
NORM_RETAIN = {norm_key(k) for k in RETAIN_KEYS}


def triage_keys(keys):
    """Split citation keys into (retained, discounted, unknown).

    Unknown keys (in neither list) are returned so the caller prints them, and are then counted as
    DISCOUNTED: wrongly retaining a connectome paper would put a circular type into the validation set,
    wrongly discounting one only costs a type.
    """
    retained, discounted, unknown = [], [], []
    for k in keys:
        nk = norm_key(k)
        if nk in NORM_RETAIN:
            retained.append(k)
        elif nk in NORM_DISCOUNT:
            discounted.append(k)
        else:
            unknown.append(k)
            discounted.append(k)
    return retained, discounted, unknown


# ---------------------------------------------------------------------------
# vault frontmatter parsing
# ---------------------------------------------------------------------------
def parse_frontmatter(path):
    """Return the YAML frontmatter block of a vault page as a dict of raw strings (a small regex parser:
    the frontmatter is machine-written and flat)."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    m = re.match(r"^---\n(.*?)\n---", text, re.S)
    if not m:
        return None
    out = {}
    for line in m.group(1).split("\n"):
        kv = re.match(r"^([a-z_]+):\s*(.*)$", line)
        if kv:
            out[kv.group(1)] = kv.group(2).strip()
    return out


def yaml_list(raw):
    """Parse a frontmatter value that may be a ["a", "b"] list or a bare "scalar"."""
    if raw is None:
        return []
    raw = raw.strip()
    if raw.startswith("["):
        return re.findall(r'"([^"]*)"', raw)
    raw = raw.strip('"').strip()
    if not raw:
        return []
    # comma-joined scalars occur in cell_function, e.g. "diuresis,stress_tolerance"
    return [x.strip() for x in raw.split(",") if x.strip()]


# Words in the vault's own target / function / parent fields that point one way: a motor neuron
# innervates a named MUSCLE; a neurosecretory cell releases into the haemolymph or a neurohemal organ.
VC_PARENT_RE = re.compile(r"(neurosecretory|neurohemal|endocrine)", re.I)
MOTOR_PARENT_RE = re.compile(r"motor_neuron$|_motor$|steering_neuron$|power_neuron$", re.I)
VC_FUNCTION_WORDS = {
    "diuresis", "anti_diuresis", "ovulation", "hormone_regulation", "energy_metabolism",
    "stress_tolerance", "osmotic_balance", "cardiostimulation", "myomodulation",
    "food_intake", "feeding_suppression", "pain_threshold", "gut_motility",
    "post_mating_responses", "feeding",
}


def vault_direction(fmd):
    """Infer motor vs visceral_circulatory from the vault page's OWN fields.

    Precedence, most specific first:
      1. peripheral_target_type naming a MUSCLE          -> motor (strongest: a named muscle)
      2. parent_terms matching *_neurosecretory_cell etc -> vc
      3. parent_terms matching *_motor_neuron etc        -> motor
      4. cell_function words                             -> either

    Returns (direction, reason) where direction is 'motor' | 'vc' | None. The reason string
    is carried into the CSV's `basis` column so a reader can see which field decided it
    without re-running this.
    """
    target = yaml_list(fmd.get("peripheral_target_type"))
    parents = yaml_list(fmd.get("parent_terms"))
    funcs = yaml_list(fmd.get("cell_function"))

    if any(t.endswith("_muscle") or t.endswith("muscle") for t in target):
        return "motor", "peripheral_target_type=muscle"
    if any(re.search(r"(gland|corpus|corpora|haemolymph|hemolymph|ring_gland)", t, re.I)
           for t in target):
        return "vc", "peripheral_target_type=endocrine_organ"
    if any(VC_PARENT_RE.search(p) for p in parents):
        return "vc", "parent_terms=neurosecretory"
    if any(MOTOR_PARENT_RE.search(p) for p in parents):
        return "motor", "parent_terms=motor_neuron"
    if any(f.endswith("_motor") or f in ("wing_steering", "wing_tension", "wing_power",
                                         "haltere_steering", "haltere_power", "jump_escape",
                                         "unknown_wing_motor") for f in funcs):
        return "motor", "cell_function=motor"
    if any(f in VC_FUNCTION_WORDS for f in funcs):
        return "vc", "cell_function=endocrine"
    return None, "no_direction_field"


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def banc_class_of(cell_class):
    """Map BANC's cell_class onto the three-way banc_class column.

    Every *_motor_neuron class is motor and every *_neurosecretory_cell class is VC; a
    handful of efferent-super_class neurons carry neither (e.g. peripheral_intrinsic_neuron)
    and fall to 'other' rather than being forced either way.
    """
    cc = "" if cell_class is None else str(cell_class)
    if cc.endswith("_motor_neuron"):
        return "motor"
    if cc.endswith("_neurosecretory_cell"):
        return "visceral_circulatory"
    return "other"


def main():
    if not os.path.isdir(VAULT):
        sys.exit(f"FATAL: vault path does not exist: {VAULT}\n"
                 "This table cannot be built without the cell-type knowledge vault "
                 "(github lab repo drosophila_cell_functions). Stopping.")
    if not os.path.exists(FEATHER):
        sys.exit(f"FATAL: BANC annotation cache does not exist: {FEATHER}")

    import pyarrow.feather as pf

    # --- BANC side -----------------------------------------------------------
    cols = ["root_id", "cell_type", "super_class", "cell_class", "status"]
    banc = pf.read_table(FEATHER, columns=cols).to_pandas()
    # root ids are 18-digit; read as character so nothing silently loses precision.
    banc["root_id"] = banc["root_id"].astype(str)
    eff = banc[banc.super_class.isin(EFFERENT_SUPERCLASSES)].copy()
    eff = eff[eff.cell_type.notna() & (eff.cell_type.astype(str).str.strip() != "")]

    print(f"BANC efferent neurons: {len(eff)}   raw cell_type values: "
          f"{eff.cell_type.nunique()}")

    # A name ending in '_' + one lower-case letter is a CONNECTIVITY type; pool to the cell type (changes
    # n_neurons, and the vault page is filed under the pooled name).
    def pool(name):
        return re.sub(r"_[a-z]$", "", str(name))

    eff["cell_type_pooled"] = eff.cell_type.map(pool)
    pooled = sorted({(a, b) for a, b in zip(eff.cell_type, eff.cell_type_pooled) if a != b})
    if pooled:
        print("Pooled connectivity types onto their cell type: "
              + ", ".join(f"{a}->{b}" for a, b in pooled))

    # --- vault side ----------------------------------------------------------
    pages = sorted(glob.glob(os.path.join(VAULT, "*.md")))
    if not pages:
        sys.exit(f"FATAL: no .md pages found under {VAULT}")
    vault = {}          # term -> frontmatter dict
    syn_index = {}      # synonym -> term
    for p in pages:
        fmd = parse_frontmatter(p)
        if not fmd:
            continue
        if (fmd.get("flow", "").strip('"') != "efferent"):
            continue
        term = fmd.get("term", "").strip('"') or os.path.basename(p)[:-3]
        vault[term] = fmd
        for s in yaml_list(fmd.get("synonyms")):
            syn_index.setdefault(s, term)
    print(f"Vault efferent pages: {len(vault)}")

    # --- join ----------------------------------------------------------------
    # exact pooled cell_type -> vault term, then synonyms; misses are reported both ways
    rows = []
    joined = unjoined = 0
    joined_terms = set()
    for ct, grp in eff.groupby("cell_type_pooled"):
        classes = {banc_class_of(c) for c in grp.cell_class}
        bclass = classes.pop() if len(classes) == 1 else "other"
        if classes:
            print(f"  NOTE {ct}: neurons span >1 banc_class, recorded as 'other'")

        fmd = vault.get(ct)
        how = "term"
        if fmd is None and ct in syn_index:
            fmd = vault[syn_index[ct]]
            how = f"synonym_of:{syn_index[ct]}"
        if fmd is None:
            unjoined += 1
            rows.append(dict(cell_type=ct, banc_class=bclass, n_neurons=len(grp),
                             citation_keys="", retained_keys="", discounted_keys="",
                             evidence_class="none", basis="no_vault_page"))
            continue
        joined += 1
        joined_terms.add(vault_term_of(vault, fmd))

        keys = yaml_list(fmd.get("citation_keys"))
        retained, discounted, unknown = triage_keys(keys)
        direction, reason = vault_direction(fmd)

        if retained and direction == "motor":
            ev = "lm_motor"
        elif retained and direction == "vc":
            ev = "lm_vc"
        else:
            ev = "none"

        if not keys:
            basis = f"joined_by:{how}; no_citation_keys"
        elif not retained:
            basis = f"joined_by:{how}; all_citations_discounted; {reason}"
        else:
            basis = f"joined_by:{how}; retained:{'|'.join(retained)}; {reason}"
        if unknown:
            basis += f"; UNTRIAGED_KEYS:{'|'.join(unknown)}"

        rows.append(dict(cell_type=ct, banc_class=bclass, n_neurons=len(grp),
                         citation_keys=";".join(keys),
                         retained_keys=";".join(retained),
                         discounted_keys=";".join(discounted),
                         evidence_class=ev, basis=basis))

    print(f"Joined to a vault efferent page: {joined}; no vault page: {unjoined}")

    # vault efferent pages with NO efferent BANC cell type: reported, not dropped
    orphan_pages = sorted(set(vault) - joined_terms)
    if orphan_pages:
        print(f"\nVault efferent pages with no BANC efferent cell type ({len(orphan_pages)}):")
        for t in orphan_pages:
            sc = banc.loc[banc.cell_type == t, "super_class"].dropna().unique()
            print(f"  {t:40s} BANC super_class: "
                  + (", ".join(sc) if len(sc) else "(absent from BANC)"))

    # --- write ---------------------------------------------------------------
    rows.sort(key=lambda r: (r["banc_class"], -r["n_neurons"], r["cell_type"]))
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
    fields = ["cell_type", "banc_class", "n_neurons", "citation_keys", "retained_keys",
              "discounted_keys", "evidence_class", "basis"]
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {OUT_CSV}  ({len(rows)} rows)")

    report(rows, eff, vault)


def vault_term_of(vault, fmd):
    """Recover the term key for a frontmatter dict (identity lookup, small dict)."""
    for k, v in vault.items():
        if v is fmd:
            return k
    return None


def report(rows, eff, vault):
    """Print the headline numbers, the confusion table, and the azevedo cross-check."""
    print("\n" + "=" * 74)
    print("UNTRIAGED CITATION KEYS -- every key in NEITHER list, counted as DISCOUNTED")
    print("=" * 74)
    untriaged = collections.Counter()
    for r in rows:
        m = re.search(r"UNTRIAGED_KEYS:([^;]*)", r["basis"])
        if m:
            for k in m.group(1).split("|"):
                untriaged[k] += 1
    if untriaged:
        for k, n in untriaged.most_common():
            print(f"  {n:3d} type(s)  {k}")
        print("\n  These were DEFAULTED TO DISCOUNTED. Conservative on purpose: an untriaged")
        print("  key might be a connectome paper, and retaining one would put a circular")
        print("  cell type into the validation set. Triage them into RETAIN_LM/DISCOUNT_KEYS")
        print("  by hand and re-run to promote any that are genuine light microscopy.")
    else:
        print("  (none)")

    # --- headline counts -----------------------------------------------------
    print("\n" + "=" * 74)
    print("HEADLINE: efferent cell types with light-microscopy evidence")
    print("=" * 74)
    for ev in ("lm_motor", "lm_vc", "none"):
        sel = [r for r in rows if r["evidence_class"] == ev]
        print(f"  {ev:10s} {len(sel):4d} cell types   {sum(r['n_neurons'] for r in sel):5d} neurons")
    print(f"  {'TOTAL':10s} {len(rows):4d} cell types   "
          f"{sum(r['n_neurons'] for r in rows):5d} neurons")

    # Which field decided the direction: a `peripheral_target_type` naming a MUSCLE is a light-level
    # fact, whereas `parent_terms` is closer to restating BANC's own class.
    print("\n  direction taken from:")
    prov = collections.Counter()
    for r in rows:
        if r["evidence_class"] == "none":
            continue
        m = re.search(r";\s*(peripheral_target_type=\S+|parent_terms=\S+|"
                      r"cell_function=\S+|no_direction_field)", r["basis"])
        prov[m.group(1) if m else "?"] += 1
    for k, n in prov.most_common():
        print(f"    {n:4d}  {k}")

    # retained evidence but no direction field: evidence_class 'none', a vault gap closable by hand
    stuck = [r for r in rows if r["retained_keys"] and r["evidence_class"] == "none"]
    print(f"\n  types with RETAINED evidence but no direction field ({len(stuck)}) -- these")
    print("  are counted as 'none' but are a vault gap, not an absence of evidence:")
    for r in stuck:
        print(f"    {r['cell_type']:34s} banc={r['banc_class']:22s} "
              f"retained={r['retained_keys']}")

    # retained keys the vault never uses (recorded so nobody assumes that paper was consulted)
    used = set()
    for r in rows:
        for k in r["citation_keys"].split(";"):
            if k:
                used.add(norm_key(k))
    unused = sorted(k for k in RETAIN_KEYS if norm_key(k) not in used)
    print(f"\n  RETAIN-list keys that appear on no efferent vault page ({len(unused)}): "
          + (", ".join(unused) if unused else "(none)"))

    # --- confusion table ----------------------------------------------------
    print("\n" + "=" * 74)
    print("CONFUSION: vault-derived lm_ call  vs  BANC cell_class")
    print("NB this is a CONSISTENCY check between two curator-side records, NOT an")
    print("independent validation -- see the module docstring.")
    print("=" * 74)
    cols = ["motor", "visceral_circulatory", "other"]
    print(f"{'evidence_class':16s}" + "".join(f"{c:>24s}" for c in cols))
    for ev in ("lm_motor", "lm_vc", "none"):
        line = f"{ev:16s}"
        for c in cols:
            n = sum(1 for r in rows if r["evidence_class"] == ev and r["banc_class"] == c)
            line += f"{n:>24d}"
        print(line)

    dis = [r for r in rows
           if (r["evidence_class"] == "lm_motor" and r["banc_class"] != "motor")
           or (r["evidence_class"] == "lm_vc" and r["banc_class"] != "visceral_circulatory")]
    print(f"\nDISAGREEMENTS ({len(dis)}):")
    if dis:
        for r in dis:
            print(f"  {r['cell_type']:34s} lm={r['evidence_class']:9s} "
                  f"banc={r['banc_class']:22s} n={r['n_neurons']:3d}  {r['basis']}")
    else:
        print("  none -- the vault direction and BANC cell_class agree on every type with")
        print("  retained evidence. Expected, because one curator filled both; it says the")
        print("  records are self-consistent and nothing more.")

    # --- azevedo status cross-check -----------------------------------------
    # The feather's per-neuron `status` 'azevedo' tag points to azevedo_et_al_2024 and was written
    # independently of the vault's citation_keys, so it checks the parse: lm_motor types citing
    # azevedo_et_al_2024 should have azevedo-tagged neurons.
    print("\n" + "=" * 74)
    print("CROSS-CHECK: 'azevedo' status tag vs retained azevedo_et_al_2024 citation")
    print("=" * 74)
    tagged = eff[eff.status.fillna("").str.contains("azevedo", case=False)]
    tagged_types = set(tagged.cell_type_pooled)
    print(f"  neurons tagged 'azevedo' in status: {len(tagged)} "
          f"across {len(tagged_types)} cell types")

    az = [r for r in rows if "azevedo_et_al_2024" in r["retained_keys"]]
    hit = [r for r in az if r["cell_type"] in tagged_types]
    print(f"  types this script called on azevedo_et_al_2024: {len(az)}")
    print(f"  of those, with >=1 azevedo-tagged neuron in the feather: {len(hit)}")
    for r in az:
        mark = "OK " if r["cell_type"] in tagged_types else "MISS"
        print(f"    {mark} {r['cell_type']:34s} {r['evidence_class']:9s} n={r['n_neurons']:3d}")
    # the informative direction: azevedo-tagged types whose vault page does NOT cite azevedo_et_al_2024
    # (a gap in the vault, not in this parse)
    cited = {r["cell_type"] for r in az}
    gap = sorted(tagged_types - cited)
    print(f"\n  azevedo-TAGGED types whose vault page does not cite azevedo_et_al_2024: "
          f"{len(gap)} of {len(tagged_types)}")
    print("  (a vault citation gap, not a parse error -- the status tag is the more")
    print("   complete record of FANC provenance)")
    if gap:
        print("   e.g. " + ", ".join(gap[:12]) + (" ..." if len(gap) > 12 else ""))

    # Counterfactual, printed and NOT folded into evidence_class: the azevedo status tag covers far more
    # types than the vault's citations, so lm_motor is bounded by vault citation completeness. Admitting
    # the tag as evidence is an editorial decision for ASB.
    n_extra = sum(1 for r in rows
                  if r["evidence_class"] == "none" and r["banc_class"] == "motor"
                  and r["cell_type"] in tagged_types)
    extra_neurons = sum(r["n_neurons"] for r in rows
                        if r["evidence_class"] == "none" and r["banc_class"] == "motor"
                        and r["cell_type"] in tagged_types)
    lm_motor_now = [r for r in rows if r["evidence_class"] == "lm_motor"]
    print(f"\n  COUNTERFACTUAL (not in the CSV): admitting the 'azevedo' status tag as")
    print(f"  evidence would add {n_extra} motor cell types / {extra_neurons} neurons, taking")
    print(f"  lm_motor from {len(lm_motor_now)} types / "
          f"{sum(r['n_neurons'] for r in lm_motor_now)} neurons to "
          f"{len(lm_motor_now) + n_extra} / "
          f"{sum(r['n_neurons'] for r in lm_motor_now) + extra_neurons}.")
    print("  Decision for ASB; the CSV keeps the citation-only definition.")


if __name__ == "__main__":
    main()
