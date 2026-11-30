#!/usr/bin/env python3
"""Rename figure-coded number variables (f3g_*, s12e_*, fig6_*) to descriptive names (ASB 2026-11-20: "best not to encode figure
names in variables as those shift around ... move to something more descriptive in all cases").

The map is data/derived/manuscript/number_variable_renames.csv (old_name, new_name, rule). It is built from the names in
manuscript/preprint/numbers.csv: the leading figure token (fig|f|s + digits + optional letters) is replaced by a topic word chosen
per token (TOPIC; empty = drop the token), and OVERRIDES fix single names whose result would clash with another name or read as
generic. numbers.R applies the map when it writes numbers.csv (so variables still built under the old names in code come out under
the new ones); new rows should be written with descriptive names directly.

  python3 python/manuscript/rename_number_variables.py map              build/refresh the map (fails on any clash)
  python3 python/manuscript/rename_number_variables.py csv              rename manuscript/preprint/numbers.csv in place (names and descriptions)
  python3 python/manuscript/rename_number_variables.py text FILE ...    rename old names to new in text files (drafts, records); whole words only
"""
import csv, re, sys, os

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NUMBERS = os.path.join(REPO, "manuscript/preprint/numbers.csv")
MAP = os.path.join(REPO, "data/derived/manuscript/number_variable_renames.csv")
FIG = re.compile(r"^((?:fig|f|s|S)\d+[a-z]*)_(.+)$")

# per figure token: the topic word that replaces it ("" drops it), read from each token's rows (2026-11-20)
TOPIC = {
    "f3glr": "glom_lr", "fig2": "", "f3alpn": "al_pn", "f3pn": "primary_neurite", "f3m": "dcv_mito", "f3c": "al",
    "f3g": "", "fig6": "influence_model", "s5i": "", "s15al": "dcv_presence", "f3h": "pn_packet", "s6": "", "fig7": "",
    "f3v": "odour", "f3f": "", "s11": "", "f2": "", "f3i": "axon_dend", "fig5": "efferent", "f4f": "", "fig7h": "reallocation_screen",
    "s21": "", "f3": "", "s1l": "", "f3d": "", "s18b": "np_connectivity", "s18c": "np_pair_influence", "f3x": "exemplar",
    "s8c": "lr_class", "f3e": "", "s20": "", "s4c": "", "s1m": "", "s12e": "partner_sep", "s14a": "", "fig1k": "", "s9c": "layout",
    "s8e": "bilateral_pilot", "s12c": "placement_axes", "s19": "", "s12d": "pn_arbor", "s12": "community", "f2wc": "wholecell",
    "s10b": "community", "s12a": "exemplar", "fig5j": "", "s12k": "ipc_exemplar", "f3pools": "two_pools", "f3j": "", "s8a": "metric_axes",
    "s9g": "layout", "s10a": "community", "s13j": "slnv_annotation", "fig1h": "", "fig1i": "fafb", "s1e": "", "s4f": "", "s4k": "",
    "s7a": "", "s10": "", "s10e": "", "s17b": "", "s18a": "", "f3comp": "compartment", "f3decay": "", "f2e": "", "s9d": "layout",
    "s10h": "", "s10g": "", "s15": "", "fig3c": "presyn_distance", "fig1m": "", "s4e": "", "s6b": "", "s7b": "", "s9ef": "", "s8": "",
    "s10d": "", "s10i": "", "s13d": "sifar_proximity", "s17a": "", "f3bands": "bands", "f3l": "", "f2g": "", "f2h": "", "f2k": "",
    "s8d": "", "f4c": "", "fig2c": "",
}
OVERRIDES = {}   # old_name -> new_name, filled below as clashes and generic names are resolved


def load_overrides():
    p = os.path.join(REPO, "data/derived/manuscript/number_variable_rename_overrides.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            OVERRIDES[r["old_name"]] = r["new_name"]


def proposed(names):
    out = {}
    for n in names:
        m = FIG.match(n)
        if not m:
            continue
        tok, rest = m.group(1), m.group(2)
        if tok not in TOPIC:
            raise SystemExit(f"FATAL: figure token {tok!r} (in {n}) has no TOPIC entry")
        if n in OVERRIDES:
            out[n] = (OVERRIDES[n], "override")
        else:
            out[n] = ((TOPIC[tok] + "_" + rest) if TOPIC[tok] else rest, f"token {tok} -> {TOPIC[tok] or '(dropped)'}")
    return out


def build():
    load_overrides()
    rows = list(csv.DictReader(open(NUMBERS)))
    names = [r["variable_name"] for r in rows]
    keep = set(names) - {n for n in names if FIG.match(n)}
    P = proposed(names)
    news = [v for v, _ in P.values()]
    bad = []
    for o, (v, why) in P.items():
        if not re.fullmatch(r"[a-z][a-z0-9_]*", v):
            bad.append((o, v, "not snake_case"))
        if v in keep:
            bad.append((o, v, "clashes with an existing name"))
        if news.count(v) > 1:
            bad.append((o, v, "two old names map here"))
        if FIG.match(v):
            bad.append((o, v, "still figure-coded"))
    with open(MAP, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(["old_name", "new_name", "rule"])
        for o in sorted(P):
            w.writerow([o, P[o][0], P[o][1]])
    print(f"{len(P)} figure-coded names mapped -> {os.path.relpath(MAP, REPO)}; {len(bad)} problems")
    for b in bad:
        print("  ", *b)
    return bad


def load_map():
    return {r["old_name"]: r["new_name"] for r in csv.DictReader(open(MAP))}


def sub_words(text, M):
    if not M:
        return text
    # whole names only, and never a file stem: not after a path separator or dot, not before '.<ext>' or '-' (2026-11-20:
    # fig2_dcv_poor_types_banc is both a variable and data/derived/dcv_appearance/fig2_dcv_poor_types_banc.csv)
    # ... but a Doc link written as var/<name> is a name, so 'var/' may precede it
    rx = re.compile(r"(?:(?<=var/)|(?<![A-Za-z0-9_/.\-]))(" + "|".join(sorted(map(re.escape, M), key=len, reverse=True)) + r")(?![A-Za-z0-9_\-])(?!\.[A-Za-z0-9])")
    return rx.sub(lambda m: M[m.group(1)], text)


def rename_csv():
    M = load_map()
    rows = list(csv.DictReader(open(NUMBERS)))
    fields = list(rows[0].keys())
    old = [r["variable_name"] for r in rows]
    pre = {x for x in old if old.count(x) > 1}
    if pre:
        print(f"WARNING: numbers.csv already holds duplicate names (carried through, renamed): {sorted(pre)}", file=sys.stderr)
    n = 0
    for r in rows:
        if r["variable_name"] in M:
            r["variable_name"] = M[r["variable_name"]]; n += 1
        r["description"] = sub_words(r["description"], M)
    names = [r["variable_name"] for r in rows]
    dup = {x for x in names if names.count(x) > 1} - {M.get(x, x) for x in pre}
    if dup:
        raise SystemExit(f"FATAL: duplicate names after renaming: {sorted(dup)[:10]}")
    with open(NUMBERS, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(f"renamed {n} rows in {os.path.relpath(NUMBERS, REPO)}")


def rename_text(files):
    M = load_map()
    for p in files:
        s = open(p).read(); t = sub_words(s, M)
        if t != s:
            open(p, "w").write(t)
        print(p, "changed" if t != s else "unchanged")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "map":
        sys.exit(1 if build() else 0)
    elif mode == "csv":
        rename_csv()
    elif mode == "text":
        rename_text(sys.argv[2:])
    else:
        print(__doc__)
