#!/usr/bin/env python3
"""Check that every page builder's `fig <- ...` composition uses only names that builder ASSIGNS.

A composition naming an unassigned plot (e.g. a typo `E2` for `E`) only fails when someone runs that
page builder, and the staleness checkers compare files, so an unbuildable page looks like one nobody
has rebuilt yet. This static check of R/figures/assemble_manuscript.R runs in under a second.
It is a NAME check, not a build: it cannot see missing assets, design/plot-count mismatches
(`.check_design` does that at run time) or pages that assemble into nonsense.

    python3 python/checks/check_page_composition.py
"""
import re, sys, os

SRC = os.path.join(os.path.dirname(__file__), "..", "..", "R", "figures", "assemble_manuscript.R")
# The composition is the `fig <- ...` expression; `+`-continuation lines are part of it.
FN = re.compile(r"^([a-z_0-9]+)\s*<-\s*function\s*\(", re.M)
ASSIGN = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_.]*)\s*(?:<-|=(?!=))", re.M)
# R's own, plus patchwork/ggplot verbs that appear bare in a composition.
KNOWN = {"plot_layout", "plot_annotation", "plot_spacer", "wrap_plots", "wrap_elements",
         "guide_area", "theme", "labs", "free", "inset_element", "TRUE", "FALSE", "NULL", "NA"}

def bodies(src):
    """Split into top-level function bodies by brace depth, so nested braces do not confuse it."""
    out = []
    for m in FN.finditer(src):
        i = src.index("{", m.end() - 1)
        d, j = 0, i
        while j < len(src):
            if src[j] == "{": d += 1
            elif src[j] == "}":
                d -= 1
                if d == 0: break
            j += 1
        out.append((m.group(1), src[i:j]))
    return out

def main() -> int:
    src = open(SRC).read()
    bad, checked = [], 0
    for name, body in bodies(src):
        comps = re.findall(r"^\s*fig\s*<-\s*((?:.*\+\s*\n)*.*)$", body, re.M)
        if not comps:
            continue
        checked += 1
        assigned = set(ASSIGN.findall(body)) | KNOWN
        for comp in comps:
            # strip comments and string literals first
            expr = "\n".join(re.sub(r"#.*$", "", ln) for ln in comp.splitlines())
            expr = re.sub(r'"[^"]*"|\'[^\']*\'|`[^`]*`', "", expr)
            # Only names at bracket depth 0 are plot operands; names inside a call are arguments
            # (`heights = hs`), and in `V[[1]]` only `V` is an operand.
            depth, i, n = 0, 0, len(expr)
            while i < n:
                ch = expr[i]
                if ch in "([":
                    depth += 1; i += 1; continue
                if ch in ")]":
                    depth -= 1; i += 1; continue
                if depth == 0 and (ch.isalpha() or ch in "._"):
                    j = i
                    while j < n and (expr[j].isalnum() or expr[j] in "._"):
                        j += 1
                    tok = expr[i:j]
                    # A name immediately followed by "(" is a CALL, not an operand.
                    if not expr[j:].lstrip().startswith("(") and not tok.startswith("."):
                        if tok not in assigned:
                            bad.append((name, tok, comp.strip().splitlines()[0][:70]))
                    i = j; continue
                i += 1
    for fn, tok, line in bad:
        print(f"FAIL {fn}(): composition uses `{tok}`, which it never assigns")
        print(f"       {line}")
    print(f"\ncheck_page_composition: {checked} page builder(s) checked, {len(bad)} undefined name(s).")
    if not bad:
        print("  Every composition references only names its own builder assigns.")
        print("  NB this is a NAME check, not a build -- see the module docstring for what it cannot see.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
