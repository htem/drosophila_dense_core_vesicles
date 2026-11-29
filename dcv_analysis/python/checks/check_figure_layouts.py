#!/usr/bin/env python3
"""Fail when a figure's patchwork design and its plot list disagree (R/figures/assemble_manuscript.R).

    python3 python/checks/check_figure_layouts.py

For each `fig <- A + B + ... +` or `plots <- list(A, B, ...)` expression, paired with the design
block that precedes it, checks that (1) no plot appears twice and (2) the plot count equals the
number of design areas. patchwork silently DROPS surplus plots, so a duplicated plot draws one panel
twice and loses another while the page still looks finished; hence exit 1, not a warning.
`.check_design()` in R cannot catch this where its plot count is a typed literal.
Reads the source only; does not run R.
"""
from __future__ import annotations

import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(REPO, "R", "figures", "assemble_manuscript.R")

FUNC = re.compile(r"^(\w+) <- function\(")
DESIGN_OPEN = re.compile(r"^\s*design <- \"\s*$")
# `fig <- A + B + F_ + G +` -- a run of capitalised plot objects ending in a trailing `+`
EXPR = re.compile(r"^\s*\w+ <- ([A-Z][\w_]*(?:\s*\+\s*[A-Z][\w_]*)+)\s*\+\s*$")
# `plots <- list(A, B, F_, G)`: R checks length(plots) at runtime, but duplicates
# (list(A, B, B)) still need checking here.
LIST = re.compile(r"^\s*plots\s*<-\s*list\(([^)]*)\)\s*$")


def main() -> None:
    if not os.path.exists(SRC):
        sys.exit(f"check_figure_layouts: {SRC} not found.")
    lines = open(SRC, encoding="utf-8").read().split("\n")

    findings: list[str] = []
    n_checked = 0
    func = "<top level>"
    pending: tuple[int, list[str]] | None = None   # the most recent design block

    for i, line in enumerate(lines):
        m = FUNC.match(line)
        if m:
            func = m.group(1)
            pending = None
            continue

        if DESIGN_OPEN.match(line):
            block: list[str] = []
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith('"'):
                block.append(lines[j])
                j += 1
            areas = sorted(set(re.sub(r"[^A-Za-z]", "", "".join(block))))
            pending = (i + 1, areas)
            continue

        m = EXPR.match(line)
        if m:
            terms = [t.strip() for t in m.group(1).split("+")]
        else:
            m = LIST.match(line)
            if not m:
                continue
            terms = [t.strip() for t in m.group(1).split(",") if t.strip()]
            if not all(re.fullmatch(r"[A-Z][\w_]*", t) for t in terms):
                continue
        # Pair each expression with the design just before it (a function may build several
        # pages); an expression with no preceding design is not a patchwork layout.
        if pending is None:
            continue
        d_line, areas = pending
        n_checked += 1
        pending = None

        dups = sorted({t for t in terms if terms.count(t) > 1})
        if dups:
            findings.append(
                f"{func} (line {i + 1}): plot(s) {', '.join(dups)} supplied more than once. "
                f"patchwork fills areas in sorted-letter order, so the surplus tail is DROPPED "
                f"silently and a panel is drawn twice.")
        if len(terms) != len(areas):
            findings.append(
                f"{func} (line {i + 1}): {len(terms)} plots supplied but the design at line "
                f"{d_line} declares {len(areas)} area(s) ({''.join(areas)}). "
                f"{'Surplus plots are dropped without error.' if len(terms) > len(areas) else 'Areas with no plot draw empty.'}")

    if findings:
        print(f"check_figure_layouts: {len(findings)} finding(s) in {n_checked} layout(s).\n")
        for f in findings:
            print(f"  {f}")
        print("\nThis class of defect renders as a complete, budget-fitting figure with the "
              "wrong panels in it, so it fails the build rather than warning.")
        sys.exit(1)

    print(f"check_figure_layouts: {n_checked} layout(s) OK -- "
          f"no duplicated plots, every design area has exactly one plot.")


if __name__ == "__main__":
    main()
