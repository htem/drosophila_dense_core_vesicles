#!/usr/bin/env python3
"""Stage 0-ph: find assembled pages that shipped with PLACEHOLDER boxes drawn on them.

assemble_manuscript.R's panel() does not fail on an unresolved asset: placeholder() draws a box
and assembly carries on. Such a page is not reliably over its height budget, so the key is the
drawn string, read from each figures/*/figure_*.pdf with pdftotext:

    PANEL MISSING   the asset could not be resolved            -> FAILS.
    TO BUILD        a slot deliberately held for work to come  -> reported, never fails.
    OTHER AUTHORS   a panel another author supplies            -> reported, never fails.

Unreadable pages are reported as SKIPPED, not clean.

  python3 python/checks/check_page_placeholders.py          # every assembled page
  python3 python/checks/check_page_placeholders.py -v       # also list the deliberate placeholders
"""
from __future__ import annotations

import glob
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGROOT = os.path.join(REPO, "figures")

# The strings placeholder() draws, and whether each is a defect. Keep in step with the `tag`
# vector in assemble_manuscript.R: a kind added there but not here is silently unchecked.
KINDS = {"PANEL MISSING": True, "TO BUILD": False, "OTHER AUTHORS": False}


def page_pdfs() -> list[str]:
    """Assembled pages only: `figures/<dir>/figure_*.pdf`, never a panel under `links/`."""
    out = []
    for p in sorted(glob.glob(os.path.join(FIGROOT, "*", "figure_*.pdf"))):
        if os.sep + "links" + os.sep in p:
            continue
        out.append(p)
    return out


def text_of(pdf: str) -> str | None:
    """The page's text layer, or None (not "") if pdftotext is unavailable or fails, so the
    page counts as SKIPPED rather than clean."""
    try:
        r = subprocess.run(["pdftotext", "-q", pdf, "-"], capture_output=True, text=True)
    except FileNotFoundError:
        return None
    if r.returncode != 0:
        return None
    return r.stdout


def main() -> int:
    verbose = "-v" in sys.argv or "--verbose" in sys.argv
    pages = page_pdfs()
    if not pages:
        print("check_page_placeholders: no assembled pages found under figures/ -- nothing checked")
        return 0

    defects, deliberate, skipped = [], [], []
    for pdf in pages:
        txt = text_of(pdf)
        if txt is None:
            skipped.append(os.path.relpath(pdf, REPO))
            continue
        for tag, is_defect in KINDS.items():
            n = txt.count(tag)
            if not n:
                continue
            (defects if is_defect else deliberate).append(
                (os.path.relpath(pdf, REPO), tag, n))

    # coverage first
    print(f"check_page_placeholders: {len(pages) - len(skipped)} assembled page(s) read"
          f"{f', {len(skipped)} SKIPPED (unreadable: ' + ', '.join(skipped) + ')' if skipped else ''}")

    if deliberate and verbose:
        for page, tag, n in deliberate:
            print(f"  note: {page} carries {n} deliberate '{tag}' placeholder(s)")
    elif deliberate:
        print(f"  {len(deliberate)} page(s) carry deliberate TO BUILD / OTHER AUTHORS "
              f"placeholders (-v to list)")

    if not defects:
        print("  OK -- no page draws a PANEL MISSING box")
        return 0

    print()
    for page, tag, n in defects:
        print(f"  FAIL: {page} draws {n} '{tag}' box(es).")
    print()
    print("  A PANEL MISSING box means panel() could not resolve an asset WHEN THE PAGE WAS")
    print("  ASSEMBLED. The usual cause is assembling on a machine that does not hold the panels:")
    print("  `figures/*/links/**/*.png` is gitignored, so a page can only be built where its")
    print("  panels were built -- or, since 2026-09-16, from the tracked `_main.pdf` that")
    print("  .find_panel_raw() now falls back to. Re-run the page's builder and LOOK at the")
    print("  result; do not just re-commit it.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
