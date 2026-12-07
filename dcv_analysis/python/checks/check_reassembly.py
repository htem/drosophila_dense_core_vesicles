#!/usr/bin/env python3
"""Find pages that are older than a panel they draw (a panel rebuilt, its page not reassembled).

The panel->page map has two sources, and a pair found by either is checked:
  * the page manifests (figures/figure_N/<page>.manifest.json, written by the assembler as it draws): the assets the page
    was last built from. This is the only source for pages whose builder holds its stems in a vector and places them
    with Map()/lapply() (figure 3 and its supplements, figure 5, ...) and for the python-assembled pages; before it was
    read, those pages were listed as NOT CHECKED.
  * R/figures/assemble_manuscript.R, parsed: panel("literal") calls, a literal vector fed to sprintf, file.path()
    hand-placed images, and the stems of a vector (st <- c("...")) in a builder that places panels through a variable,
    kept when an asset of that name exists. This catches a panel added to a builder since the page was last assembled,
    which no manifest lists yet.
It is not inferred from links/ dirs (a links/ dir holds every panel authored for a figure family, not those a page draws).
An mtime-newer panel whose content is unchanged since the page was committed is suppressed (logic
shared with check_asset_staleness.py). Also lists builders whose panels span several pages: one
run of such a builder dirties every page listed. Coverage is printed first; a clean result with
low coverage is not a pass. Advisory, exit 0.

Run: python3 python/checks/check_reassembly.py
"""
from __future__ import annotations

import glob
import json
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ASM = os.path.join(REPO, "R", "figures", "assemble_manuscript.R")

RE_FN = re.compile(r"^([a-z_0-9]+)\s*<-\s*function")
RE_PANEL = re.compile(r'panel\(\s*"([a-z0-9_]+)"')
# panel(file.path("manual", "<name>"), ...): hand-placed images, replaced by collaborators
# rather than rebuilt, so the case where a page is most easily left un-reassembled.
RE_PANEL_FP = re.compile(r'panel\(\s*file\.path\(\s*"([a-z0-9_]+)"\s*,\s*"([a-z0-9_]+)"\s*\)')
RE_SAVE_FILE = re.compile(r'file\s*=\s*"([a-z0-9_-]+)"')
# .save()'s second argument names the figure: a bare number, a quoted number, or a quoted slug
# with a separate file = (caught by RE_SAVE_FILE).
RE_SAVE_NUM = re.compile(r'\.save\(\s*\.tags\(.*?,\s*"?([0-9]+)"?\s*,')
RE_SAVE_PANEL = re.compile(r'save_panel\(\s*[^,]+,\s*"([a-z0-9_]+)"')


def page_name(token: str) -> str:
    """`.save()`'s target -> the figure_*.pdf basename it writes."""
    if token.startswith("supplement-"):
        return "figure_S" + token.split("-", 1)[1]
    return token if token.startswith("figure_") else "figure_" + token


# Content checks shared with check_asset_staleness.py; if that import fails, fall back to mtime only.
try:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from check_asset_staleness import (content_unchanged as _CU,
                                       same_as_head_ignoring_dates as _SH)
except Exception:                                          # pragma: no cover
    _CU = _SH = None

RE_VEC = re.compile(r'^\s*([a-z_0-9]+)\s*<-\s*c\((.*)$')
RE_SPRINTF = re.compile(r'sprintf\(\s*"([^"]*%s[^"]*)"\s*,\s*([a-z_0-9]+)\s*\)')
RE_STR = re.compile(r'"([A-Za-z0-9_]+)"')
RE_PANEL_VAR = re.compile(r'\bpanel\(\s*[a-z_.][A-Za-z0-9_.]*\s*[,)]')     # panel(x, ...): the stem comes from a variable
RE_ASSET_SFX = re.compile(r'(_main)?\.(pdf|png)$')


def asset_of(key: str):
    """The file a panel key (path under links/, no suffix) is drawn from, or None."""
    for sfx in ("_main.pdf", ".png", ".pdf"):
        hit = glob.glob(os.path.join(REPO, "figures", "figure_*", "links", key + sfx))
        if hit:
            return hit[0]
    return None


def manifest_pairs():
    """{page basename: {panel key: asset path}} from the manifests the assemblers write."""
    out = {}
    for mf in glob.glob(os.path.join(REPO, "figures", "figure_*", "figure_*.manifest.json")):
        page = os.path.basename(mf)[:-len(".manifest.json")]
        try:
            assets = json.load(open(mf)).get("assets", {})
        except Exception as e:                                # an unreadable manifest is said, not skipped
            print("  WARNING: %s unreadable (%s) -- its page falls back to the parsed map" % (os.path.relpath(mf, REPO), e))
            continue
        for a in assets:
            if "/links/" not in a:
                continue
            key = RE_ASSET_SFX.sub("", a.split("/links/", 1)[1])
            out.setdefault(page, {})[key] = os.path.join(REPO, a)
    return out


def parse_assembler():
    """({panel: assembling function}, {function: page basename}).

    Resolves `ids <- c("a","b"); nm <- sprintf("stem_%s_draw", ids)` loop placements.
    A function that calls .save() twice keeps only its FIRST page: mapping its panels to both
    pages gave false stale reports (each panel is on one of them; telling which needs the design).
    """
    panel_fn, fn_page = {}, {}
    cur = None
    vecs = {}
    fn_vecs, fn_var = {}, set()      # every literal vector of a builder; builders that call panel(<variable>)

    def close(fn):                   # stems held in a vector and placed through a variable: kept when an asset exists
        if fn in fn_var:
            for tok in fn_vecs.get(fn, []):
                if tok not in panel_fn and asset_of(tok):
                    panel_fn[tok] = fn

    for line in open(ASM):
        m = RE_FN.match(line)
        if m:
            if cur is not None:
                close(cur)
            cur = m.group(1)
            vecs = {}
            continue
        if cur is None:
            continue
        m = RE_VEC.match(line)
        if m:
            vecs[m.group(1)] = RE_STR.findall(m.group(2))
            fn_vecs.setdefault(cur, []).extend(vecs[m.group(1)])
        elif vecs and '"' in line and "<-" not in line and "panel(" not in line \
                and not line.lstrip().startswith("#"):
            last = next(reversed(vecs))
            vecs[last].extend(RE_STR.findall(line))
            fn_vecs.setdefault(cur, []).extend(RE_STR.findall(line))
        if not line.lstrip().startswith("#") and RE_PANEL_VAR.search(line):
            fn_var.add(cur)
        m = RE_SPRINTF.search(line)
        if m:
            for tok in vecs.get(m.group(2), []):
                panel_fn.setdefault(m.group(1).replace("%s", tok), cur)
        for a, b in RE_PANEL_FP.findall(line):
            panel_fn.setdefault(os.path.join(a, b), cur)
        for p in RE_PANEL.findall(line):
            panel_fn.setdefault(p, cur)
        m = RE_SAVE_FILE.search(line)
        if m:
            fn_page.setdefault(cur, page_name(m.group(1)))
        m = RE_SAVE_NUM.search(line)
        if m:
            fn_page.setdefault(cur, page_name(m.group(1)))
    if cur is not None:
        close(cur)
    return panel_fn, fn_page


def main() -> int:
    panel_fn, fn_page = parse_assembler()
    man = manifest_pairs()
    # (page, panel key) -> asset path. Manifest pairs first; a parsed pair is added unless SOME manifest already places that
    # panel (a builder that saves two pages is parsed to its first page only, and the manifest knows which page it is on).
    pairs = {(pg, k): a for pg, d in man.items() for k, a in d.items()}
    in_manifest = {k for d in man.values() for k in d}
    n_parsed_only = 0
    for pnl, f in panel_fn.items():
        if f in fn_page and pnl not in in_manifest:
            a = asset_of(pnl)
            if a:
                pairs[(fn_page[f], pnl)] = a; n_parsed_only += 1
    panel_pages = {}
    for (pg, k) in pairs:
        panel_pages.setdefault(k, set()).add(pg)

    pages_on_disk = {os.path.basename(p)[:-4]
                     for p in glob.glob(os.path.join(REPO, "figures", "figure_*", "figure_*.pdf"))}
    covered = {pg for pg, _ in pairs} & pages_on_disk
    print("reassembly: %d of %d pages on disk are checked (%d panel-page pairs: %d from page manifests, %d from the "
          "assembler source alone)" % (len(covered), len(pages_on_disk), len(pairs), len(pairs) - n_parsed_only, n_parsed_only))
    missing = sorted(pages_on_disk - covered)
    if missing:
        print("  NOT CHECKED: %s" % ", ".join(missing))
        print("  These pages have no manifest (not reassembled by a manifest-writing assembler) and no panel name this parser")
        print("  can read in assemble_manuscript.R. Reassemble them once, or see check_page_manifests.py --coverage.")
        print("  A zero-stale result below is only as good as this coverage.")

    stale = []
    suppressed = 0
    absent = []
    for (pg, pnl), a in sorted(pairs.items()):
        pgs = glob.glob(os.path.join(REPO, "figures", "figure_*", pg + ".pdf"))
        ast = [a] if os.path.exists(a) else []
        if pgs and not ast:
            absent.append((pg, pnl))
        if not pgs or not ast:
            continue
        lag = (os.path.getmtime(ast[0]) - os.path.getmtime(pgs[0])) / 60.0
        if lag > 1.0:
            # mtime is not content: suppress panels unchanged since the page was committed (a
            # byte-identical rebuild or a git checkout), and tag byte-identical-to-HEAD churn.
            if _CU is not None and _CU(ast[0], pgs[0]):
                suppressed += 1
                continue
            churn = " [byte-identical to HEAD -- timestamp churn]" if (
                _SH is not None and _SH(ast[0])) else ""
            stale.append((pg, pnl, lag, churn))
    if stale:
        print("\nSTALE -- the page is older than a panel it draws:")
        for pg, pnl, lag, churn in sorted(stale, key=lambda r: -r[2]):
            print("  %-16s draws %-46s written %.0f min later%s" % (pg, pnl, lag, churn))
    else:
        print("\nno page is older than a panel it draws")
    if absent:
        print("\nASSET ABSENT -- a manifest lists a panel file that is not here (%d); the page cannot be compared with it:" % len(absent))
        for pg, pnl in absent[:12]:
            print("  %-16s %s" % (pg, pnl))
    if suppressed:
        print("  (%d mtime-newer panel(s) SUPPRESSED: unchanged in git since the page was "
              "committed -- a rebuild to identical content, not a stale page.)" % suppressed)

    # the builder-level warning: one run, panels on several pages
    spans = []
    for f in sorted(glob.glob(os.path.join(REPO, "R", "figures", "panels_*.R"))):
        names = set(RE_SAVE_PANEL.findall(open(f).read()))
        pgs = set().union(*[panel_pages[n] for n in names if n in panel_pages]) if names else set()
        if len(pgs) > 1:
            spans.append((os.path.basename(f), sorted(pgs)))
    if spans:
        print("\nBUILDERS WHOSE PANELS SPAN SEVERAL PAGES -- running one of these dirties EVERY"
              "\npage listed, and a per-panel check will not tell you so:")
        for f, pgs in spans:
            print("  %-46s -> %s" % (f, ", ".join(pgs)))
    # headline separates pairs needing action from timestamp churn
    n_churn = sum(1 for r in stale if r[3])
    print("\nreassembly: %d stale panel-page pair(s) needing action, %d timestamp churn, "
          "%d suppressed, %d multi-page builder(s)"
          % (len(stale) - n_churn, n_churn, suppressed, len(spans)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
