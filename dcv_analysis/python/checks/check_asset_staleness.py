#!/usr/bin/env python3
"""Warn when an assembled page is OLDER than a panel it draws.

    python3 python/checks/check_asset_staleness.py

Pages and their panels are built by separate commands, so a rebuilt panel can leave a stale
page that still looks finished. This parses assemble_manuscript.R: for each figure_*() function
it collects the panel(...) calls and the .save(..., file = ...) that writes each page, resolves
the page path as .save() does (`supplement-5` -> figure_S5.pdf), and reports any page older than
a panel it draws. It also reports placed panels with no `_main` asset.
Comparing against panels (not their inputs) also catches a panel built from a stale input.
Build stage `0-stale`. Warns, never fails: an mtime is not content.
"""
from __future__ import annotations

import hashlib
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(REPO, "R", "figures", "assemble_manuscript.R")
FIGROOT = os.path.join(REPO, "figures")

FUNC = re.compile(r"^(figure_\w*)\s*<- function\(")
PANEL = re.compile(r'panel\(\s*"([^"]+)"\s*,\s*dir\s*=\s*"([^"]+)"')
# panel(file.path("manual", "<name>"), dir = ...): hand-placed microscopy images, which a
# collaborator replaces directly -- exactly when nobody reassembles the page.
PANEL_FP = re.compile(r'panel\(\s*file\.path\(\s*"([a-z0-9_]+)"\s*,\s*"([a-z0-9_]+)"\s*\)'
                      r'\s*,\s*dir\s*=\s*"([^"]+)"')
# .save( calls are found by token plus a BALANCED argument scan; a regex misses most of them
# (nested calls, quoted commas).
SAVE_TOKEN = ".save("

# Per-save panel attribution: some functions write more than one page (e.g. S3+S4, S5+S6).
# Each .save()'s panels are resolved transitively through composition variables
# (`fig <- A + B; .save(fig, ...)`), and the per-save sets are used only when together they
# account for EVERY panel the function declares; otherwise every save is checked against the
# whole set. A partial resolution would turn false positives into false negatives.
PVAR = re.compile(r'([A-Za-z_.][\w.]*)\s*<-\s*panel\(\s*"([^"]+)"\s*,\s*dir\s*=\s*"([^"]+)"')
PVAR_FP = re.compile(r'([A-Za-z_.][\w.]*)\s*<-\s*panel\(\s*file\.path\(\s*"([a-z0-9_]+)"\s*,'
                     r'\s*"([a-z0-9_]+)"\s*\)\s*,\s*dir\s*=\s*"([^"]+)"')
ASSIGN_START = re.compile(r'^\s*([A-Za-z_.][\w.]*)\s*<-\s*(.*)$')
IDENT = re.compile(r'[A-Za-z_.][\w.]*')


def _binding_maps(body: str):
    """(panel vars -> (name, dir), composition vars -> their RHS text) for one function body."""
    pv = {}
    for v, n, d in PVAR.findall(body):
        pv[v] = (n, d)
    for v, a, b, d in PVAR_FP.findall(body):
        pv[v] = (os.path.join(a, b), d)
    comp, lines_, i = {}, body.split("\n"), 0
    while i < len(lines_):
        mm = ASSIGN_START.match(lines_[i])
        if mm and mm.group(1) not in pv:
            var, rhs, j = mm.group(1), [mm.group(2)], i + 1
            # an R expression continues until the next assignment or the next .save(
            while j < len(lines_) and not ASSIGN_START.match(lines_[j]) and ".save(" not in lines_[j]:
                rhs.append(lines_[j]); j += 1
            comp[var] = "\n".join(rhs); i = j
        else:
            i += 1
    return pv, comp


def _resolve(expr: str, pv: dict, comp: dict, seen=None) -> set:
    """Panels reachable from `expr`, following composition variables transitively."""
    seen = seen or set()
    out = set()
    for ident in IDENT.findall(expr or ""):
        if ident in pv:
            out.add(pv[ident])
        elif ident in comp and ident not in seen:
            out |= _resolve(comp[ident], pv, comp, seen | {ident})
    return out


def save_calls(body: str):
    """Yield (positional-2, file=, first-positional expr, panels=[..] or None) per .save(.

    The first positional argument is what the page is composed from; `panels = c(...)`, where
    given, names the page's panels outright. Both feed the per-save attribution above.
    """
    i = 0
    while True:
        i = body.find(SAVE_TOKEN, i)
        if i == -1:
            return
        j = i + len(SAVE_TOKEN)
        depth, start, args, in_str = 1, j, [], False
        while j < len(body) and depth:
            c = body[j]
            if c == '"' and body[j - 1] != "\\":
                in_str = not in_str
            elif not in_str:
                if c == "(":
                    depth += 1
                elif c == ")":
                    depth -= 1
                    if not depth:
                        args.append(body[start:j])
                        break
                elif c == "," and depth == 1:
                    args.append(body[start:j])
                    start = j + 1
            j += 1
        i = j + 1
        if len(args) < 2:
            continue
        pos2 = args[1].strip().strip('"')
        farg = None
        for a_ in args:
            m_ = re.search(r'file\s*=\s*"([^"]+)"', a_)
            if m_:
                farg = m_.group(1)
        pnames = None
        for a_ in args:
            mp_ = re.search(r'panels\s*=\s*c\(([^)]*)\)', a_)
            if mp_:
                pnames = re.findall(r'"([^"]+)"', mp_.group(1))
        if re.fullmatch(r"[\w_]+", pos2):
            yield pos2, farg, args[0], pnames


# Git settles what mtimes cannot. A flag is SUPPRESSED when the panel is clean in git and its
# last commit is no newer than the page's (a rebuild to identical bytes or a checkout moved the
# mtime). Anything git cannot settle -- uncommitted, untracked, no git -- is still reported.
def _git(*args) -> str | None:
    """stdout of a git command in REPO, or None on any failure."""
    try:
        out = subprocess.run(("git", *args), cwd=REPO, capture_output=True, text=True, timeout=20)
    except Exception:
        return None
    return out.stdout.strip() if out.returncode == 0 else None


def same_as_head_ignoring_dates(asset: str) -> bool:
    """True when a DIRTY asset's bytes match HEAD's once PDF timestamps are removed.

    An unchanged ggplot PDF differs from its committed version only in /CreationDate, /ModDate
    and /ID, so hashing with those stripped flags timestamp-only churn without rendering.
    (Verified in both directions: identical pairs hash SAME, a changed pair hashes DIFF.)
    """
    if not asset.lower().endswith(".pdf"):
        return False
    # Only meaningful for a DIRTY asset (a clean one is trivially identical to HEAD).
    st = _git("status", "--porcelain", "--", asset)
    if st is None or st == "":
        return False
    # Read the HEAD blob as BYTES; _git() decodes to text and fails on a binary PDF.
    try:
        cur = open(asset, "rb").read()
        old_b = subprocess.run(["git", "show", "HEAD:" + os.path.relpath(asset, REPO)],
                               cwd=REPO, capture_output=True).stdout
    except OSError:
        return False

    def norm(b: bytes) -> str:
        b = re.sub(rb"/(CreationDate|ModDate)\s*\([^)]*\)", b"", b)
        b = re.sub(rb"/ID\s*\[[^\]]*\]", b"", b)
        return hashlib.md5(b).hexdigest()

    return bool(old_b) and norm(cur) == norm(old_b)


def content_unchanged(asset: str, page: str) -> bool:
    """True if the asset is clean in git and last committed no later than the page."""
    dirty = _git("status", "--porcelain", "--", asset)
    if dirty is None or dirty != "":
        return False                      # uncommitted change, or git unavailable -> report it
    a_t = _git("log", "-1", "--format=%ct", "--", asset)
    p_t = _git("log", "-1", "--format=%ct", "--", page)
    if not a_t or not p_t:
        return False                      # never committed -> report it
    return int(a_t) <= int(p_t)


def page_path(n: str, file_arg: str | None) -> str:
    """Mirror .save()'s own naming: the directory drops any `_supplement*` suffix, and a
    `supplement-5` file argument becomes `figure_S5`."""
    d = os.path.join(FIGROOT, "figure_" + re.sub(r"_supplement.*$", "", n))
    if file_arg is None:
        base = f"figure_{n}"
    elif re.fullmatch(r"supplement-\d+[a-z]?", file_arg):
        base = file_arg.replace("supplement-", "figure_S")
    else:
        base = file_arg
    return os.path.join(d, base + ".pdf")


def main() -> None:
    """Walk every figure_*() function, print findings and the number of pages checked."""
    if not os.path.exists(SRC):
        sys.exit(f"check_asset_staleness: {SRC} not found.")
    lines = open(SRC, encoding="utf-8").read().split("\n")

    # slice the file into figure_*() bodies
    bounds: list[tuple[str, int]] = []
    for i, l in enumerate(lines):
        m = FUNC.match(l)
        if m:
            bounds.append((m.group(1), i))
    bounds.append(("<eof>", len(lines)))

    findings: list[str] = []
    n_pages = 0
    n_suppressed = 0
    n_narrowed = 0
    for k in range(len(bounds) - 1):
        name, st = bounds[k]
        body = "\n".join(lines[st:bounds[k + 1][1]])
        panels = [tuple(p) for p in PANEL.findall(body)]
        panels += [(os.path.join(a, b), d) for a, b, d in PANEL_FP.findall(body)]
        if not panels:
            continue
        pv, comp = _binding_maps(body)
        name_to_dir = {n: d for n, d in panels}
        per_save, calls = [], list(save_calls(body))
        for pos2, farg, arg0, pnames in calls:
            if pnames is not None:
                got = {(n, name_to_dir[n]) for n in pnames if n in name_to_dir}
            else:
                got = _resolve(arg0, pv, comp)
            per_save.append(got)
        # THE GUARD: narrow only if the saves between them account for every declared panel.
        complete = bool(per_save) and set().union(*per_save) == set(panels)
        for (pos2, farg, _a0, _pn), got in zip(calls, per_save):
            page = page_path(pos2, farg)
            if not os.path.exists(page):
                continue
            n_pages += 1
            page_panels = sorted(got) if complete else panels
            if complete and len(got) < len(panels):
                n_narrowed += 1
            p_mtime = os.path.getmtime(page)
            newer = []
            for pname, pdir in page_panels:
                asset = os.path.join(FIGROOT, pdir, "links", pname + "_main.pdf")
                if not os.path.exists(asset):
                    # A hand-placed image has no `_main` and is often PNG-only: check the asset
                    # itself. (The no_main check below keys on `<name>.pdf`, so it is unaffected.)
                    for ext in (".png", ".pdf"):
                        cand = os.path.join(FIGROOT, pdir, "links", pname + ext)
                        if os.path.exists(cand):
                            asset = cand
                            break
                if os.path.exists(asset) and os.path.getmtime(asset) > p_mtime + 1:
                    if content_unchanged(asset, page):
                        n_suppressed += 1
                        continue
                    mins = (os.path.getmtime(asset) - p_mtime) / 60
                    note = ""
                    if same_as_head_ignoring_dates(asset):
                        note = ("  [DIRTY but byte-identical to HEAD once PDF dates are "
                                "stripped -- almost certainly timestamp churn, not a real "
                                "rebuild; confirm by rendering both to PNG]")
                    newer.append(f"{pname} (+{mins:.0f} min){note}")
            if newer:
                # Panel PNGs are gitignored, so a page can only be reassembled where its panels
                # were built; elsewhere the rebuild silently draws PANEL MISSING boxes over the
                # good page. Say so rather than prompting a destructive rebuild.
                nopng = [pn for pn, pd_ in panels
                         if not os.path.exists(os.path.join(FIGROOT, pd_, "links",
                                                            pn + "_main.png"))
                         and not os.path.exists(os.path.join(FIGROOT, pd_, "links", pn + ".png"))]
                warn = ""
                if nopng:
                    warn = (f"\n      NOT REBUILDABLE ON THIS MACHINE: {len(nopng)} of "
                            f"{len(panels)} panel(s) have no PNG here "
                            f"({', '.join(sorted(nopng)[:3])}"
                            f"{', ...' if len(nopng) > 3 else ''}). Panel PNGs are gitignored, so "
                            f"rebuild where the panels were built -- reassembling here writes "
                            f"PANEL MISSING boxes over the good page.")
                findings.append(f"{os.path.relpath(page, REPO)} is older than "
                                f"{len(newer)} panel(s) it draws:\n      "
                                + "\n      ".join(newer) + warn)

    # Second check: every PLACED panel must have a `_main` asset, else .find_panel() falls back
    # to the draft and the page draws that panel's title block.
    no_main = []
    for name, d in sorted(set(PANEL.findall("\n".join(lines)))):
        plain = os.path.join(FIGROOT, d, "links", name + ".pdf")
        main = os.path.join(FIGROOT, d, "links", name + "_main.pdf")
        if os.path.exists(plain) and not os.path.exists(main):
            no_main.append(f"{d}/{name}")
    if no_main:
        findings.append(f"{len(no_main)} PLACED panel(s) have no `_main` asset, so the page will "
                        f"draw the draft with its title block:\n      " + "\n      ".join(no_main))

    narrow_note = (f"  ({n_narrowed} page(s) checked against only the panels THEIR OWN "
                   f"`.save()` composes, because the function writes more than one page and\n   the attribution accounted for every panel it declares.)\n"
                   if n_narrowed else "")
    if not findings:
        print(f"check_asset_staleness: {n_pages} page(s) checked -- none is older than a panel "
              f"it draws, and every placed panel has its `_main`.")
        if narrow_note:
            print(narrow_note, end="")
        return

    # Always print the number of pages checked, so a shrinking coverage is visible.
    print(f"check_asset_staleness: {len(findings)} of {n_pages} page(s) checked are older "
          f"than a panel they draw.\n")
    if narrow_note:
        print(narrow_note, end="")
    if n_suppressed:
        print(f"  ({n_suppressed} mtime-newer panel(s) SUPPRESSED: unchanged in git since the "
              f"page was committed -- a rebuild to identical content, not a stale page.)\n")
    for f in findings:
        print(f"  {f}")
    print("\nReassemble those pages. WARNING ONLY: mtimes are not content -- a rebuild that "
          "changed only a stats sidecar's Date line, or a git checkout, moves an mtime without "
          "making the page wrong. Treat it as a prompt to rebuild and look.")


if __name__ == "__main__":
    main()
