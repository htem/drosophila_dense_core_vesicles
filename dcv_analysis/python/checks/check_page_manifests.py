#!/usr/bin/env python3
"""Warn when a page's panels have CHANGED since the page was assembled from them.

    python3 python/checks/check_page_manifests.py            # verify
    python3 python/checks/check_page_manifests.py --coverage # verify, and list every page's status

Covers pages check_asset_staleness.py cannot see: python-assembled pages and R pages that place
panels with `panel_group()`. Each assembler writes `<page>.manifest.json` (asset -> md5) as it draws
(python: panel_utils.write_page_manifest; R: .save()/.find_panel()), because only the assembler knows
which assets it read. Content hashes, not mtimes: a no-op rebuild moves an mtime without changing a
pixel.
A finding = an asset now hashes differently -> reassemble with the assembler the manifest names.
A TRACKED asset travels with the manifest, so for it there is no other machine's build to allow for:
a tracked asset whose md5 is not the recorded one, or that is absent, is a finding whatever its mtime.
A placed asset git does NOT track is a finding too: no clone can reproduce or check that page (track
the file with an exact-path `!` line in .gitignore, in the commit that carries the page).
Reported as coverage, not findings (UNTRACKED assets only):
  * no manifest yet (the page has not been reassembled by a manifest-writing assembler);
  * assets absent here (panel PNGs are gitignored, so a page built elsewhere cannot be verified);
  * CROSS-MACHINE VINTAGE: an untracked asset that differs but PREDATES the page. The tracked
    manifest travels between machines while the gitignored PNGs do not, so this machine holds its
    own build. The mtime only EXCLUDES such impossible debts; findings are still decided by content.
A changed assembler source (python manifests only) is reported separately as a weaker signal.
Warns, never fails.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import datetime
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGROOT = os.path.join(REPO, "figures")


def md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pages() -> list[str]:
    """Every assembled page in the tree, so the denominator is the tree and not a source file."""
    return sorted(glob.glob(os.path.join(FIGROOT, "figure_*", "figure_*.pdf")))


# Pages placed with `panel_group()`, which python/checks/check_reassembly.py cannot see. Which of them
# lacks a manifest is computed below.
PANEL_GROUP_PAGES = {"figure_S2"}   # S20 is python-assembled; the parked vignettes page also uses panel_group()


# Allowance for clock skew between machines: an asset must predate the page by more than this
# to count as cross-machine vintage. Real reassembly debts arise minutes to days later.
_SKEW_S = 300


def _page_time(man):
    """The manifest's `written` stamp as epoch seconds, or None if unreadable.

    None makes every content mismatch a finding (the safe direction).
    """
    raw = man.get("written")
    if not isinstance(raw, str):
        return None
    try:
        return datetime.datetime.fromisoformat(raw).timestamp()
    except ValueError:
        return None


def git_tracked():
    """Tracked files under figures/, or None, with a warning, when git cannot say (no git, not a checkout)."""
    import subprocess
    try:
        r = subprocess.run(["git", "-C", REPO, "ls-files", "figures"], capture_output=True, text=True)
        err = r.stderr.strip() if r.returncode else ""
    except OSError as exc:
        r, err = None, str(exc)
    if r is None or r.returncode:
        print(f"WARNING: `git ls-files` FAILED ({err or 'no message'}), so which assets are tracked is UNKNOWN: untracked "
              f"assets are NOT reported, an absent asset counts as built elsewhere, and every changed asset is a finding.")
        return None
    return set(r.stdout.split("\n"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--coverage", action="store_true",
                    help="list every page and its status, not only the findings")
    A = ap.parse_args()

    findings: list[str] = []
    src_findings: list[str] = []
    # Assets git does not track: the manifest can only say the page matches THIS machine's file, never that the file is the
    # current build (Figure 2 A, 2026-12-07: a panel PNG cloned from an older worktree was assembled and "verified").
    tracked = git_tracked()
    local_only: list[str] = []
    rows: list[tuple[str, str, str]] = []      # (page, status, detail)
    n_verified = n_nomanifest = n_partial = 0
    n_vintage = 0
    vintage_findings = []

    for page in pages():
        rel = os.path.relpath(page, REPO)
        man_path = page[: -len(".pdf")] + ".manifest.json"
        if not os.path.exists(man_path):
            n_nomanifest += 1
            rows.append((rel, "no manifest", "not reassembled since this check existed"))
            continue
        try:
            man = json.load(open(man_path))
        except (OSError, ValueError) as exc:
            rows.append((rel, "UNREADABLE", f"{man_path}: {exc}"))
            findings.append(f"{rel}: its manifest cannot be read ({exc}). Reassemble the page.")
            continue
        moved, absent, vintage, gone = [], [], [], []
        ptime = _page_time(man)
        for arel, h in man.get("assets", {}).items():
            apath = os.path.join(REPO, arel)
            is_tracked = tracked is not None and arel in tracked     # git unknown: nothing is called tracked or local-only
            if tracked is not None and not is_tracked:
                local_only.append(f"{rel}: {arel}")
            if not os.path.exists(apath):
                (gone if is_tracked else absent).append(arel)
            elif md5(apath) != h:
                # content decides that it differs; mtime only decides whether it can be a debt, and only for an
                # UNTRACKED asset: a tracked one is the file the manifest was committed with, on every machine
                if tracked is not None and not is_tracked and ptime is not None and os.path.getmtime(apath) < ptime - _SKEW_S:
                    vintage.append(arel)
                else:
                    moved.append(arel)
        n_assets = len(man.get("assets", {}))
        # Assembler source changed: a layout can move with every panel unchanged. Kept separate
        # because even a comment edit triggers it. Only manifests that declare `assembler_src`
        # are checked; R manifests record a builder-function body hash instead (hashing the
        # whole of assemble_manuscript.R would flag every R page on any edit), which needs R.
        asrc, amd5 = man.get("assembler_src"), man.get("assembler_md5")
        if asrc and not os.path.exists(os.path.join(REPO, asrc)):
            # a check that silently stops applying is worse than one that fails
            src_findings.append(
                f"{rel} names assembler_src {asrc}, which does NOT EXIST (renamed or deleted?), so "
                f"its layout cannot be checked. Re-run the page's current assembler, or point "
                f"assembler_src at the file's new path.")
        src_moved = bool(asrc and amd5 and os.path.exists(os.path.join(REPO, asrc))
                         and md5(os.path.join(REPO, asrc)) != amd5)
        if src_moved:
            src_findings.append(
                f"{rel} was assembled by a version of {asrc} that has since changed "
                f"({man.get('assembler', '?')}, page written {man.get('written', '?')}). Its "
                f"panels are unchanged, so this is a LAYOUT question: re-run that assembler and "
                f"compare the PNG -- byte-identical means the edit was cosmetic.")
        if gone:
            findings.append(
                f"{rel} was assembled from {len(gone)} TRACKED asset(s) that are ABSENT from this checkout:"
                "\n      " + "\n      ".join(sorted(gone))
                + "\n      -> restore them (git checkout -- <file>); the page cannot be reproduced without them.")
            if not moved:
                rows.append((rel, "STALE", f"{len(gone)} of {n_assets} tracked assets absent"))
        if moved:
            findings.append(
                f"{rel} was assembled from {len(moved)} panel(s) that have CHANGED since "
                f"(assembler: {man.get('assembler', '?')}, page written {man.get('written', '?')}):"
                "\n      " + "\n      ".join(sorted(moved))
                + "\n      -> rebuild the page with that assembler, in the same commit.")
            rows.append((rel, "STALE", f"{len(moved)} of {n_assets} assets changed"))
        elif gone:
            pass
        elif vintage:
            n_vintage += 1
            vintage_findings.append(
                f"{rel}: {len(vintage)} asset(s) differ but PREDATE the page (written "
                f"{man.get('written', '?')}), so they cannot be a reassembly debt -- this "
                f"machine holds its own build of a gitignored panel:"
                "\n      " + "\n      ".join(sorted(vintage)))
            rows.append((rel, "cross-machine vintage",
                         f"{len(vintage)} of {n_assets} assets differ but predate the page"))
        elif absent:
            n_partial += 1
            rows.append((rel, "partly checkable",
                         f"{len(absent)} of {n_assets} assets absent here (gitignored PNGs "
                         f"-- assembled on another machine)"))
        else:
            n_verified += 1
            rows.append((rel, "verified", f"{n_assets} assets, all unchanged"))

    if local_only:
        findings.append(
            f"{len(local_only)} placed asset(s) are NOT TRACKED in git, so no clone can reproduce or check their page, and this "
            f"machine's check is against a local file only (Figure 2 A, 2026-12-07). Rebuild each from the current code (never "
            f"copy it from another checkout), then track it with an exact-path `!` line in .gitignore:"
            "\n      " + "\n      ".join(local_only))
    total = len(rows)
    print(f"check_page_manifests: {total} page(s) in figures/ -- {n_verified} verified against "
          f"their manifest, {n_partial} partly checkable here, "
          + (f"{n_vintage} with cross-machine panel vintages, " if n_vintage else "")
          + f"{n_nomanifest} with no manifest "
          f"yet, {len(findings)} finding(s) in {len({r for r, st, _ in rows if st in ('STALE', 'UNREADABLE')})} stale page(s)"
          + (f", {len(src_findings)} assembler-source change(s)." if src_findings else "."))
    # findings first; the full inventory only with --coverage
    if findings:
        print()
        for f in findings:
            print(f"  {f}")
    if vintage_findings:
        print(f"\n  {len(vintage_findings)} page(s) hold a DIFFERENT BUILD of a gitignored panel "
              f"than the machine that assembled them -- NOT a reassembly debt, because the "
              f"asset predates the page:")
        for f in vintage_findings:
            print(f"    {f}")
    if src_findings:
        print(f"\n  {len(src_findings)} page(s) drawn by an assembler whose SOURCE has since "
              f"changed -- weaker than a panel finding, and a cosmetic edit produces it:")
        for f in src_findings:
            print(f"    {f}")
    if A.coverage:
        print()
        for rel, status, detail in rows:
            print(f"  {status:<18} {rel}  ({detail})")
        print("\nWARNING ONLY. A finding is a CONTENT change, not an mtime, so it is not an "
              "mtime phantom -- but check the panel before reassembling: `links/*.png` "
              "is gitignored, so a page can only be assembled where its panels were built.")
    if n_nomanifest:
        # pages seen by neither check: panel_group() pages with no manifest (computed, not typed)
        blind = sorted(r for r, st, _ in rows
                       if st == "no manifest"
                       and os.path.splitext(os.path.basename(r))[0] in PANEL_GROUP_PAGES)
        print(f"\n  {n_nomanifest} page(s) carry no manifest and are therefore UNCHECKED here. "
              f"A manifest is written the next time that page's assembler runs; the R-assembled "
              f"pages are covered by python/checks/check_asset_staleness.py in the meantime"
              + (f", except {' / '.join(blind)}, which neither check can see (they place panels "
                 f"with `panel_group()` and so are invisible to that checker's regex too)."
                 if blind else
                 ". Every `panel_group()` page -- the ones that checker's regex cannot see -- now "
                 "carries a manifest, so none is currently outside both checks."))


if __name__ == "__main__":
    main()
