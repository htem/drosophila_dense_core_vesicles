#!/usr/bin/env python3
"""Fail the build when a tracked figure input has no row in data/PROVENANCE.tsv.

Provenance is DECLARED, not inferred: grepping for producers both misses constructed filenames and
invents matches on shared prefixes. PROVENANCE.tsv has one row per tracked file a figure or
numbers.R reads (file, producer, confidence, consumers, note). Build stage 0.
  FAIL  a tracked data/ file read by an R builder (R/figures, R/text) with no row.
  WARN  python-only inputs (python/) with no row; undeclared tracked data/derived/ inputs;
        untracked inputs in figures/*/links/ (must be declared, not committed); rows with
        UNKNOWN/CONFIRM confidence; rows whose producer script is no longer in the tree (unless
        the note says RETIRED/DECOMMISSIONED); rows whose path has moved or is absent.
A file is "read by a builder" if a builder names its basename with a left boundary; check_*.py
files are not builders.
A row whose path ends in "/" declares every file under that directory (one row per run-output dir).

    python3 python/checks/check_provenance.py          # warn on debts, fail on unrecorded files
    python3 python/checks/check_provenance.py --strict  # also fail on UNKNOWN/CONFIRM
"""

from __future__ import annotations

import os
import glob
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MANIFEST = os.path.join(REPO, "data", "PROVENANCE.tsv")
DATA_RE = re.compile(r"\.(csv|csv\.gz|tsv|json|parquet|feather|rds|rda|xlsx|h5ad)$")


def sh(cmd: str) -> str:
    return subprocess.run(cmd, shell=True, cwd=REPO, capture_output=True, text=True).stdout


# Where figure builders live (the python dirs hold the figure-5 family's builders).
BUILDER_DIRS = [("R/figures/ R/text/", "*.R"),
                ("python/", "*.py")]


# Match the basename with a left boundary, so "fafb_vesicle_class_profiles.csv" does not count as
# naming "vesicle_class_profiles.csv". Not the full path: builders often construct it with
# os.path.join, so it never appears as a literal.
_NAME_CHAR = "[A-Za-z0-9_.-]"


def _is_checker(path: str) -> bool:
    """True for check_*.py: a checker is not a builder, so paths it mentions are not figure inputs."""
    return os.path.basename(path).startswith("check_")


def _names_this_file(paths: list[str], base: str) -> bool:
    """True if any of `paths` mentions `base` as a whole filename, not as a name's tail."""
    pat = re.compile("(?<!%s)%s" % (_NAME_CHAR, re.escape(base)))
    for p in paths:
        try:
            with open(p, encoding="utf-8", errors="ignore") as fh:
                if pat.search(fh.read()):
                    return True
        except OSError:
            continue
    return False


def tracked_figure_inputs(root: str = "data/") -> tuple[set[str], set[str]]:
    """(all_inputs, python_only): tracked data files under `root` that a figure builder names.

    Python-only inputs are split out because an undeclared one is a loud debt, not a failure (the
    backlog is written row by row by tracing producers, never by grepping for them).
    """
    files = [f for f in sh(f"git ls-files {root}").split("\n") if f.strip() and DATA_RE.search(f)]
    # Exclude the manifest itself. Compare repo-relative paths: MANIFEST is absolute, git
    # ls-files is relative, and comparing the two forms silently matches nothing.
    _manifest_rel = os.path.relpath(MANIFEST, REPO)
    files = [f for f in files if os.path.normpath(f) != os.path.normpath(_manifest_rel)]
    out, py_only = set(), set()
    for f in files:
        base = os.path.basename(f)
        found = []
        for dirs, inc in BUILDER_DIRS:
            # -F: the basename is a literal, not a pattern. A '.' in a regex would match anything.
            hits = sh(f"grep -rlF '{base}' {dirs} --include='{inc}' 2>/dev/null").strip()
            paths = [h for h in hits.split("\n") if h.strip() and not _is_checker(h)]
            if paths and _names_this_file(paths, base):
                found.append(inc)
        if found:
            out.add(f)
            if found == ["*.py"]:
                py_only.add(f)
    return out, py_only


def untracked_figure_dir_inputs():
    """[(path, bytes)] for gitignored data files in figures/*/links/ that an R builder names.

    Such caches are untracked by design, so the contract is a declared origin (a PROVENANCE.tsv
    row naming the writer, or an external note), not a commit. Reported as a debt.
    """
    out = []
    for d in sorted(glob.glob(os.path.join(REPO, "figures", "*", "links"))):
        for f in sorted(os.listdir(d)):
            if not DATA_RE.search(f):
                continue
            full = os.path.join(d, f)
            rel = os.path.relpath(full, REPO)
            if subprocess.run(["git", "check-ignore", "-q", rel], cwd=REPO).returncode != 0:
                continue                      # tracked: the normal contract applies elsewhere
            if not sh(f"grep -rlF '{f}' R/figures/ R/text/ --include='*.R' 2>/dev/null").strip():
                continue                      # nothing reads it; it is spare, not an input
            size = os.path.getsize(full)
            out.append((rel, size))
    return out


def main() -> int:
    strict = "--strict" in sys.argv
    if not os.path.exists(MANIFEST):
        print(f"FAIL: {MANIFEST} is missing. Every tracked figure input must be declared.")
        return 1

    rows, debts, declared = {}, [], []
    with open(MANIFEST) as fh:
        header = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            path, producer, confidence = parts[0], parts[1], parts[2]
            rows[path] = confidence
            # keep the note: it is the only way to tell a RETIRED producer from a LOST one
            declared.append((path, producer, " ".join(parts[3:]).upper()))
            if confidence in ("UNKNOWN", "") or confidence.startswith("prefix"):
                debts.append((path, confidence, producer))

    # A row whose path ends in "/" declares every file under that directory (the per-run output dirs such as
    # data/derived/slnv_packets/ carry one row for the run; release audit 2026-11-14).
    dir_rows = tuple(p for p in rows if p.endswith("/"))
    def declared_path(f):
        return f in rows or (bool(dir_rows) and f.startswith(dir_rows))

    actual, py_only = tracked_figure_inputs()
    undeclared_all = {f for f in actual if not declared_path(f)}
    undeclared = sorted(undeclared_all - py_only)          # R-side: hard contract, unchanged
    py_debt = sorted(undeclared_all & py_only)             # python-side: loud debt
    stale = sorted(set(rows) - actual)

    if stale:
        print(f"NOTE: {len(stale)} manifest row(s) name a file this checker cannot see a reader "
              f"for:")
        for s in stale[:10]:
            print(f"    {s}")
        print("    DO NOT READ THIS AS 'nothing uses it': a 10-of-10 sample of the list were all\n"
              "    live.\n"
              "    The condition is narrower than it sounds: a row lands here unless the file is\n"
              "    BOTH `git ls-files data/`-TRACKED and named from R/figures, R/text\n"
              "    or python/. So two kinds of live file appear:\n"
              "      * UNTRACKED but read -- data/banc/banc_888_metrics.feather is gitignored and\n"
              "        read by panels_dcv_metric_correlations.R.\n"
              "      * read only from R/process/ or R/analysis/, which BUILDER_DIRS omits --\n"
              "        data/derived/clusters/banc_neuron_clusters.csv is read by R/process/cluster_names.R.\n"
              "    Not a failure. Before dropping a row, grep the stem across R/ and python/ --\n"
              "    and drop it only if the FILE is genuinely gone, which is what the row tracks.\n")

    # Declared producers that are no longer in the tree (the row still reads as verified).
    gone, retired = [], []
    for p, prod, rest in declared:
        prod = (prod or "").strip()
        if not prod or prod in ("-", "external", "EXTERNAL", "unknown", "UNKNOWN"):
            continue                      # external data and recorded debts are not this check's
        first = prod.split(";")[0].split()[0].strip()
        if first.endswith((".R", ".py", ".sh")) and not os.path.exists(os.path.join(REPO, first)):
            # retired (note says so: leave alone) vs lost (recover from git history)
            (retired if "RETIRED" in rest or "DECOMMISSION" in rest else gone).append((p, first))
    if retired:
        print(f"NOTE: {len(retired)} row(s) name a producer that is gone ON PURPOSE (the row says "
              f"RETIRED/DECOMMISSIONED):")
        for p, first in retired:
            print(f"    {first}\n        was the producer of {p}")
        print("    Not a debt and not a recovery job -- left listed so the absence stays "
              "explained rather than\n    resurfacing as a mystery. Drop the row if the file "
              "itself goes.\n")
    if gone:
        print(f"WARNING: {len(gone)} row(s) name a producer that is NOT IN THE TREE, with nothing "
              f"in the row explaining why. The row reads as verified and is not:")
        for p, first in gone:
            print(f"    {first}\n        declared producer of {p}")
        print("    Recover it before rebuilding rather than writing a new one -- the old builder "
              "is where the\n    current file's shape was decided, including anything it "
              "aggregated away. Route:\n"
              "      git log --all --full-history --format=%H -- <path>   # --full-history is "
              "required\n      git show <that>^:<path>\n"
              "    If it was retired ON PURPOSE, say RETIRED in the row and it moves to the NOTE "
              "above instead.\n")

    if debts:
        print(f"WARNING: {len(debts)} recorded provenance debt(s) -- "
              f"a figure input whose producer is unconfirmed or unknown:")
        for p, c, prod in debts:
            print(f"    {c:<24} {p}" + (f"  (candidate: {prod})" if prod else ""))
        print("    These are DEBTS, not mysteries: write the producer, or record in `note` that "
              "the input is genuinely external and where it came from.\n")

    if py_debt:
        print(f"WARNING: {len(py_debt)} tracked input(s) of the PYTHON figure builders have no "
              f"row in data/PROVENANCE.tsv.")
        print("    NB THIS CHECK CANNOT TELL A WRITER FROM A READER (2026-09-22). It scans the "
              "python builders for")
        print("    the names of tracked data files, and a producer's own `OUT = .../foo.csv` is "
              "a mention like any")
        print("    other -- so a table PRODUCED here and read by nothing is reported as an "
              "undeclared figure INPUT.")
        print("    It still wants a row, but 'input' is then the wrong word and `consumers` is "
              "correctly empty; do")
        print("    not hunt for a reader that does not exist. Worked example: "
              "data/derived/single_cell/trio_np_conjunction_rates.csv")
        print("    These were INVISIBLE to this check until 2026-08-31 -- it only grepped "
              "R/figures and R/text,")
        print("    so the figures built by python scripts were wholly exempt")
        print("    while the build printed 'provenance OK'. This is a REAL DEBT, not a pass: "
              "each row must be")
        print("    written by tracing the artefact to the script that produced it, never by "
              "grepping for a name.")
        for u in py_debt:
            print(f"    {u}")
        print()

    # data/derived/ inputs: same contract as data/, reported as a debt rather than a failure while the
    # backlog is written row by row.
    rev_r, rev_py = tracked_figure_inputs("data/derived/")
    rev_undeclared = sorted(f for f in (rev_r | rev_py) if not declared_path(f))
    if rev_undeclared:
        n_r = sum(1 for f in rev_undeclared if f in rev_r)
        print(f"WARNING: {len(rev_undeclared)} tracked data/derived/ input(s) have no row in "
              f"data/PROVENANCE.tsv ({n_r} read by R builders, "
              f"{len(rev_undeclared) - n_r} python-only).")
        print("    A figure input with no producer row cannot be rebuilt from this repository.")
        print("    Write a row as each is touched; do not bulk-fill them by grepping for a "
              "producer.")
        for u in rev_undeclared[:15]:
            print(f"    {u}")
        if len(rev_undeclared) > 15:
            print(f"    ... and {len(rev_undeclared) - 15} more")
        print()

    fig_dir = [(f, sz) for f, sz in untracked_figure_dir_inputs() if not declared_path(f)]
    if fig_dir:
        tot = sum(sz for _, sz in fig_dir) / 1e6
        print(f"WARNING: {len(fig_dir)} UNTRACKED figure input(s) beside the panels have no row "
              f"in data/PROVENANCE.tsv ({tot:.0f} MB).")
        print("    Invisible to the check above, which scans `git ls-files data/` -- these fail "
              "BOTH halves of that")
        print("    filter, being outside data/ AND untracked. A figure that reads one of these "
              "cannot be rebuilt by")
        print("    anyone who does not already hold the file.")
        print("    The fix is NOT to commit them: large regenerable caches belong in .gitignore. "
              "It is to declare an")
        print("    origin -- the script that writes it, or an external note with enough detail "
              "to regenerate.")
        for f, sz in fig_dir:
            print(f"    {sz / 1e6:8.0f} MB  {f}")
        print()

    if undeclared:
        print(f"FAIL: {len(undeclared)} tracked figure input(s) have NO row in data/PROVENANCE.tsv:")
        for u in undeclared:
            print(f"    {u}")
        print("\n    Add a row: file, producer, confidence, consumers, note.")
        print("    If it is external (a collaborator's pipeline, a published atlas), say so in")
        print("    `note` with enough detail to fetch it again -- that counts as provenance.")
        return 1

    # Rows whose path does not exist: MOVED (the basename exists exactly once elsewhere, so the
    # row is stale) or absent (often an O2-side artefact). Reported, never failed; gs:// and /n/
    # paths are skipped. Paths are tested relative to the current directory: run from repo root.
    stale, gone = [], []
    for _p in sorted(rows):
        if _p.startswith(("gs://", "/n/")) or os.path.exists(_p):
            continue
        _base = os.path.basename(_p)
        _hits = [os.path.join(r, f) for d in ("figures", "data")
                 for r, _, fs in os.walk(d) for f in fs if f == _base]
        (stale if len(_hits) == 1 else gone).append((_p, _hits[0] if len(_hits) == 1 else None))
    if stale:
        print(f"\n  {len(stale)} row(s) name a path that MOVED -- the file exists elsewhere, so the "
              "row is stale, not the artefact:")
        for _p, _h in stale[:12]:
            print(f"      {_p}\n        -> {_h}")
        if len(stale) > 12:
            print(f"      ... and {len(stale) - 12} more")
    if gone:
        print(f"\n  {len(gone)} row(s) name a path that is absent and found nowhere. Usually an "
              "O2-side artefact not synced here, which is why this is a report and not a failure.")

    # the headline must not read "clean" while debts stand
    n_debt = len(debts) + len(py_debt) + len(rev_undeclared)
    print(f"provenance: {len(actual)} figure input(s) declared"
          + (f", {n_debt} DEBT(S) OUTSTANDING ({len(py_debt)} python-side, "
             f"{len(rev_undeclared)} data/derived/, undeclared)"
             if n_debt else " -- clean"))
    if strict and (debts or py_debt or rev_undeclared):
        print("--strict: failing on outstanding debts.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
