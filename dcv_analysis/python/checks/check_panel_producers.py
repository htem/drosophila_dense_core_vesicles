#!/usr/bin/env python3
"""Release check: every asset on a built page has a figures/panel_producers.tsv row whose producer is in the repo.

Keys are written by code (the page manifests figures/*/*.manifest.json, written by the assemblers), so a miss is a real
gap, not a sweep artefact. An asset's key is its stem: basename without extension and without a trailing `_main`.
  FAIL  an asset with no row; a row whose producer script (first token) is not TRACKED by git; a manual/ image whose
        note does not name where it came from (the word MANUAL plus a source)
  PASS  a row whose producer is "O2 cluster script <name> ..." (computed on the HMS O2 cluster; the script is not
        distributed and the committed asset is the release's copy)
  WARN  a row whose producer script never names the stem nor a prefix of it (template stems such as
        sprintf("cell_dcv_%s_fafb", ...) are matched by prefix); rows for stems no built page uses (spare rows)
    python3 python/checks/check_panel_producers.py [--warn-only]
"""
from __future__ import annotations

O2_PRODUCER = "O2 cluster script "

import csv
import glob
import json
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main() -> int:
    os.chdir(REPO)
    warn_only = "--warn-only" in sys.argv
    tracked = set(subprocess.run(["git", "ls-files"], capture_output=True, text=True).stdout.splitlines())
    rows = {r["panel"]: r for r in csv.DictReader(open("figures/panel_producers.tsv"), delimiter="\t")}
    stems = {}
    for m in sorted(glob.glob("figures/*/*.manifest.json")):
        d = json.load(open(m))
        for a in d["assets"]:
            s = re.sub(r"_main$", "", os.path.splitext(os.path.basename(a))[0])
            stems.setdefault(s, set()).add(os.path.basename(d["page"]))
    fail, warn = [], []
    for s in sorted(stems):
        r = rows.get(s)
        if r is None:
            fail.append(f"no row: {s} ({', '.join(sorted(stems[s]))})")
            continue
        prod = (r.get("producer") or "").strip()
        note = r.get("note") or ""
        first = prod.split(";")[0].split()[0] if prod else ""
        if prod.startswith(O2_PRODUCER):
            continue                      # built on O2; the script is not distributed (README, "Layout")
        if "manual/" in prod:
            if "MANUAL" not in note.upper() or len(note) < 30:
                fail.append(f"manual image without a named source: {s} ({prod})")
            continue
        if not first.endswith((".R", ".py", ".sh")):
            fail.append(f"producer is not a script: {s} -> {prod!r}")
            continue
        if first not in tracked:
            fail.append(f"producer not tracked: {s} -> {first}")
            continue
        text = open(first, encoding="utf-8", errors="ignore").read()
        parts = s.split("_")
        if s not in text and not any("_".join(parts[:k]) in text for k in range(len(parts) - 1, 1, -1)):
            warn.append(f"producer never names the stem or a prefix of it: {s} -> {first}")
    spare = sorted(set(rows) - set(stems))
    for w in warn:
        print("WARN ", w)
    if spare:
        print(f"NOTE  {len(spare)} row(s) for stems no built page uses (spare or retired; not a failure).")
    for f in fail:
        print("FAIL ", f)
    print(f"panel producers: {len(stems)} built assets, {len(fail)} failure(s), {len(warn)} warning(s)")
    return 0 if (warn_only or not fail) else 1


if __name__ == "__main__":
    sys.exit(main())
