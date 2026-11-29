#!/usr/bin/env python3
"""Fail when build_paper.sh runs a CONSUMER of a file whose PRODUCER no stage runs.

For each data/PROVENANCE.tsv row with an in-repo producer script: if build_paper.sh never runs that
producer but does run a script that consumes the file, the build cannot reproduce it. Committed
outputs of such producers are cached one-offs (by design, only counted); a consumed file that is
neither buildable nor tracked fails the check, because a fresh clone will not have it.
Not checked: files with no provenance row (check_provenance.py), stage ORDER (stages sit inside
`want N` blocks a static read cannot resolve), and undeclared reads.

    python3 python/checks/check_build_order.py [--warn-only]
"""
import csv
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROV = os.path.join(REPO, "data", "PROVENANCE.tsv")
BUILD = os.path.join(REPO, "build_paper.sh")

# Producer values that never run in the build: the file is external or hand-made.
EXEMPT_PRODUCERS = {
    "external": "not produced in this repo",
    "manual": "authored by hand",
}


def script_in_build(producer: str, build_text: str) -> bool:
    """True if this script (.R/.py/.sh) is invoked anywhere in build_paper.sh.

    Non-script names (figure names, "-") always return False: the `consumers` column is free text
    and substring-matching it gave false positives.
    """
    if not producer.endswith((".R", ".py", ".sh")):
        return False
    base = os.path.basename(producer)
    # a bare basename can still collide, so require it next to a runner or a path separator
    return bool(re.search(r"(^|[\s/\"'])" + re.escape(base) + r"(\s|$|[\"'])", build_text))


def main() -> int:
    warn_only = "--warn-only" in sys.argv
    if not os.path.exists(PROV):
        print(f"check_build_order: {PROV} absent -- nothing to check")
        return 0
    build_text = open(BUILD).read() if os.path.exists(BUILD) else ""
    if not build_text:
        print("check_build_order: build_paper.sh absent -- skipping")
        return 0

    gaps, checked = [], 0
    with open(PROV) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            producer = (row.get("producer") or "").strip()
            consumers = (row.get("consumers") or "").strip()
            f = (row.get("file") or "").strip()
            if not producer or not f:
                continue
            if producer.lower() in EXEMPT_PRODUCERS or not producer.endswith((".R", ".py", ".sh")):
                continue
            if not os.path.exists(os.path.join(REPO, producer)):
                continue                      # producer path is stale; check_provenance's problem
            checked += 1
            if script_in_build(producer, build_text):
                continue
            # producer is not a stage: does any script the build runs consume this file?
            consumed_by_build = any(
                script_in_build(c.strip(), build_text)
                for c in re.split(r"[,;]", consumers) if c.strip()
            )
            if consumed_by_build:
                gaps.append((f, producer, consumers))

    print(f"check_build_order: {checked} provenance rows with an in-repo producer")
    if not gaps:
        print("  no consumer in build_paper.sh depends on a producer the build never runs")
        return 0

    # Committed outputs of out-of-build producers are cached one-offs (R/process/ by design):
    # counted, not failed. The fault is a consumed file that is neither buildable nor tracked.
    tracked = set(subprocess.run(["git", "ls-files"], capture_output=True, text=True,
                                 cwd=REPO).stdout.split("\n"))
    cached = [g for g in gaps if g[0] in tracked]
    broken = [g for g in gaps if g[0] not in tracked]
    print(f"  {len(cached)} producer(s) outside the build whose output IS committed -- cached "
          f"one-offs, by design")
    if not broken:
        print("  no consumed file is both unbuildable and untracked")
        return 0
    print(f"  {len(broken)} UNBUILDABLE AND UNTRACKED -- a fresh clone has no such file:")
    for f, producer, consumers in broken:
        here = "on disk here" if os.path.exists(os.path.join(REPO, f)) else "ABSENT even here"
        print(f"    {f}   [{here}]")
        print(f"      produced by {producer}  <- NOT run by build_paper.sh")
        print(f"      consumed by {consumers}  <- IS run by build_paper.sh")
    print("  Fix by adding a stage for the producer BEFORE its consumer,")
    print("  or by committing the output if it is an expensive one-off.")
    return 0 if warn_only else 1


if __name__ == "__main__":
    sys.exit(main())
