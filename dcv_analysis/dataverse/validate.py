#!/usr/bin/env python3
"""validate.py -- check the manifest, the staging dir and the release state before upload.

Step 4 of the workflow in dataverse/README.md. Exits non-zero if any check FAILs; WARNs do
not block. Prints its COVERAGE (what it checked and what it could not) before its findings,
because a clean result from a check blind to half the rows is worse than no check
(CLAUDE.md, "the case you check first is the one that agrees with you").

  python3 dataverse/validate.py                                 # manifest + sources + ids
  python3 dataverse/validate.py --release-tag v1.0              # + Tier A at the tag
  python3 dataverse/validate.py --stage-dir DIR --release-tag v1.0   # + staged size/md5

Checks
  1. manifest: required columns, allowed tier/action/source_type values, unique deposit paths,
     DEPOSIT rows have a name and a description, no per-machine absolute paths
     (/Users/, /Volumes/, ~/) in a source, no em dashes in descriptions.
  2. every DEPOSIT row resolves. A repo file that is git-ignored and absent here, with no
     remote source, FAILS: nobody else can produce it.
  3. ids are text: in every CSV that will be deposited, each id column (named in the manifest,
     or matching root/_id patterns) has only digit strings: no 'e+', no '.0'. Parquet/feather
     id columns of float type FAIL; integer types WARN (fine for KMD's uint64 exports, but
     the README must say "read as text").
  4. Tier A tables are at a tagged commit: with --release-tag, every tracked Tier A source
     exists at the tag and the working tree equals the tag. Without it, a WARN lists the
     Tier A sources with uncommitted edits.
  5. with --stage-dir: every DEPOSIT row is in inventory.csv; every staged file's size and md5
     match the inventory (recomputed); no stray files in the stage; for gs:// sources whose
     metadata carries an md5, the staged md5 equals it.
  6. every DEPOSIT row has a documentation/<name>.md whose frontmatter md5 matches the stage.
  7. data/sources/data_sources.csv and this manifest agree: every deposit_path in the resolver's table
     names a DEPOSIT or HOLD row, and every public_url is anonymous https.
  8. every script a row names as its producer exists at this tree. A WARN: a deposit can cite a
     producer in another repo, but a path in this repo that is gone is a dangling provenance claim.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

import dvlib

FAILS, WARNS = [], []
ID_PATTERN = re.compile(r"^(root(_\d+)?|id|.*_id)$")  # whole-name match: root_id_agrees is NOT an id
DIGITS = re.compile(r"^\d+$")


def fail(msg):
    FAILS.append(msg)


def warn(msg):
    WARNS.append(msg)


def check_manifest(rows):
    req = set(dvlib.MANIFEST_FIELDS)
    seen = Counter(dvlib.deposit_path(r) for r in rows if r["action"] in ("DEPOSIT", "HOLD") and r["deposit_name"])
    for p, n in seen.items():
        if n > 1:
            fail(f"manifest: deposit path {p} appears {n} times")
    for r in rows:
        rid = r["row_id"]
        if set(r) != req:
            fail(f"{rid}: columns differ from MANIFEST_FIELDS")
        if r["tier"] not in dvlib.TIERS:
            fail(f"{rid}: tier {r['tier']!r} not in {sorted(dvlib.TIERS)}")
        if r["action"] not in dvlib.ACTIONS:
            fail(f"{rid}: action {r['action']!r} not in {sorted(dvlib.ACTIONS)}")
        if r["source_type"] not in dvlib.SOURCE_TYPES:
            fail(f"{rid}: source_type {r['source_type']!r} not in {sorted(dvlib.SOURCE_TYPES)}")
        if r["action"] == "DEPOSIT" and not (r["deposit_name"] and r["description"]):
            fail(f"{rid}: DEPOSIT row needs deposit_name and description")
        if re.search(r"(^|[\s:])(/Users/|/Volumes/|~/)", r["source"] + " " + r["source_alt"]):
            fail(f"{rid}: per-machine absolute path in source; use a local_key '<key>:<rel>' source")
        if "—" in r["description"]:
            fail(f"{rid}: em dash in description (renders badly on Dataverse)")
        if r["action"] == "DEPOSIT" and r["notes"].upper().startswith(("STALE", "DECISION")):
            fail(f"{rid}: DEPOSIT row whose notes say {r['notes'][:40]!r}")


def check_resolver(rows):
    """Check 7: the resolver's table and the manifest name the same deposit paths."""
    planned = {dvlib.deposit_path(r): r for r in rows if r["action"] in ("DEPOSIT", "HOLD") and r["deposit_name"]}
    table = dvlib.REPO / "data" / "sources" / "data_sources.csv"
    with open(table, newline="") as fh:
        sources = list(csv.DictReader(fh))
    checked = 0
    for s in sources:
        if s["deposit_path"]:
            checked += 1
            if s["deposit_path"] not in planned:
                fail(f"data_sources.csv {s['file']}: deposit_path {s['deposit_path']} is in no DEPOSIT or HOLD row")
        if s["public_url"] and not s["public_url"].startswith("https://"):
            fail(f"data_sources.csv {s['file']}: public_url must be anonymous https, got {s['public_url'][:40]}")
    in_table = {s["deposit_path"] for s in sources}
    unrouted = [r["row_id"] for path, r in planned.items()
                if r["action"] == "DEPOSIT" and r["package"] != "zip" and path not in in_table
                and r["source_type"] != "repo"]
    if unrouted:
        warn(f"{len(unrouted)} DEPOSIT rows have no row in data/sources/data_sources.csv, so their readers use a "
             f"cluster path or a key rather than the resolver: {unrouted}")
    return f"{checked} of {len(sources)} table rows carry a deposit_path"


def check_producers(rows):
    """Check 8: a repo path named as a producer exists."""
    gone = {}
    for r in rows:
        if r["action"] not in ("DEPOSIT", "HOLD"):
            continue
        for m in re.findall(r"(?<![\w/.:-])((?:R|python|o2)/[\w./-]+\.(?:R|py|sh|sbatch))", r["producer"]):
            if not (dvlib.REPO / m).exists():
                gone.setdefault(m, []).append(r["row_id"])
    for path, ids in sorted(gone.items()):
        warn(f"producer absent at this tree: {path} (rows {','.join(ids)})")
    return len(gone)


def id_columns(row, header):
    named = [c for c in row["id_columns"].split(";") if c]
    auto = [c for c in header if ID_PATTERN.search(c)]
    return [c for c in dict.fromkeys(named + auto) if c in header]


def check_ids_csv(row, path: Path, max_rows: int):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        rdr = csv.DictReader(fh)
        cols = id_columns(row, rdr.fieldnames or [])
        if not cols:
            return "no id columns"
        bad = Counter()
        example = {}
        for i, rec in enumerate(rdr):
            if i >= max_rows:
                break
            for c in cols:
                v = (rec.get(c) or "").strip()
                if v and v.upper() != "NA" and not DIGITS.match(v):
                    # Some id columns legitimately hold names (cell_type); only flag numeric-looking.
                    if re.match(r"^[\d.eE+-]+$", v):
                        bad[c] += 1
                        example.setdefault(c, v)
        for c, n in bad.items():
            fail(f"{row['row_id']}: id column {c} has {n} non-integer-text values in the first "
                 f"{max_rows} rows (e.g. {example[c]!r}); write ids as text")
        return f"{len(cols)} id cols"


def check_ids_arrow(row, path: Path):
    import pyarrow.parquet as pq
    import pyarrow.ipc as ipc
    import pyarrow as pa
    sch = pq.read_schema(str(path)) if row["format"].startswith("parquet") else ipc.open_file(str(path)).schema
    cols = id_columns(row, sch.names)
    for c in cols:
        t = sch.field(c).type
        if pa.types.is_floating(t):
            fail(f"{row['row_id']}: id column {c} is {t} in a binary file; ids lost precision")
        elif pa.types.is_integer(t):
            warn(f"{row['row_id']}: id column {c} is {t}; the README must say to read it as text")
    return f"{len(cols)} id cols"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage-dir")
    ap.add_argument("--release-tag")
    ap.add_argument("--id-rows", type=int, default=20000, help="rows read per CSV for the id check")
    ap.add_argument("--docs-dir", default=str(dvlib.DOCS))
    args = ap.parse_args()

    rows = dvlib.read_manifest()
    check_manifest(rows)
    dep = [r for r in rows if r["action"] == "DEPOSIT"]
    cover = Counter()

    cover[f"resolver: {check_resolver(rows)}"] += 1
    cover[f"producers absent: {check_producers(rows)}"] += 1

    # 2 + 3: resolution and ids
    res_by_id = {}
    for r in dep:
        res = dvlib.resolve(r, want_md5=False)
        res_by_id[r["row_id"]] = res
        cover[f"resolved:{res.status}"] += 1
        if res.status in ("MISSING", "UNKNOWN_SOURCE"):
            if r["source_type"] == "repo" and res.git == "ignored":
                fail(f"{r['row_id']}: git-ignored and absent here, no remote source ({r['source']})")
            else:
                fail(f"{r['row_id']}: source does not resolve ({res.where or r['source']}) {res.messages}")
        elif res.status == "REMOTE_UNVERIFIED":
            warn(f"{r['row_id']}: remote and unverified from here ({res.where}); check on O2/GCS")
        local = None
        if res.local_copy:
            local = Path(res.local_copy)
        elif res.status == "LOCAL" and not res.is_dir:
            # dvlib.REPO / an absolute path is that absolute path, so a mirrored gitignored file reads too
            local = dvlib.REPO / res.where
        fmt = r["format"].split(" ")[0]
        if local is None:
            cover["ids:not checked (remote)"] += 1
            continue
        try:
            if fmt in ("csv", "csv.gz"):
                check_ids_csv(r, local, args.id_rows)
                cover["ids:csv checked"] += 1
            elif fmt in ("parquet", "feather"):
                check_ids_arrow(r, local)
                cover["ids:arrow checked"] += 1
            else:
                cover[f"ids:n/a ({fmt})"] += 1
        except Exception as e:
            warn(f"{r['row_id']}: id check could not read {local.name}: {type(e).__name__}: {e}")
            cover["ids:unreadable"] += 1

    # 4: Tier A at a tag
    tier_a = [r for r in dep if r["tier"] == "A" and r["source_type"] == "repo"]
    tracked_a = [r for r in tier_a if res_by_id[r["row_id"]].git.startswith("tracked")]
    if args.release_tag:
        if not dvlib.git_tag_exists(args.release_tag):
            fail(f"release tag {args.release_tag!r} does not exist")
        else:
            for r in tracked_a:
                if not dvlib.git_at_tag(r["source"], args.release_tag):
                    fail(f"{r['row_id']}: {r['source']} is not in tag {args.release_tag}")
                elif dvlib.git_differs_from_tag(r["source"], args.release_tag):
                    fail(f"{r['row_id']}: {r['source']} differs from tag {args.release_tag} "
                         f"(stage.py stages the TAG version; this FAIL is so you know)")
        cover["tier A at tag: checked"] = len(tracked_a)
    else:
        dirty = [r["row_id"] for r in tracked_a if res_by_id[r["row_id"]].git == "tracked-dirty"]
        warn(f"no --release-tag: Tier A not checked against a tag; {len(dirty)} of "
             f"{len(tracked_a)} tracked Tier A sources have uncommitted edits: {dirty}")
    untracked_a = [r["row_id"] for r in tier_a if not res_by_id[r["row_id"]].git.startswith("tracked")]
    if untracked_a:
        warn(f"Tier A repo sources that are not tracked (cannot be pinned to a tag): {untracked_a}")

    # 5: staging
    stage = dvlib.stage_root(args.stage_dir)
    docs_dir = Path(args.docs_dir)
    if stage:
        inv = dvlib.read_inventory(stage)
        if not inv:
            fail(f"{dvlib.inventory_path(stage)} missing or empty: run stage.py")
        inv_by = {i["row_id"]: i for i in inv}
        for r in dep:
            if r["row_id"] not in inv_by:
                fail(f"{r['row_id']}: DEPOSIT row not staged")
        listed = set()
        for i in inv:
            p = stage / i["staged_path"]
            listed.add(p.resolve())
            if not p.exists():
                fail(f"{i['row_id']}: staged file missing {p}")
                continue
            if p.stat().st_size != int(i["size_bytes"]):
                fail(f"{i['row_id']}: size {p.stat().st_size} != inventory {i['size_bytes']}")
            elif dvlib.md5_file(p) != i["md5"]:
                fail(f"{i['row_id']}: md5 differs from inventory (file changed after staging)")
            res = res_by_id.get(i["row_id"])
            if res and res.kind == "gcs" and res.md5 and res.md5 != i["md5"]:
                fail(f"{i['row_id']}: staged md5 != GCS md5Hash; the bucket object moved")
        stray = [p for p in stage.rglob("*") if p.is_file() and p.resolve() not in listed
                 and p.name not in ("inventory.csv", "o2_fetch_plan.sh")]
        if stray:
            fail(f"{len(stray)} files in the stage are not in inventory.csv, e.g. {stray[0]}")
        cover["staged files checked"] = len(inv)
        # 6: docs agree with the stage
        try:
            import yaml
            for r in dep:
                d = docs_dir / f"{r['deposit_name']}.md"
                if not d.exists():
                    warn(f"{r['row_id']}: no documentation/{d.name} (run describe.py)")
                    continue
                fm = yaml.safe_load(d.read_text().split("---", 2)[1]) or {}
                inv_md5 = inv_by.get(r["row_id"], {}).get("md5")
                if inv_md5 and fm.get("md5") and fm["md5"] != inv_md5:
                    fail(f"{r['row_id']}: documentation md5 != staged md5 (re-run describe.py)")
        except ImportError:
            warn("PyYAML missing: documentation frontmatter not checked")
    else:
        cover["staging: NOT checked (no --stage-dir / DCV_DATAVERSE_STAGE)"] = 1
        missing_docs = [r["row_id"] for r in dep if not (docs_dir / f"{r['deposit_name']}.md").exists()]
        if missing_docs:
            warn(f"{len(missing_docs)} DEPOSIT rows have no documentation/*.md yet (run describe.py)")

    print("COVERAGE")
    print(f"  manifest rows: {len(rows)}  (DEPOSIT {len(dep)}, "
          f"HOLD {sum(r['action']=='HOLD' for r in rows)}, CITE {sum(r['action']=='CITE' for r in rows)}, "
          f"SKIP {sum(r['action']=='SKIP' for r in rows)}); HOLD/CITE/SKIP rows are not resolved here")
    for k, v in sorted(cover.items()):
        print(f"  {k}: {v}")
    print(f"\nFAIL ({len(FAILS)})")
    for m in FAILS:
        print("  " + m)
    print(f"\nWARN ({len(WARNS)})")
    for m in WARNS:
        print("  " + m)
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
