#!/usr/bin/env python3
"""revise.py -- change files already in a Dataverse draft: rename, re-describe, replace, remove. DRY RUN unless --execute.

upload.py adds what is missing from the draft. This script does the rest of a new version of a published deposit,
from a plan table (tab-separated, one row per file of the next version) with the columns

  directory_label  file_name  new_file_name  action  description  md5

`file_name` is the file's name in the draft now; `new_file_name` (optional) is the name it takes; `action` is keep,
replace, remove or add (add rows are upload.py's and are skipped here); `description` is the full text to post;
`md5` is the md5 of the bytes the next version holds (checked by --verify, and for a replace against the staged file).

  python3 dataverse/revise.py PLAN --relabel                    # names, folders and descriptions of kept and replaced files
  python3 dataverse/revise.py PLAN --replace --stage-dir DIR    # new bytes for `replace` rows, from DIR/<directory_label>/<name>
  python3 dataverse/revise.py PLAN --remove                     # delete `remove` rows from the draft
  python3 dataverse/revise.py PLAN --verify                     # the draft against the plan: names, md5s, descriptions
  ... --only NAME[,NAME]   restrict to these file names;   --execute   send the requests

Order for a new version: --relabel, --replace, upload.py (adds), --remove, --verify. Nothing here publishes.
A relabel changes metadata only. A replace sends the bytes direct to S3 and registers them on the old file with
forceReplace, so a zip stays a zip. A removed file stays in the published versions that hold it. Token and server as
upload.py (DATAVERSE_API_TOKEN or ~/.dataverse_api_key; DATAVERSE_PERSISTENT_ID or --persistent-id).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import dvlib
from dvlib import log, human
from upload import Client, UA, s3_put, s3_json, token

ACTIONS = ("keep", "replace", "remove", "add")
HEX32 = re.compile(r"[0-9a-f]{32}")   # an md5; anything else in the column means "not known yet"


def read_plan(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = {"directory_label", "file_name", "new_file_name", "action", "description", "md5"}
    if rows and need - set(rows[0]):
        sys.exit(f"{path}: missing column(s) {sorted(need - set(rows[0]))}")
    bad = sorted({r["action"] for r in rows} - set(ACTIONS))
    if bad:
        sys.exit(f"{path}: unknown action(s) {bad}; use {ACTIONS}")
    return rows


def live_files(cl: Client, pid: str) -> dict[str, dict]:
    """{directoryLabel/label: id, md5, size, description, categories} of the draft."""
    js = cl.curl("GET", f"/api/datasets/:persistentId/?persistentId={cl.pid_q(pid)}")
    if js.get("status") != "OK":
        raise RuntimeError(f"cannot read dataset {pid}: {js.get('message')}")
    out = {}
    for f in js["data"]["latestVersion"].get("files", []):
        df = f["dataFile"]
        name = f.get("label") or df["filename"]
        out[f"{f.get('directoryLabel', '')}/{name}".lstrip("/")] = {
            "id": df["id"], "md5": df.get("md5") or (df.get("checksum") or {}).get("value", ""),
            "size": df.get("filesize"), "description": f.get("description") or df.get("description") or "",
            "categories": f.get("categories") or []}
    return out


def key(row: dict, new: bool = False) -> str:
    name = (row["new_file_name"] or row["file_name"]) if new else row["file_name"]
    return f"{row['directory_label']}/{name}".lstrip("/")


def post_json(cl: Client, path: str, body: dict) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(body, tf)
        jp = tf.name
    try:
        return cl.curl("POST", path, "-F", f"jsonData=<{jp}")
    finally:
        Path(jp).unlink(missing_ok=True)


def post_metadata(cl: Client, file_id, body: dict) -> str:
    """POST /api/files/ID/metadata. Its reply is a sentence, not JSON, so it is returned as text."""
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(body, tf)
        jp = tf.name
    try:
        out = subprocess.run(["curl", "-sS", "-A", UA, "-H", f"@{cl.hdr}", "-X", "POST", "-F", f"jsonData=<{jp}",
                              f"{cl.server}/api/files/{file_id}/metadata"], capture_output=True, text=True)
    finally:
        Path(jp).unlink(missing_ok=True)
    if out.returncode != 0 or '"status":"ERROR"' in out.stdout.replace(" ", ""):
        raise RuntimeError(f"metadata edit failed for file {file_id}: {(out.stderr or out.stdout)[:300]}")
    return out.stdout


def categories(row: dict, have: dict) -> list[str]:
    return have["categories"] or (["Documentation"] if row["file_name"].endswith(".md") else ["Data"])


def relabel(cl, live, rows, execute) -> int:
    n = 0
    for r in rows:
        if r["action"] not in ("keep", "replace"):
            continue
        have = live.get(key(r)) or live.get(key(r, new=True))
        if not have:
            log(f"  ! NOT IN DRAFT: {key(r)}")
            continue
        new_name = r["new_file_name"] or r["file_name"]
        named = key(r, new=True) in live
        if named and have["description"] == r["description"]:
            continue
        n += 1
        what = ("" if named else f"name -> {new_name}; ") + ("" if have["description"] == r["description"] else "description")
        log(f"  {'->' if execute else '[dry-run]'} relabel {key(r)} (file id {have['id']}): {what}")
        if execute:
            # every field is sent: the endpoint clears what a request leaves out
            post_metadata(cl, have["id"], {"label": new_name, "description": r["description"],
                                           "directoryLabel": r["directory_label"],
                                           "categories": categories(r, have), "restrict": False})
    return n


def replace(cl, pid, live, rows, stage: Path, execute) -> int:
    n = 0
    for r in rows:
        if r["action"] != "replace":
            continue
        have = live.get(key(r, new=True)) or live.get(key(r))
        p = stage / r["directory_label"] / (r["new_file_name"] or r["file_name"])
        if not have:
            log(f"  ! NOT IN DRAFT: {key(r)}")
            continue
        if not p.is_file():
            log(f"  ! NOT STAGED: {p}")
            continue
        md5 = dvlib.md5_file(p)
        if HEX32.fullmatch(r["md5"]) and r["md5"] != md5:
            raise SystemExit(f"{p}: md5 {md5} is not the plan's {r['md5']}; re-stage it or correct the plan")
        if have["md5"] == md5:
            log(f"  = {key(r, new=True)} already holds these bytes")
            continue
        n += 1
        log(f"  {'->' if execute else '[dry-run]'} replace {key(r, new=True)} (file id {have['id']}): "
            f"{human(have['size'])} -> {human(p.stat().st_size)}")
        if execute:
            item = {"deposit_name": p.name, "deposit_dir": r["directory_label"], "description": r["description"],
                    "categories": ";".join(categories(r, have)), "md5": md5, "content_type": dvlib.content_type(p.name)}
            body = {**s3_json(item, s3_put(cl, pid, p)), "forceReplace": True}
            js = post_json(cl, f"/api/files/{have['id']}/replace", body)
            if js.get("status") != "OK":
                raise RuntimeError(f"replace failed for {key(r)}: {js.get('message')}")
    return n


def remove(cl, live, rows, execute) -> int:
    n = 0
    for r in rows:
        if r["action"] != "remove":
            continue
        have = live.get(key(r))
        if not have:
            log(f"  = {key(r)} is not in the draft")
            continue
        n += 1
        log(f"  {'->' if execute else '[dry-run]'} remove {key(r)} (file id {have['id']}, {human(have['size'])})")
        if execute:
            js = cl.curl("DELETE", f"/api/files/{have['id']}")
            if js.get("status") != "OK":
                raise RuntimeError(f"delete failed for {key(r)}: {js.get('message')}")
    return n


def verify(live, rows, only=None) -> int:
    """Compare the draft with the plan. `only` restricts the per-file comparisons; the plan stays whole for the extras."""
    bad = 0
    want = {key(r, new=True): r for r in rows if r["action"] != "remove"}
    for k, r in sorted(want.items()):
        if only is not None and not {r["file_name"], r["new_file_name"]} & only:
            continue
        have = live.get(k)
        if not have:
            bad += 1; log(f"  - MISSING from draft: {k}")
        elif HEX32.fullmatch(r["md5"]) and have["md5"] != r["md5"]:
            bad += 1; log(f"  ! MD5 {k}: draft {have['md5']}, plan {r['md5']}")
        elif have["description"] != r["description"]:
            bad += 1; log(f"  ! DESCRIPTION differs: {k}")
    for k in sorted(set(live) - set(want)):
        bad += 1; log(f"  + IN DRAFT, not in the plan: {k}")
    print(f"VERIFY: {len(want)} files planned, {len(live)} in the draft, {bad} differences; "
          f"{sum(1 for r in want.values() if not HEX32.fullmatch(r['md5']))} planned files carry no md5 yet")
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("plan")
    for m in ("relabel", "replace", "remove", "verify"):
        ap.add_argument(f"--{m}", action="store_true")
    ap.add_argument("--execute", action="store_true", help="send the requests (default: dry run)")
    ap.add_argument("--stage-dir", help="where the bytes of `replace` rows are staged")
    ap.add_argument("--only", help="comma-separated file names (current or new)")
    ap.add_argument("--server", default=os.environ.get("DATAVERSE_SERVER", "https://dataverse.harvard.edu"))
    ap.add_argument("--persistent-id", default=os.environ.get("DATAVERSE_PERSISTENT_ID", ""))
    a = ap.parse_args()
    if sum([a.relabel, a.replace, a.remove, a.verify]) != 1:
        sys.exit("choose one of --relabel, --replace, --remove, --verify")
    if not a.persistent_id:
        sys.exit("need DATAVERSE_PERSISTENT_ID / --persistent-id")
    if a.replace and not a.stage_dir:
        sys.exit("--replace needs --stage-dir")
    plan = rows = read_plan(a.plan)
    keep = set(a.only.split(",")) if a.only else None
    if keep:
        rows = [r for r in plan if r["file_name"] in keep or r["new_file_name"] in keep]
    cl = Client(a.server, token())
    try:
        live = live_files(cl, a.persistent_id)
        if a.verify:
            sys.exit(1 if verify(live, plan, keep) else 0)
        n = (relabel(cl, live, rows, a.execute) if a.relabel else
             replace(cl, a.persistent_id, live, rows, Path(a.stage_dir), a.execute) if a.replace else
             remove(cl, live, rows, a.execute))
        print(f"{'EXECUTE' if a.execute else 'DRY RUN'}: {n} file(s) {'changed' if a.execute else 'would change'}")
    finally:
        cl.close()


if __name__ == "__main__":
    main()
