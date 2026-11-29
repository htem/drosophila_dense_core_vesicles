#!/usr/bin/env python3
"""upload.py -- push the staged deposit to Harvard Dataverse. DRY RUN unless --execute.

Last step of the workflow in dataverse/README.md. Reads <stage>/inventory.csv (written by
stage.py and describe.py), compares it with the live draft, and uploads what is missing.
Nothing is sent to Dataverse without --execute; nothing is PUBLISHED by this script at all
(publish from the web UI, after reading the draft back: harvard-dataverse skill, step 6).

  python3 dataverse/upload.py --stage-dir DIR                        # dry run (no token needed)
  python3 dataverse/upload.py --stage-dir DIR --check-live           # dry run + read the live draft
  python3 dataverse/upload.py --create-dataset --execute             # new draft from dataset_metadata.json
  python3 dataverse/upload.py --stage-dir DIR --execute --only A1    # smoke test one file
  python3 dataverse/upload.py --stage-dir DIR --execute              # everything not yet there
  python3 dataverse/upload.py --stage-dir DIR --verify               # md5 audit of the draft

Environment (never put the token in the repo or on a command line):
  DATAVERSE_API_TOKEN       API token; falls back to ~/.dataverse_api_key (chmod 600)
  DATAVERSE_SERVER          default https://dataverse.harvard.edu
  DATAVERSE_PERSISTENT_ID   the dataset, e.g. doi:10.7910/DVN/XXXXXX (or --persistent-id)
  DATAVERSE_COLLECTION      collection alias, for --create-dataset only

What the BANC deposit (BANC-project/manuscript/print/dataverse/upload.py and its history)
learned, and how this script applies it:
  * The header is `X-Dataverse-key:`. A wrong header is ignored without an error and the draft
    looks empty (harvard-dataverse skill). Here it is written to a 0600 temp file and passed
    as `curl -H @file`, so the token never appears in `ps` output (BANC passed it inline).
  * Python's default urllib User-Agent gets HTTP 403 from the Harvard WAF; curl's does not.
    Dataverse API calls go through curl; the S3 part PUTs set a browser-like User-Agent.
  * The /add endpoint EXTRACTS .zip/.tar.gz on the server (libmagic sniffs the bytes; neither
    the multipart Content-Type nor jsonData mimeType stops it) and converts tabular files to
    .tab unless tabIngest is false. So: archives ALWAYS go direct-to-S3, every file is sent
    with tabIngest=false, and files >= --direct-s3-bytes go direct-to-S3 (/add balks ~3 GB).
    --direct-s3-all forces every file through S3, which is the only byte-for-byte route.
  * The `uploadurls` endpoint is GET (POST returns 405).
  * Do not truncate descriptions: a defensive [:1000] cut produced 14 visibly truncated
    file descriptions on the BANC draft.
  * Resume from the LIVE DRAFT, not only from a log: BANC's journal-based skip compared the
    wrong key and never matched, and a hand-pruned journal can duplicate files. Here every
    run lists the draft first and skips any path already there with the same md5; a path
    there with a DIFFERENT md5 is reported as DRIFT and left alone (delete it in the UI or
    via the API, then re-run). BANC found two such drifted files at audit time.
  * Every file change forces a MAJOR version on publish, so batch changes into one run.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import stat
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import dvlib
from dvlib import log, human

LOG = dvlib.HERE / "upload_log.csv"
LOG_FIELDS = ("when", "row_id", "deposit_path", "md5", "size_bytes", "dataset_pid", "data_file_id",
              "route", "status")
UA = "Mozilla/5.0 (DCV dataverse upload script)"
DEFAULT_DIRECT_S3_BYTES = 1 << 30   # 1 GiB; BANC saw /add fail above ~3 GB


class Client:
    """Minimal Dataverse native-API client over curl (the WAF-safe route)."""

    def __init__(self, server: str, token: str):
        self.server = server.rstrip("/")
        fd, self.hdr = tempfile.mkstemp(prefix="dvkey_", suffix=".hdr")
        os.write(fd, f"X-Dataverse-key: {token}\n".encode())
        os.close(fd)
        os.chmod(self.hdr, stat.S_IRUSR | stat.S_IWUSR)

    def close(self):
        Path(self.hdr).unlink(missing_ok=True)

    def curl(self, method: str, path: str, *extra: str) -> dict:
        url = path if path.startswith("http") else f"{self.server}{path}"
        out = subprocess.run(["curl", "-sS", "-A", UA, "-H", f"@{self.hdr}", "-X", method, *extra, url],
                             capture_output=True, text=True)
        if out.returncode != 0:
            raise RuntimeError(f"curl {method} {path}: {out.stderr[:300]}")
        try:
            return json.loads(out.stdout)
        except json.JSONDecodeError:
            raise RuntimeError(f"non-JSON response from {path}: {out.stdout[:300]}")

    def pid_q(self, pid: str) -> str:
        return urllib.parse.quote(pid, safe=":/")

    def draft_files(self, pid: str) -> dict[str, dict]:
        """{directoryLabel/filename: {'id', 'md5', 'size'}} for the latest (draft) version."""
        js = self.curl("GET", f"/api/datasets/:persistentId/?persistentId={self.pid_q(pid)}")
        if js.get("status") != "OK":
            raise RuntimeError(f"cannot read dataset {pid}: {js.get('message')}")
        files = {}
        for f in js["data"]["latestVersion"].get("files", []):
            df = f["dataFile"]
            path = f"{f.get('directoryLabel', '')}/{df['filename']}".lstrip("/")
            md5 = df.get("md5") or (df.get("checksum") or {}).get("value", "")
            files[path] = {"id": df["id"], "md5": md5, "size": df.get("filesize")}
        return files


def http(method: str, url: str, data: bytes | None = None, headers: dict | None = None,
         timeout: int = 3600) -> tuple[int, dict, bytes]:
    """urllib for S3 presigned PUTs (no Dataverse token involved), with a WAF-safe UA."""
    h = {"User-Agent": UA, **(headers or {})}
    req = urllib.request.Request(url, data=data, method=method, headers=h)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, dict(resp.headers), resp.read()
    except urllib.error.HTTPError as e:
        return e.code, dict(e.headers or {}), (e.read() or b"")


def json_data(item: dict) -> dict:
    return {"description": item["description"],          # never truncated (BANC lesson)
            "directoryLabel": item["deposit_dir"],
            "categories": [c for c in item["categories"].split(";") if c] or ["Data"],
            "restrict": item.get("restrict", "false") == "true",
            "tabIngest": False}


def upload_add(cl: Client, pid: str, path: Path, item: dict) -> str:
    """Standard multipart /add, for small non-archive files."""
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump(json_data(item), tf)
        jp = tf.name
    try:
        js = cl.curl("POST", f"/api/datasets/:persistentId/add?persistentId={cl.pid_q(pid)}",
                     "-F", f"file=@{path};filename={item['deposit_name']}", "-F", f"jsonData=<{jp}")
    finally:
        Path(jp).unlink(missing_ok=True)
    if js.get("status") != "OK":
        raise RuntimeError(f"/add failed: {js.get('message')}")
    return str(js["data"]["files"][0]["dataFile"]["id"])


def upload_direct_s3(cl: Client, pid: str, path: Path, item: dict) -> str:
    """Direct-to-S3: GET uploadurls, PUT bytes (single or multipart), register with addFiles.
    https://guides.dataverse.org/en/latest/developers/s3-direct-upload-api.html"""
    size = path.stat().st_size
    js = cl.curl("GET", f"/api/datasets/:persistentId/uploadurls?persistentId={cl.pid_q(pid)}&size={size}")
    if js.get("status") != "OK":
        raise RuntimeError(f"uploadurls failed: {js.get('message')} (is direct upload enabled "
                           f"for this collection? ask Harvard Dataverse support)")
    d = js["data"]
    sid = d["storageIdentifier"]
    if "url" in d:
        # Single part: stream from disk with curl rather than reading the file into memory.
        out = subprocess.run(["curl", "-sS", "-f", "-A", UA, "-X", "PUT", "-H", "x-amz-tagging:dv-state=temp",
                              "-T", str(path), d["url"]], capture_output=True, text=True)
        if out.returncode != 0:
            raise RuntimeError(f"S3 PUT failed: {out.stderr[:300]}")
    else:
        part = int(d["partSize"])
        etags = {}
        try:
            with open(path, "rb") as fh:
                for n, url in sorted(d["urls"].items(), key=lambda kv: int(kv[0])):
                    fh.seek((int(n) - 1) * part)
                    code, hdrs, body = http("PUT", url, data=fh.read(part))
                    etag = (hdrs.get("ETag") or hdrs.get("etag") or "").strip('"')
                    if code not in (200, 201, 204) or not etag:
                        raise RuntimeError(f"part {n}: HTTP {code} {body[:200]!r}")
                    etags[n] = etag
                    log(f"    part {n}/{len(d['urls'])}")
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
                json.dump(etags, tf)
                ep = tf.name
            res = cl.curl("PUT", d["complete"], "-H", "Content-Type: application/json", "--data-binary", f"@{ep}")
            Path(ep).unlink(missing_ok=True)
            if res.get("status") not in ("OK", None):
                raise RuntimeError(f"multipart complete failed: {res}")
        except Exception:
            if d.get("abort"):
                try:
                    cl.curl("DELETE", d["abort"])
                except Exception:
                    pass
            raise
    desc = {**json_data(item), "storageIdentifier": sid, "fileName": item["deposit_name"],
            "mimeType": item.get("content_type") or "application/octet-stream",
            "checksum": {"@type": "MD5", "@value": item["md5"]}}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        json.dump([desc], tf)
        jp = tf.name
    try:
        js = cl.curl("POST", f"/api/datasets/:persistentId/addFiles?persistentId={cl.pid_q(pid)}",
                     "-F", f"jsonData=<{jp}")
    finally:
        Path(jp).unlink(missing_ok=True)
    if js.get("status") != "OK":
        raise RuntimeError(f"addFiles failed: {js.get('message')}")
    files = js.get("data", {}).get("Files") or js.get("data", {}).get("files") or [{}]
    return str((files[0].get("dataFile") or {}).get("id", ""))


def write_log(row: dict):
    new = not LOG.exists()
    with open(LOG, "a", newline="") as fh:
        w = csv.DictWriter(fh, LOG_FIELDS)
        if new:
            w.writeheader()
        w.writerow(row)


def token() -> str:
    t = os.environ.get("DATAVERSE_API_TOKEN", "")
    if not t:
        kp = Path(os.path.expanduser("~/.dataverse_api_key"))
        if kp.exists():
            t = kp.read_text().strip()
    if not t:
        sys.exit("no token: set DATAVERSE_API_TOKEN or create ~/.dataverse_api_key (chmod 600)")
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--execute", action="store_true", help="actually send requests (default: dry run)")
    ap.add_argument("--stage-dir")
    ap.add_argument("--server", default=os.environ.get("DATAVERSE_SERVER", "https://dataverse.harvard.edu"))
    ap.add_argument("--persistent-id", default=os.environ.get("DATAVERSE_PERSISTENT_ID", ""))
    ap.add_argument("--collection", default=os.environ.get("DATAVERSE_COLLECTION", ""))
    ap.add_argument("--create-dataset", action="store_true", help="POST dataset_metadata.json to the collection")
    ap.add_argument("--only", help="comma-separated row_ids")
    ap.add_argument("--dir", help="only files with this deposit_dir")
    ap.add_argument("--direct-s3-bytes", type=int, default=DEFAULT_DIRECT_S3_BYTES)
    ap.add_argument("--direct-s3-all", action="store_true", help="every file via direct-S3 (byte-for-byte)")
    ap.add_argument("--check-live", action="store_true", help="dry run: also read the live draft (needs token)")
    ap.add_argument("--verify", action="store_true", help="compare every staged md5 with the draft and stop")
    args = ap.parse_args()

    if args.create_dataset:
        meta = dvlib.HERE / "dataset_metadata.json"
        body = meta.read_text()
        if "PLACEHOLDER" in body:
            sys.exit(f"{meta} still has PLACEHOLDER values; fill dataset_metadata.yaml and re-run describe.py")
        if not args.collection:
            sys.exit("--create-dataset needs DATAVERSE_COLLECTION / --collection")
        if not args.execute:
            print(f"[dry-run] would POST {meta.name} to {args.server}/api/dataverses/{args.collection}/datasets")
            return
        cl = Client(args.server, token())
        try:
            js = cl.curl("POST", f"/api/dataverses/{args.collection}/datasets",
                         "-H", "Content-Type: application/json", "--upload-file", str(meta))
        finally:
            cl.close()
        if js.get("status") != "OK":
            sys.exit(f"create failed: {js.get('message')}")
        print(f"created draft {js['data']['persistentId']}; set DATAVERSE_PERSISTENT_ID to it")
        return

    stage = dvlib.stage_root(args.stage_dir)
    if stage is None:
        sys.exit("no staging dir: --stage-dir or DCV_DATAVERSE_STAGE")
    inv = [i for i in dvlib.read_inventory(stage) if i.get("status") == "STAGED"]
    if not inv:
        sys.exit(f"nothing staged in {dvlib.inventory_path(stage)}: run stage.py and describe.py")
    if args.only:
        keep = set(args.only.split(","))
        inv = [i for i in inv if i["row_id"] in keep]
    if args.dir:
        inv = [i for i in inv if i["deposit_dir"] == args.dir]

    need_live = args.execute or args.check_live or args.verify
    if need_live and not args.persistent_id:
        sys.exit("need DATAVERSE_PERSISTENT_ID / --persistent-id")
    cl = Client(args.server, token()) if need_live else None
    try:
        live = cl.draft_files(args.persistent_id) if cl else {}
        n_up = n_skip = n_drift = 0
        total = 0
        for i in inv:
            dpath = f"{i['deposit_dir']}/{i['deposit_name']}".lstrip("/")
            p = stage / i["staged_path"]
            route = ("direct-s3" if (args.direct_s3_all or dvlib.is_archive(i["deposit_name"])
                                     or int(i["size_bytes"]) >= args.direct_s3_bytes) else "add")
            have = live.get(dpath)
            if have and have["md5"] == i["md5"]:
                n_skip += 1
                if not args.verify:
                    log(f"  = {dpath} already in draft (md5 matches)")
                continue
            if have:
                n_drift += 1
                log(f"  ! DRIFT {dpath}: draft md5 {have['md5']} != staged {i['md5']} (file id {have['id']}); "
                    f"delete it from the draft, then re-run")
                continue
            if args.verify:
                log(f"  - MISSING from draft: {dpath}")
                continue
            total += int(i["size_bytes"])
            if not args.execute:
                log(f"  [dry-run] {route:9} {human(i['size_bytes']):>9}  {dpath}")
                continue
            if dvlib.md5_file(p) != i["md5"]:
                raise SystemExit(f"{dpath}: staged file changed since stage.py (md5); re-stage it")
            log(f"  -> {route} {dpath} ({human(i['size_bytes'])})")
            try:
                fid = (upload_direct_s3 if route == "direct-s3" else upload_add)(cl, args.persistent_id, p, i)
                status = "OK"
                n_up += 1
            except Exception as e:
                fid, status = "", f"error: {e}"[:200]
                log(f"     ERROR {e}")
            write_log({"when": datetime.now(timezone.utc).isoformat(), "row_id": i["row_id"],
                       "deposit_path": dpath, "md5": i["md5"], "size_bytes": i["size_bytes"],
                       "dataset_pid": args.persistent_id, "data_file_id": fid, "route": route,
                       "status": status})
        mode = "VERIFY" if args.verify else ("EXECUTE" if args.execute else "DRY RUN")
        print(f"{mode}: {len(inv)} staged files; already in draft {n_skip}; drift {n_drift}; "
              f"{'uploaded ' + str(n_up) if args.execute else 'would upload ' + human(total)}"
              + ("" if need_live else " (live draft NOT read: pass --check-live to compare)"))
        if args.execute and n_up:
            after = cl.draft_files(args.persistent_id)
            bad = [d for d, f in after.items() if any(
                f"{i['deposit_dir']}/{i['deposit_name']}".lstrip("/") == d and i["md5"] != f["md5"] for i in inv)]
            print(f"post-upload md5 audit: {len(bad)} mismatches {bad[:5]}")
    finally:
        if cl:
            cl.close()


if __name__ == "__main__":
    main()
