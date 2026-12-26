#!/usr/bin/env python3
"""stage.py -- resolve every manifest row, measure it, and (optionally) stage the bytes.

Step 2 of the workflow in dataverse/README.md. Reads dataverse/manifest.csv and, for each
row, finds its source (repo path, gs:// object, O2 path, or a per-machine path reached
through data/private/paths.csv), checks that it exists, takes its size and md5, and
flags anything missing or over the size limit.

  python3 dataverse/stage.py --dry-run                 # report only; writes nothing
  python3 dataverse/stage.py --dry-run --report r.csv  # same, plus a per-row CSV
  python3 dataverse/stage.py --stage-dir /big/disk/dcv_dataverse --release-tag v1.0
  python3 dataverse/stage.py --only A1,A2 --stage-dir ...

Without --dry-run it COPIES each DEPOSIT row into <stage>/<deposit_dir>/<deposit_name>
and writes <stage>/inventory.csv (size + md5 of what was staged), which describe.py,
validate.py and upload.py all read. The staging directory must be outside the repo; it
defaults to DCV_DATAVERSE_STAGE or the `dataverse_stage` key in data/private/paths.csv.

Rules:
  * Tracked files are staged AS AT THE RELEASE TAG (`git show TAG:path`) when --release-tag
    is given, never from a dirty working tree.
  * gs:// sizes and md5s come from object metadata, so a dry run never downloads anything.
    A real run fetches (gcsfs) only with --fetch-gcs; an anonymous gsutil gets 401 on the
    dcv/ prefix.
  * O2 paths are reported REMOTE_UNVERIFIED from a laptop: an O2 absence can only be checked
    on O2. Run this script on O2 to measure them; a real laptop run writes
    <stage>/o2_fetch_plan.sh rather than guessing.
  * Directories with package=zip are zipped into ONE atomic archive. Dataverse cannot take
    188k zarr chunk objects, and its /add endpoint extracts zips (upload.py handles that).
  * Files over --max-file-bytes are refused unless --allow-large (/add fails above ~3 GB;
    larger files go direct-to-S3, and the collection must allow it).
"""
from __future__ import annotations

import argparse
import csv
import os
import time
import shutil
import subprocess
import sys
import zipfile
from collections import Counter
from pathlib import Path

import dvlib
from dvlib import log, human


PART_BYTES = 40 * 2**30   # parts stay well under the 46.6 GB per-file limit
LINK = False              # --link: symlink local cluster files into the stage instead of copying


def part_name(deposit_name: str, k: int) -> str:
    """'x_partNN.parquet' -> 'x_part03.parquet'; 'x.zarr.zip' -> 'x.zarr.part03.zip'."""
    if "NN" in deposit_name:
        return deposit_name.replace("NN", f"{k:02d}")
    stem, dot, ext = deposit_name.rpartition(".")
    return f"{stem}.part{k:02d}.{ext}"


def split_parquet(src: Path, dest_dir: Path, deposit_name: str) -> list[Path]:
    """Split one parquet file into parts of whole row groups, each under PART_BYTES.

    Row order and row groups are kept, so concatenating the parts in name order gives the
    original table back (pyarrow.dataset reads the folder of parts as one table)."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(src)
    md = pf.metadata
    groups, parts, size = [], [], 0
    for i in range(md.num_row_groups):
        rg = md.row_group(i)
        b = sum(rg.column(j).total_compressed_size for j in range(rg.num_columns))
        if groups and size + b > PART_BYTES:
            parts.append(groups)
            groups, size = [], 0
        groups.append(i)
        size += b
    parts.append(groups)
    out = []
    for k, gs in enumerate(parts, start=1):
        dest = dest_dir / part_name(deposit_name, k)
        tmp = dest.with_suffix(dest.suffix + ".tmp")
        with pq.ParquetWriter(tmp, pf.schema_arrow, compression="zstd") as w:
            for i in gs:
                w.write_table(pf.read_row_group(i))
        tmp.replace(dest)
        log(f"[stage] {dest.name}: row groups {gs[0]}-{gs[-1]} of {md.num_row_groups}")
        out.append(dest)
    return out


ZARR_META = (".zarray", ".zattrs", ".zgroup", ".zmetadata", "zarr.json")


def _store_files(src: Path):
    """Yield (path, size) for every file under a zarr store: the metadata files at the top first, then a
    depth-first walk with each folder's entries sorted. It never holds the whole file list, so a store of
    tens of millions of chunks (the FAFB probability volume) stays within a few hundred MB of memory."""
    import os
    top = sorted(os.scandir(src), key=lambda e: (e.name not in ZARR_META, e.name))
    stack = [iter(top)]
    while stack:
        e = next(stack[-1], None)
        if e is None:
            stack.pop()
            continue
        if e.is_dir(follow_symlinks=False):
            stack.append(iter(sorted(os.scandir(e.path), key=lambda x: x.name)))
        elif e.is_file():
            yield Path(e.path), e.stat().st_size


def _read_ahead(files, threads: int = 48, window: int = 1024):
    """Yield (path, size, bytes, mtime) in the order of `files`, reading up to `window` files ahead on
    `threads` threads. A store of small chunks on network storage is bound by per-file latency (about
    10 ms on O2 data3_vast, so 1 MB/s one file at a time); reading many at once hides it."""
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor

    def read(item):
        p, b = item
        with open(p, "rb") as fh:
            data = fh.read()
        return p, len(data), data, os.stat(p).st_mtime

    with ThreadPoolExecutor(threads) as pool:
        pending = deque()
        for item in files:
            pending.append(pool.submit(read, item))
            if len(pending) >= window:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def zip_split(src: Path, dest_dir: Path, deposit_name: str) -> list[Path]:
    """Zip a directory (a zarr store) into as many archives as needed, each under PART_BYTES.

    Chunks are already compressed, so members are STORED. Every archive holds paths under
    <store name>/, so unzipping all parts into one folder rebuilds the store; the store's
    top-level zarr metadata files go in part 1."""
    out, z, size, k = [], None, 0, 0
    for p, b, data, mtime in _read_ahead(_store_files(src)):
        if z is None or (size + b > PART_BYTES and size > 0):
            if z is not None:
                z.close()
            k += 1
            dest = dest_dir / part_name(deposit_name, k)
            out.append(dest)
            z = zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_STORED, allowZip64=True)
            size = 0
        info = zipfile.ZipInfo(str(Path(src.name) / p.relative_to(src)),
                               date_time=max(time.localtime(mtime)[:6], (1980, 1, 1, 0, 0, 0)))
        info.compress_type = zipfile.ZIP_STORED
        info.external_attr = 0o644 << 16
        z.writestr(info, data)
        size += b
    if z is not None:
        z.close()
    if len(out) == 1 and "NN" not in deposit_name and ".part01." in out[0].name:
        final = dest_dir / deposit_name           # one archive: keep the plain name
        out[0].replace(final)
        out = [final]
    return out


def stage_one(row: dict, res: dvlib.Resolved, stage: Path, tag: str | None,
              fetch_gcs: bool, o2_plan: list[str]) -> tuple[str, Path | None]:
    """Copy one row's bytes into the stage. Returns (status, staged path or None)."""
    dest = stage / dvlib.deposit_path(row)
    dest.parent.mkdir(parents=True, exist_ok=True)
    kind = row["source_type"]
    if res.local_copy:
        shutil.copy2(res.local_copy, dest)
        return "STAGED", dest
    if kind == "repo" and not res.is_dir:
        if tag and res.git.startswith("tracked"):
            with open(dest, "wb") as fh:
                subprocess.run(["git", "-C", str(dvlib.REPO), "show", f"{tag}:{row['source']}"],
                               stdout=fh, check=True)
        else:
            shutil.copy2(dvlib.REPO / row["source"], dest)
        return "STAGED", dest
    if kind == "local_key" and not res.is_dir:
        shutil.copy2(res.where, dest)
        return "STAGED", dest
    include = dvlib.REPO / "dataverse" / f"include_{row['deposit_name']}.txt"
    if row["package"] == "zip" and include.exists() and kind in ("repo", "o2") and res.status == "LOCAL":
        # a listed subset: paths relative to the repo, or to the row's source folder on the cluster
        base = dvlib.REPO if kind == "repo" else Path(res.where)
        with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            for ln in open(include):
                p = base / ln.strip()
                z.write(p, arcname=ln.strip() if kind == "o2" else p.name)
        return "STAGED", dest
    if res.is_dir and res.status == "LOCAL" and row["package"] == "zip":
        if kind == "repo":
            # tracked files only, at the tag: the working tree's data/ also holds hundreds of GB of gitignored caches.
            # figure_inputs.zip leaves out the tables in exclude_from_figure_inputs.txt.
            skip = []
            if row["deposit_name"] == "figure_inputs.zip":
                skip = [ln.strip() for ln in open(dvlib.REPO / "dataverse" / "exclude_from_figure_inputs.txt")
                        if ln.strip() and not ln.startswith("#")]
            subprocess.run(["git", "-C", str(dvlib.REPO), "archive", "--format=zip", "-o", str(dest), tag or "HEAD", "--",
                            row["source"].rstrip("/")] + [f":(exclude){p}" for p in skip], check=True)
            return "STAGED", dest
        src = Path(res.where)
        with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            for p in sorted(src.rglob("*")):
                if p.is_file():
                    z.write(p, arcname=str(Path(src.name) / p.relative_to(src)))
        return "STAGED", dest
    if kind == "gcs" and not res.is_dir:
        if not fetch_gcs:
            return "REMOTE_NOT_FETCHED", None
        # gcsfs with application-default credentials: an anonymous gsutil gets 401 on the dcv/ prefix.
        dvlib.gcs_fs().get(row["source"][len("gs://"):], str(dest))
        return "STAGED", dest
    if row["package"] == "split" and res.status == "LOCAL" and not res.is_dir:
        return "STAGED", split_parquet(Path(res.where), dest.parent, row["deposit_name"])
    if row["package"] == "zipsplit" and res.status == "LOCAL" and res.is_dir:
        return "STAGED", zip_split(Path(res.where), dest.parent, row["deposit_name"])
    if kind == "o2" and res.status == "LOCAL" and not res.is_dir:
        if LINK:
            if dest.is_symlink() or dest.exists():
                dest.unlink()
            dest.symlink_to(res.where)
        else:
            shutil.copy2(res.where, dest)
        return "STAGED", dest
    if kind == "o2":
        o2_plan.append(f"# {row['row_id']}: {row['description'][:70]}")
        if row["package"] == "zip":
            o2_plan.append(f"( cd \"$(dirname {res.where.rstrip('/')})\" && zip -r -q "
                           f"\"$STAGE/{dvlib.deposit_path(row)}\" \"$(basename {res.where.rstrip('/')})\" )")
        else:
            o2_plan.append(f"mkdir -p \"$STAGE/{row['deposit_dir']}\" && "
                           f"cp \"{res.where}\" \"$STAGE/{dvlib.deposit_path(row)}\"")
        return "REMOTE_PLANNED", None
    if kind == "gcs" and res.is_dir and fetch_gcs and row["package"] == "zip":
        # A gs:// prefix (the zarr ground-truth cutouts): download it whole, zip it under its own
        # folder name, then delete the download.
        src = row["source"].rstrip("/")
        tmp = dest.parent / f".download_{Path(src).name}"
        if tmp.exists():
            shutil.rmtree(tmp)
        dvlib.gcs_fs().get(src[len("gs://"):] + "/", str(tmp), recursive=True)
        with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            for p in sorted(tmp.rglob("*")):
                if p.is_file():
                    z.write(p, arcname=str(Path(Path(src).name) / p.relative_to(tmp)))
        shutil.rmtree(tmp)
        return "STAGED", dest
    if kind == "git_archive":
        # "<host>/<owner>/<repo>@<ref>[:<path>]": a shallow clone at the pinned ref, then either the
        # whole tree (or one folder) as a zip, or one file as itself.
        spec, _, path = row["source"].partition(":")
        url, _, ref = spec.partition("@")
        if not ref or ref == "PIN":
            return "NOT_STAGED (git_archive ref not pinned)", None
        tmp = dest.parent / f".clone_{Path(url).name}"
        if tmp.exists():
            shutil.rmtree(tmp)
        subprocess.run(["git", "clone", "-q", f"https://{url}.git", str(tmp)], check=True)
        subprocess.run(["git", "-C", str(tmp), "checkout", "-q", ref], check=True)
        if row["format"] == "zip":
            prefix = f"{Path(path).name if path else Path(url).name}/"
            subprocess.run(["git", "-C", str(tmp), "archive", "--format=zip", f"--prefix={prefix}",
                            "-o", str(dest.resolve()), ref] + ([path] if path else []), check=True)
        else:
            shutil.copy2(tmp / path, dest)
        shutil.rmtree(tmp)
        return "STAGED", dest
    if kind == "gcs" and res.is_dir:
        # A gs:// prefix (zarr cutouts) must be rsynced to a host with disk, then zipped.
        o2_plan.append(f"# {row['row_id']}: gsutil -m rsync -r {row['source']} <scratch>/ && "
                       f"zip -r \"$STAGE/{dvlib.deposit_path(row)}\" <scratch>/")
        return "REMOTE_PLANNED", None
    return "NOT_STAGED", None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="report only; copy nothing, write nothing")
    ap.add_argument("--stage-dir", help="staging dir outside the repo (default DCV_DATAVERSE_STAGE / paths.csv)")
    ap.add_argument("--release-tag", help="git tag, branch or commit to stage tracked files from")
    ap.add_argument("--only", help="comma-separated row_ids")
    ap.add_argument("--include-hold", action="store_true", help="also stage HOLD rows (decision pending)")
    ap.add_argument("--max-file-bytes", type=int, default=dvlib.DEFAULT_MAX_FILE_BYTES)
    ap.add_argument("--allow-large", action="store_true", help="stage files over --max-file-bytes")
    ap.add_argument("--fetch-gcs", action="store_true", help="real run: download gs:// objects into the stage (gcsfs)")
    ap.add_argument("--no-md5", action="store_true", help="skip md5 of local files (faster dry run)")
    ap.add_argument("--report", help="write the per-row resolution table to this CSV")
    ap.add_argument("--link", action="store_true",
                    help="symlink local cluster files into the stage instead of copying (no second copy of 100s of GB)")
    ap.add_argument("--part-bytes", type=int, default=40 * 2**30,
                    help="size limit of each part made by package=split / zipsplit rows")
    ap.add_argument("--append", action="store_true",
                    help="keep the existing inventory.csv rows of other files (staging in batches)")
    args = ap.parse_args()
    global LINK, PART_BYTES
    LINK, PART_BYTES = args.link, args.part_bytes

    rows = dvlib.read_manifest()
    if args.only:
        keep = set(args.only.split(","))
        rows = [r for r in rows if r["row_id"] in keep]
    stage = dvlib.stage_root(args.stage_dir)
    if not args.dry_run and stage is None:
        sys.exit("no staging dir: pass --stage-dir or set DCV_DATAVERSE_STAGE / `dataverse_stage` "
                 "in data/private/paths.csv")
    if args.release_tag and not dvlib.git_ref_exists(args.release_tag):
        sys.exit(f"release ref {args.release_tag!r} does not exist")
    want = {"DEPOSIT"} | ({"HOLD"} if args.include_hold else set())

    report, inventory, o2_plan, errors = [], [], [], []
    counts = Counter()
    for row in rows:
        res = dvlib.resolve(row, want_md5=not args.no_md5)
        flags = []
        if res.size is not None and res.size > args.max_file_bytes and row["package"] not in ("zip", "split", "zipsplit"):
            flags.append("OVER_LIMIT")
        if res.is_dir and row["package"] == "zip" and res.size and res.size > args.max_file_bytes:
            flags.append("OVER_LIMIT(zip)")
        if row["source_type"] == "repo" and res.git == "ignored" and res.status == "MISSING":
            flags.append("IGNORED_AND_ABSENT")
        if args.release_tag and res.git.startswith("tracked"):
            if not dvlib.git_at_tag(row["source"].rstrip("/"), args.release_tag):
                flags.append("NOT_AT_TAG")
            elif dvlib.git_differs_from_tag(row["source"], args.release_tag):
                flags.append("DIFFERS_FROM_TAG")
        elif res.git == "tracked-dirty":
            flags.append("DIRTY")
        stage_status = ""
        if not args.dry_run and row["action"] in want and (res.status in ("LOCAL", "REMOTE_OK") or row["source_type"] == "git_archive") \
                and not (any(f.startswith("OVER_LIMIT") for f in flags) and not args.allow_large):
            try:
                stage_status, dest = stage_one(row, res, stage, args.release_tag, args.fetch_gcs, o2_plan)
            except (subprocess.CalledProcessError, OSError) as e:
                stage_status, dest = f"ERROR: {e}", None
                errors.append(row["row_id"])
                log(f"[stage] ERROR {row['row_id']} ({row['deposit_name']}) was NOT staged: {e}")
            dests = dest if isinstance(dest, list) else ([dest] if dest is not None else [])
            for k, d in enumerate(dests, start=1):
                size, md5 = d.stat().st_size, dvlib.md5_file(d)
                if len(dests) == 1 and res.md5 and not res.is_dir and md5 != res.md5 \
                        and not (args.release_tag and res.git.startswith("tracked")):
                    flags.append("MD5_MISMATCH_AFTER_COPY")
                desc = row["description"]
                if len(dests) > 1:
                    desc = f"{desc} Part {k} of {len(dests)}."
                inventory.append({**{k2: row[k2] for k2 in ("row_id", "tier", "action", "deposit_dir",
                                                            "source", "categories")},
                                  "deposit_name": d.name, "description": desc,
                                  "staged_path": str(d.relative_to(stage)), "size_bytes": size,
                                  "md5": md5, "content_type": dvlib.content_type(d.name),
                                  "restrict": "false", "tabIngest": "false", "role": "data",
                                  "status": stage_status})
        elif not args.dry_run and row["action"] in want and row["source_type"] == "o2":
            stage_status, _ = stage_one(row, res, stage, args.release_tag, args.fetch_gcs, o2_plan)
        counts[(row["action"], res.status)] += 1
        for f in flags:
            counts[(row["action"], f)] += 1
        report.append({"row_id": row["row_id"], "tier": row["tier"], "action": row["action"],
                       "deposit_path": dvlib.deposit_path(row) if row["deposit_name"] else "",
                       "status": res.status, "flags": ";".join(flags), "git": res.git,
                       "size_bytes": res.size if res.size is not None else "",
                       "size_noted": row["size_noted"], "md5": res.md5, "where": res.where,
                       "stage_status": stage_status, "messages": " | ".join(res.messages)})

    # ---- print the summary ----
    print(f"{'row':<20} {'action':<8} {'status':<18} {'size':>10}  flags / notes")
    for r in report:
        if r["action"] in ("CITE",):
            continue
        sz = human(r["size_bytes"]) if r["size_bytes"] != "" else f"({r['size_noted'] or '?'})"
        extra = " ".join(x for x in (r["flags"], r["messages"]) if x)
        print(f"{r['row_id']:<20} {r['action']:<8} {r['status']:<18} {sz:>10}  {extra[:110]}")
    print()
    by_action = Counter(r["action"] for r in report)
    print("rows by action:", dict(by_action))
    for action in ("DEPOSIT", "HOLD"):
        sub = [r for r in report if r["action"] == action]
        st = Counter(r["status"] for r in sub)
        fl = Counter(f for r in sub for f in r["flags"].split(";") if f)
        sized = [int(r["size_bytes"]) for r in sub if r["size_bytes"] != ""]
        print(f"{action}: {len(sub)} rows; status {dict(st)}; flags {dict(fl)}; "
              f"measured {human(sum(sized))} over {len(sized)} rows")
    if args.report:
        with open(args.report, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(report[0].keys()))
            w.writeheader()
            w.writerows(report)
        log(f"[stage] per-row report -> {args.report}")
    if args.dry_run:
        print("DRY RUN: nothing copied, nothing written to a staging dir.")
        return
    if args.append:
        new = {i["staged_path"] for i in inventory}
        inventory = [i for i in dvlib.read_inventory(stage) if i["staged_path"] not in new] + inventory
    dvlib.write_inventory(stage, inventory)
    log(f"[stage] {len(inventory)} files staged -> {dvlib.inventory_path(stage)}")
    if o2_plan:
        plan = stage / "o2_fetch_plan.sh"
        plan.write_text("#!/bin/bash\n# Run on O2 (or a host with disk). STAGE = the staging dir there.\n"
                        "set -euo pipefail\nSTAGE=${STAGE:?set STAGE}\n" + "\n".join(o2_plan) + "\n")
        log(f"[stage] {len(o2_plan)} remote steps written to {plan} (NOT executed)")
    if errors:
        sys.exit(f"[stage] {len(errors)} row(s) FAILED to stage and have no inventory row: {', '.join(errors)}")


if __name__ == "__main__":
    main()
