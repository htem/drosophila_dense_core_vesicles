"""dvlib -- shared helpers for the DCV Harvard Dataverse toolset.

Every script in dataverse/ imports this module. It owns four things, so that the
scripts cannot disagree about them:

  1. reading dataverse/manifest.csv (one row per deposit file; the machine-readable
     form of dataverse/data.md);
  2. resolving a row's source to something we can measure: a repo path, a gs://
     object, an O2 path, or a per-machine path reached through data/private/paths.csv;
  3. size + md5, taken from metadata where possible (GCS md5Hash) so that a large
     cloud object is never downloaded just to checksum it;
  4. git state of a repo path (tracked / ignored / dirty / present at a release tag).

Per-machine paths are NEVER hard-coded here. A `local_key` source is written
`<key>:<relative path>` and resolved the same way R's dcv_path() resolves a key:
the DCV_<KEY> environment variable first, then data/private/paths.csv.

Modelled on BANC-project/manuscript/print/dataverse/upload.py (stage_file) and on
the wilson-lab-skills `data-deposit-docs` and `harvard-dataverse` skills.
"""
from __future__ import annotations

import base64
import csv
import hashlib
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
MANIFEST = HERE / "manifest.csv"
DOCS = HERE / "documentation"
PATHS_CSV = REPO / "data" / "private" / "paths.csv"

# O2 root named in data.md. This is an O2 address (the same for every lab member on the
# cluster), not a laptop path, so it is safe to carry as the default.
O2_DEFAULTS = {"DCV_SSL_DATA1": "/n/data1/hms/neurobio/wilson/dcv_ssl"}

MANIFEST_FIELDS = [
    "row_id", "tier", "action", "deposit_dir", "deposit_name", "source_type", "source",
    "source_alt", "package", "format", "categories", "id_columns", "id_vintage",
    "producer", "size_noted", "description", "notes",
]
ACTIONS = {"DEPOSIT", "HOLD", "CITE", "SKIP"}
SOURCE_TYPES = {"repo", "gcs", "o2", "local_key", "cite", "git_archive"}
# git_archive: "<github repo>@<ref>[:<path>]", a `git archive` of another repository (or of a path in
# this one) made at staging time; the ref is pinned when the row moves from HOLD to DEPOSIT.
TIERS = {"A", "B", "C"}

# data.md's convention: anything over 2 GB needs special handling. Overridable.
DEFAULT_MAX_FILE_BYTES = int(46.6 * 2**30)   # the collection limit, 46.6 GB per file (read 2026-11-06)

ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tgz")

CONTENT_TYPES = {
    ".parquet": "application/vnd.apache.parquet",
    ".feather": "application/vnd.apache.arrow.file",
    ".csv": "text/csv",
    ".gz": "application/gzip",
    ".json": "application/json",
    ".rds": "application/octet-stream",
    ".pt": "application/octet-stream",
    ".zip": "application/zip",
    ".md": "text/markdown",
}


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def human(n) -> str:
    if n in (None, ""):
        return "?"
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1000 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1000
    return "?"


def content_type(name: str) -> str:
    return CONTENT_TYPES.get(Path(name).suffix.lower(), "application/octet-stream")


def is_archive(name: str) -> bool:
    return name.lower().endswith(ARCHIVE_SUFFIXES)


# --- manifest -----------------------------------------------------------------

def read_manifest(path: Path = MANIFEST) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    missing = [f for f in MANIFEST_FIELDS if rows and f not in rows[0]]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    return rows


def deposit_path(row: dict) -> str:
    """Path inside the Dataverse dataset: directoryLabel/filename."""
    d = row["deposit_dir"].strip("/")
    return f"{d}/{row['deposit_name']}" if d else row["deposit_name"]


# --- per-machine configuration (mirrors R dcv_path / dcv_ext) -------------------

def cfg(key: str) -> str:
    """DCV_<KEY> env var, then data/private/paths.csv, else ''."""
    env = os.environ.get(f"DCV_{key.upper()}", "")
    if env:
        return env
    if PATHS_CSV.exists():
        with open(PATHS_CSV, newline="") as fh:
            for line in fh:
                if line.startswith("#") or "," not in line:
                    continue
                k, v = line.rstrip("\n").split(",", 1)
                if k.strip() == key:
                    return v.strip()
    return ""


def stage_root(cli_value: str | None) -> Path | None:
    """The staging directory: --stage-dir, else DCV_DATAVERSE_STAGE / paths.csv
    `dataverse_stage`. It must be OUTSIDE the repo (the repo never holds deposit bytes)."""
    raw = cli_value or cfg("dataverse_stage")
    if not raw:
        return None
    p = Path(os.path.expanduser(raw)).resolve()
    try:
        p.relative_to(REPO)
    except ValueError:
        return p
    raise SystemExit(f"staging dir {p} is inside the repo {REPO}; choose a path outside it")


def expand_o2(path: str) -> str:
    def sub(m):
        var = m.group(1)
        return os.environ.get(var, O2_DEFAULTS.get(var, m.group(0)))
    return re.sub(r"\$\{?([A-Z0-9_]+)\}?", sub, path)


# --- git state -------------------------------------------------------------------

def _git(*args, check=False) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True,
                          check=check)


def git_tracked(rel: str) -> bool:
    return bool(_git("ls-files", "--", rel).stdout.strip())


def git_ignored(rel: str) -> bool:
    return _git("check-ignore", "-q", "--", rel).returncode == 0


def git_dirty(rel: str) -> bool:
    return bool(_git("status", "--porcelain", "--", rel).stdout.strip())


def git_at_tag(rel: str, tag: str) -> bool:
    return _git("cat-file", "-e", f"{tag}:{rel}").returncode == 0


def git_differs_from_tag(rel: str, tag: str) -> bool:
    return _git("diff", "--quiet", tag, "--", rel).returncode != 0


def git_tag_exists(tag: str) -> bool:
    return _git("rev-parse", "-q", "--verify", f"refs/tags/{tag}").returncode == 0


# --- checksums -------------------------------------------------------------------

def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def dir_size(path: Path) -> tuple[int, int]:
    """Total bytes and file count under a folder. os.scandir, not Path.rglob: rglob keeps every path it has
    yielded in a set, which for a zarr store of tens of millions of chunks fills the job's memory."""
    import os
    total, n, todo = 0, 0, [str(path)]
    while todo:
        with os.scandir(todo.pop()) as it:
            for e in it:
                if e.is_dir(follow_symlinks=False):
                    todo.append(e.path)
                elif e.is_file():
                    total += e.stat().st_size
                    n += 1
    return total, n


_GCS = None


def gcs_fs():
    """gcsfs with application-default credentials (CLAUDE.md: token="google_default")."""
    global _GCS
    if _GCS is None:
        import gcsfs  # imported lazily so the repo-only checks need no cloud deps
        _GCS = gcsfs.GCSFileSystem(token="google_default")
    return _GCS


def gcs_info(url: str) -> dict:
    """{'exists', 'size', 'md5', 'is_dir', 'error'} for a gs:// object or prefix.
    Object md5 comes from the md5Hash metadata (base64 -> hex); composite objects have
    none, and then md5 is '' and must be computed at staging time."""
    out = {"exists": False, "size": None, "md5": "", "is_dir": url.endswith("/"), "error": ""}
    try:
        fs = gcs_fs()
        path = url[len("gs://"):].rstrip("/")
        if out["is_dir"]:
            out["exists"] = fs.isdir(path)
            return out
        info = fs.info(path)
        out["exists"] = True
        out["size"] = int(info.get("size") or 0)
        b64 = info.get("md5Hash") or ""
        if b64:
            out["md5"] = base64.b64decode(b64).hex()
    except FileNotFoundError:
        pass
    except Exception as e:  # auth, network
        out["error"] = f"{type(e).__name__}: {str(e)[:120]}"
    return out


# --- source resolution ---------------------------------------------------------

@dataclass
class Resolved:
    row_id: str
    status: str             # LOCAL | REMOTE_OK | REMOTE_UNVERIFIED | MISSING | UNKNOWN_SOURCE | CITE | SKIP
    where: str = ""         # the concrete path / URL that was checked
    kind: str = ""          # repo | gcs | o2 | local_key
    size: int | None = None
    md5: str = ""
    is_dir: bool = False
    n_files: int | None = None
    git: str = ""           # tracked | tracked-dirty | ignored | untracked
    local_copy: str = ""    # a verified local mirror of a remote source (stage copies from it)
    messages: list = field(default_factory=list)


def _resolve_one(source_type: str, source: str, want_md5: bool) -> Resolved:
    r = Resolved(row_id="", status="MISSING", kind=source_type)
    if source_type == "repo":
        p = REPO / source
        r.where = source
        if git_tracked(source.rstrip("/")):
            r.git = "tracked-dirty" if git_dirty(source) else "tracked"
        elif git_ignored(source.rstrip("/")) or git_ignored(source):  # a directory pattern needs its slash
            r.git = "ignored"
        else:
            r.git = "untracked"
        # A gitignored file exists only in the checkout that made it. DCV_DATAVERSE_IGNORED_FROM names
        # that checkout, so a clean worktree can validate the manifest without copying data into itself.
        mirror = os.environ.get("DCV_DATAVERSE_IGNORED_FROM", "")
        if r.git == "ignored" and mirror and not p.exists() and (Path(mirror) / source).exists():
            p = Path(mirror) / source
            r.where = str(p)
            r.messages.append(f"gitignored here; measured in {mirror}")
        if p.is_file():
            r.status, r.size = "LOCAL", p.stat().st_size
            if want_md5:
                r.md5 = md5_file(p)
        elif p.is_dir():
            r.status, r.is_dir = "LOCAL", True
            r.size, r.n_files = dir_size(p)
        return r
    if source_type == "local_key":
        if ":" not in source:
            r.status = "UNKNOWN_SOURCE"
            r.messages.append("local_key source must be <key>:<relative path>")
            return r
        key, rel = source.split(":", 1)
        root = cfg(key)
        if not root:
            r.status = "MISSING"
            r.messages.append(f"key '{key}' not set (DCV_{key.upper()} or data/private/paths.csv)")
            r.where = source
            return r
        p = Path(os.path.expanduser(root)) / rel
        r.where = str(p)
        if p.is_file():
            r.status, r.size = "LOCAL", p.stat().st_size
            if want_md5:
                r.md5 = md5_file(p)
        elif p.is_dir():
            r.status, r.is_dir = "LOCAL", True
            r.size, r.n_files = dir_size(p)
        return r
    if source_type == "gcs":
        r.where = source
        info = gcs_info(source)
        r.is_dir = info["is_dir"]
        if info["error"]:
            r.status = "REMOTE_UNVERIFIED"
            r.messages.append(info["error"])
        elif info["exists"]:
            r.status, r.size, r.md5 = "REMOTE_OK", info["size"], info["md5"]
        return r
    if source_type == "o2":
        if source.startswith("UNKNOWN"):
            r.status, r.where = "UNKNOWN_SOURCE", source
            return r
        path = expand_o2(source)
        r.where = path
        p = Path(path)
        # On O2 itself the path is local and can be measured; on a laptop it cannot be seen,
        # which is "remote", not "missing" (CLAUDE.md: an O2 absence must be checked on O2).
        if p.exists():
            if p.is_file():
                r.status, r.size = "LOCAL", p.stat().st_size
                if want_md5:
                    r.md5 = md5_file(p)
            else:
                r.status, r.is_dir = "LOCAL", True
                r.size, r.n_files = dir_size(p)
        else:
            r.status = "REMOTE_UNVERIFIED"
            r.messages.append("O2 path: not visible from this machine; measure it on O2")
            r.is_dir = source.endswith("/")
        return r
    if source_type == "git_archive":
        r.where = source
        r.status = "REMOTE_UNVERIFIED"
        r.messages.append("git archive: made at staging time from the pinned ref")
        return r
    r.status = "UNKNOWN_SOURCE"
    r.messages.append(f"unknown source_type {source_type!r}")
    return r


def resolve(row: dict, want_md5: bool = True) -> Resolved:
    """Resolve a manifest row. A `source_alt` that is a repo path (a local mirror of a
    gs:// object, e.g. the cached v2 soma parquet) is preferred for staging when it exists
    AND agrees with the primary on size; the primary still decides existence."""
    if row["action"] == "CITE" or row["source_type"] == "cite":
        return Resolved(row_id=row["row_id"], status="CITE", where=row["source"], kind="cite")
    if row["action"] == "SKIP":
        return Resolved(row_id=row["row_id"], status="SKIP", where=row["source"],
                        kind=row["source_type"])
    prim = _resolve_one(row["source_type"], row["source"], want_md5)
    prim.row_id = row["row_id"]
    alt = row.get("source_alt", "").strip()
    if alt and not alt.startswith("o2:"):
        a = _resolve_one("repo", alt, want_md5=False)
        if a.status == "LOCAL" and prim.size is not None and a.size == prim.size:
            prim.messages.append(f"local mirror {alt} matches size; staged from it")
            prim.local_copy = str(REPO / a.where)  # a.where may be absolute when mirrored
        elif a.status == "LOCAL" and prim.size is not None:
            prim.messages.append(f"local mirror {alt} DIFFERS in size ({a.size} vs {prim.size}); "
                                 f"ignoring it")
        elif a.status == "LOCAL" and prim.status == "REMOTE_UNVERIFIED":
            prim.messages.append(f"remote unverified; local mirror {alt} exists ({human(a.size)})")
    return prim


# --- inventory written by stage.py, read by describe / validate / upload ----------

INVENTORY_FIELDS = [
    "row_id", "tier", "action", "deposit_dir", "deposit_name", "staged_path", "source",
    "size_bytes", "md5", "content_type", "categories", "description", "restrict",
    "tabIngest", "role", "status",
]


def inventory_path(stage: Path) -> Path:
    return stage / "inventory.csv"


def read_inventory(stage: Path) -> list[dict]:
    p = inventory_path(stage)
    if not p.exists():
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def write_inventory(stage: Path, rows: list[dict]) -> None:
    p = inventory_path(stage)
    tmp = p.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, INVENTORY_FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in INVENTORY_FIELDS})
    tmp.replace(p)
