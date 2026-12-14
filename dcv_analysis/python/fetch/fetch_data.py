#!/usr/bin/env python3
"""Find or fetch the connectome and DCV files listed in data/sources/data_sources.csv.

data/sources/data_sources.csv says where each input lives, so moving a file to a new home means editing
its row and nothing else. This script is the one resolver: R reaches it through dcv_source_file()
(R/startup/gcs_functions.R), python imports it, and neither holds a bucket path of its own.

    python3 python/fetch/fetch_data.py --for R/analysis/cns_network_dcv_richness.R   # what one analysis reads
    python3 python/fetch/fetch_data.py --for R/analysis/cns_network_dcv_richness.R --get   # and fetch it
    python3 python/fetch/fetch_data.py banc_888_metrics.feather
    python3 python/fetch/fetch_data.py --path banc_888_metrics.feather   # as above, and print the local path
    python3 python/fetch/fetch_data.py --list                # what exists locally, by dataset
    python3 python/fetch/fetch_data.py --routes              # where each file would come from (no network)
    python3 python/fetch/fetch_data.py --dataset banc --max-gb 1   # a whole dataset, skipping large files
    python3 python/fetch/fetch_data.py --check               # compare every reachable remote with the table

Files are fetched lazily, one at a time, only when asked for. A file already on disk is used first:
<data_root>/<path below data/>, then the repo's local_path, then the O2 pin ($DCV_SSL_DATA1). Otherwise
the routes are tried in this order, and every skipped or failed route is reported with a WARNING:

    1. the exports bucket (source = gcs), if application-default credentials can read it. The check
       runs once per bucket and is cached for a day in ~/.cache/dcv_fetch/ (renewed on a new login);
    2. this paper's Dataverse deposit (deposit_path), doi:10.7910/DVN/AJTJKJ. While it is a draft it
       needs an API token, from $DATAVERSE_API_TOKEN or ~/.dataverse_api_key, sent only as the
       X-Dataverse-key header (on curl's stdin, never on a command line, on disk or in a log);
    3. the frozen BANC deposit, doi:10.7910/DVN/7WTH1N (source = dataverse);
    4. a public bucket that holds the same bytes (public_url). Warns: it is mutable.

Split files. A deposit_path ending _partNN.parquet names a table deposited as parts (x_part01.parquet,
...): all parts are downloaded into one folder at local_path, which pyarrow and arrow read as one table.
A deposit_path ending .zarr.zip names a zarr store deposited as one or more zips (x.zarr.part01.zip,
...): they are unzipped into one store at local_path. Each part is checked against the deposit's md5.

The table's `file` is the name the analyses read; the deposit may hold it under another name (deposit_path).
The BANC simple edgelist is the case that matters: the paper read one build, deposited as
banc_888_edgelist_simple_v3_dcv_paper.feather, and the public BANC file named banc_888_edgelist_simple_v3.feather
is a different file, so the row has no other route. Readers check their large inputs with pinned_input()
(python/common/pinned_input.py, R/startup/pinned_input.R).

Every single-file download is checked against the table's md5. Rows with source = stream are read IN
PLACE (e.g. the FAFB v14 EM volumes): listed for provenance, never downloaded. Rows with source =
derived are built by the script named in `location`. Single-cell atlases are not deposited here: --for
lists the data/sources/single_cell_sources.csv rows a script reads, and --get fetches them from GEO or Zenodo
through python/fetch/fetch_single_cell_atlases.py, or stops on a file that is not public.
O2 paths. Scripts that run on O2 name their inputs relative to the lab's O2 folders, through
o2_path() ($DCV_SSL_DATA1, set on the cluster) and connectome_path()
($DCV_CONNECTOMES, set on the cluster). On O2 the file is used where it is.
Elsewhere a file with a row here (matched on `location` for O2 files, on file name for connectome files)
resolves to that row's local copy, with a WARNING giving the command that fetches it from the deposit;
nothing is downloaded until asked, because the O2 steps name tables of up to 110 GB at start-up. Any other
file is an O2 working file: the path is returned with a WARNING that the step runs on O2 only. R reaches
these through dcv_o2_path() and dcv_connectome_path() (R/startup/o2_paths.R).

    python3 python/fetch/fetch_data.py --o2 fig2_step1/flags/detection_np_flag_triage_fafb.parquet

Needs only the standard library and curl, except the GCS route, which needs gcsfs.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/, for the shared packages
import argparse, base64, csv, hashlib, json, os, re, shutil, subprocess, sys, time, zipfile

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TABLE = os.path.join(REPO, "data", "sources", "data_sources.csv")
SINGLE_CELL_TABLE = os.path.join(REPO, "data", "sources", "single_cell_sources.csv")
PATHS_CSV = os.path.join(REPO, "data", "private", "paths.csv")
DATAVERSE_API = "https://dataverse.harvard.edu/api"
PINNED_EXPORTS = "pinned_exports_v2_20261027"
TOKEN_FILE = os.path.expanduser("~/.dataverse_api_key")
GCS_CACHE = os.path.expanduser("~/.cache/dcv_fetch/gcs_access.json")
GCS_CACHE_SECONDS = 24 * 3600

# This paper's deposit. DCV_DATAVERSE_DOI in the environment overrides it (e.g. to test another draft).
DCV_DATAVERSE_DOI = "doi:10.7910/DVN/AJTJKJ"

ROUTE_NAMES = {"gcs": "the exports bucket (GCS)", "deposit": "this paper's Dataverse deposit",
               "banc_dataverse": "the BANC Dataverse deposit", "public": "a public bucket"}

# In --path mode stdout carries the answer for R to read, so warnings travel there too, marked.
_path_mode = False
_warned = set()


def log(message):
    """Print progress, on stderr, so stdout stays machine-readable."""
    print(message, file=sys.stderr, flush=True)


def warn(message):
    """Say once, loudly, that something other than the preferred route is in use."""
    if message in _warned:
        return
    _warned.add(message)
    if _path_mode:
        print(f"WARN {message}", flush=True)
    else:
        log(f"WARNING: {message}")


def deposit_doi():
    """Return this paper's deposit DOI."""
    return os.environ.get("DCV_DATAVERSE_DOI", DCV_DATAVERSE_DOI)


def data_root():
    """Return the data root as R's dcv_path('data_root') has it: env var, then paths.csv, else ''."""
    root = os.environ.get("DCV_DATA_ROOT", "")
    if root or not os.path.exists(PATHS_CSV):
        return root
    with open(PATHS_CSV, newline="") as handle:
        for line in handle:
            key, _, value = line.partition(",")
            if key.strip() == "data_root":
                return value.strip()
    return ""


def md5_of(path):
    """Return the hex md5 of a local file."""
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    return digest.hexdigest()


def size_gb(row):
    return int(row["size_bytes"] or 0) / 1e9


# ---- split files -----------------------------------------------------------------------------------

def split_kind(row):
    """Return 'parquet' or 'zarr' if the deposit holds this row's file as parts, else ''."""
    if "_partNN." in row["deposit_path"]:
        return "parquet"
    if row["deposit_path"].endswith(".zarr.zip"):
        return "zarr"
    return ""


def part_pattern(deposit_path):
    """Return a regex matching the deposit paths of a split file's parts (dataverse/stage.py names them)."""
    if "_partNN." in deposit_path:
        return re.compile(re.escape(deposit_path).replace("_partNN", r"_part\d{2}") + "$")
    stem = re.escape(deposit_path[:-len(".zip")])
    return re.compile(stem + r"(\.part\d{2})?\.zip$")


# ---- O2 paths --------------------------------------------------------------------------------------

O2_DATA_DEFAULT = "/path/to/dcv_ssl"
O2_CONNECTOMES_DEFAULT = "/path/to/connectomes"


def o2_root():
    """The lab's DCV working folder on O2: $DCV_SSL_DATA1, else the default."""
    return os.environ.get("DCV_SSL_DATA1", O2_DATA_DEFAULT)


def connectomes_root():
    """The lab's connectome mirror on O2: $DCV_CONNECTOMES, else the default."""
    return os.environ.get("DCV_CONNECTOMES", O2_CONNECTOMES_DEFAULT)


def o2_row(kind, rel):
    """Return the data_sources row holding the public copy of an O2 file, or None."""
    rows = [r for r in read_table().values() if r["source"] != "stream"]
    if kind == "o2":
        want = "$DCV_SSL_DATA1/" + rel.lstrip("/")
        hits = [r for r in rows if r["location"].replace("${DCV_SSL_DATA1}", "$DCV_SSL_DATA1") == want]
    else:
        hits = [r for r in rows if r["file"] == os.path.basename(rel.rstrip("/"))]
    return hits[0] if len(hits) == 1 else None


def o2_path(*parts, kind="o2"):
    """Path of a file below the O2 folder (kind "o2") or the connectome mirror (kind "connectome"):
    the O2 copy when it exists, else the public copy's local path (warning with the fetch command), else
    the O2 path (warning that the step runs on O2 only). Never downloads."""
    rel = os.path.join(*parts)
    root = o2_root() if kind == "o2" else connectomes_root()
    here = os.path.join(root, rel)
    if os.path.exists(here):
        return here
    row = o2_row(kind, rel)
    if row is None or not row["local_path"]:
        warn(f"{here} is not on this machine and has no public copy in {TABLE}: this step runs on O2 only "
             "(set DCV_SSL_DATA1 / DCV_CONNECTOMES if your copy lives elsewhere). The tables it writes are in "
             "the repository or the Dataverse deposit; see data/PROVENANCE.tsv.")
        return here
    have = [c for c in local_candidates(row) if os.path.exists(c)]
    if have:
        return have[0]
    target = os.path.join(REPO, row["local_path"])
    warn(f"{here} is not on this machine; reading the public copy of {row['file']} at {target}. "
         f"Fetch it first: python3 python/fetch/fetch_data.py {row['file']}")
    return target


def connectome_path(*parts):
    """o2_path() for the connectome mirror ($DCV_CONNECTOMES)."""
    return o2_path(*parts, kind="connectome")


# ---- local copies ----------------------------------------------------------------------------------

def local_candidates(row):
    """Return the places a row's file may already be, in the order they are preferred."""
    found = []
    root = data_root()
    if root and row["local_path"].startswith("data/"):
        found.append(os.path.join(root, row["local_path"][len("data/"):]))
    found.append(os.path.join(REPO, row["local_path"]))
    cluster = os.environ.get("DCV_SSL_DATA1", "")
    if cluster:
        found.append(os.path.join(cluster, PINNED_EXPORTS, row["file"]))
        if "DCV_SSL_DATA1" in row["location"]:
            found.append(re.sub(r"\$\{?DCV_SSL_DATA1\}?", cluster, row["location"]))
    return found


def local_copy(row, strict):
    """Return the path of a copy already on disk, or ''. A file whose md5 differs stops a strict run."""
    for path in local_candidates(row):
        if not os.path.exists(path):
            continue
        if os.path.isdir(path):  # a folder of parquet parts or a zarr store; fetch() only writes complete ones
            log(f"ok       {row['file']} ({path}, a folder: not md5-checked)")
            return path
        found = md5_of(path) if row["md5"] else ""
        if found == row["md5"]:
            log(f"ok       {row['file']} ({path})")
            return path
        if found in row["equivalent_md5"].split(";"):  # another build; the columns in common are identical
            log(f"ok       {row['file']} ({path}, the equivalent build {found}; see the note in the table)")
            return path
        if strict:
            sys.exit(f"{path} exists with a different md5. Move it aside to refetch it; "
                     "this script does not overwrite data it cannot identify.")
        warn(f"{path} differs from the recorded {row['file']} (md5 {row['md5']}). It is being used "
             "anyway, so results from it are not the recorded vintage.")
        return path
    return ""


# ---- route 1: GCS, only if the credentials work -----------------------------------------------------

def adc_file():
    return os.environ.get("GOOGLE_APPLICATION_CREDENTIALS",
                          os.path.expanduser("~/.config/gcloud/application_default_credentials.json"))


def probe_gcs(address):
    """Return '' if application-default credentials can read one gs:// object, else why not."""
    code = "import sys, gcsfs; gcsfs.GCSFileSystem(token='google_default').info(sys.argv[1])"
    try:
        run = subprocess.run([sys.executable, "-c", code, address[len("gs://"):]],
                             capture_output=True, text=True, timeout=30)
    except subprocess.TimeoutExpired:
        return "the credential check timed out after 30 s"
    if run.returncode == 0:
        return ""
    last_line = (run.stderr.strip().splitlines() or ["no error message"])[-1]
    if "No module named" in last_line:
        return f"gcsfs is not installed for {sys.executable} (pip install gcsfs)"
    return f"the credentials cannot read it ({last_line[:200]})"


_gcs_reason = {}


def gcs_unavailable(address):
    """Return '' if GCS can serve this object, else the reason. One check per bucket, cached for a day."""
    bucket = address[len("gs://"):].split("/")[0]
    if bucket in _gcs_reason:
        return _gcs_reason[bucket]
    adc = adc_file()
    if not os.path.exists(adc):
        reason = "no application-default credentials (run: gcloud auth application-default login)"
    else:
        try:
            with open(GCS_CACHE) as handle:
                cache = json.load(handle)
        except (OSError, ValueError):
            cache = {}
        hit = cache.get(bucket)
        login_time = os.path.getmtime(adc)
        if hit and hit["login_time"] == login_time and time.time() - hit["checked"] < GCS_CACHE_SECONDS:
            reason = hit["reason"]
        else:
            reason = probe_gcs(address)
            if "timed out" not in reason:  # a slow network says nothing about the grant
                cache[bucket] = {"reason": reason, "login_time": login_time, "checked": time.time()}
                os.makedirs(os.path.dirname(GCS_CACHE), exist_ok=True)
                with open(GCS_CACHE, "w") as handle:
                    json.dump(cache, handle)
    _gcs_reason[bucket] = reason
    return reason


# ---- routes 2 and 3: Harvard Dataverse ---------------------------------------------------------------

def dataverse_token():
    """Return the Dataverse API token, or ''. It is only ever passed to curl() below."""
    token = os.environ.get("DATAVERSE_API_TOKEN", "").strip()
    if not token and os.path.exists(TOKEN_FILE):
        with open(TOKEN_FILE) as handle:
            token = handle.read().strip()
    return token


def curl(arguments, token="", **options):
    """Run curl. A token travels on stdin as a header, so it is never on a command line or on disk."""
    options.setdefault("text", True)
    if not token:
        return subprocess.run(["curl", *arguments], stdin=subprocess.DEVNULL, **options)
    return subprocess.run(["curl", "-H", "@-", *arguments], input=f"X-Dataverse-key: {token}\n", **options)


def dataverse_download(file_id, partial, token=""):
    """Download a Dataverse file in its original format. A redirect to the storage host is followed
    without the token, so the token goes only to dataverse.harvard.edu."""
    url = f"{DATAVERSE_API}/access/datafile/{file_id}?format=original"
    run = curl(["-sS", "--fail", "--retry", "3", "-o", partial, "-w", "%{redirect_url}", url], token,
               capture_output=True, check=True)
    redirect = run.stdout.strip()
    if redirect:
        curl(["-sSL", "--fail", "--retry", "3", "-o", partial, redirect], check=True)


def record_md5(record):
    """Return the md5 Dataverse holds for a file record (of the original upload)."""
    checksum = record.get("checksum") or {}
    return checksum.get("value", "") if checksum.get("type") == "MD5" else record.get("md5", "")


_deposit_files, _deposit_error = None, ""


def deposit_files():
    """Return this paper's deposit as {path inside the dataset: file record}; raise if it cannot be listed."""
    global _deposit_files, _deposit_error
    if _deposit_files is None and not _deposit_error:
        token = dataverse_token()
        version = ":latest" if token else ":latest-published"
        url = f"{DATAVERSE_API}/datasets/:persistentId/versions/{version}/files?persistentId={deposit_doi()}"
        run = curl(["-sSL", "--fail", url], token, capture_output=True, text=True)
        if run.returncode:
            _deposit_error = (f"{deposit_doi()} could not be listed (curl exit {run.returncode}"
                              + ("" if token else "; while it is an unpublished draft it needs a token in "
                                 "$DATAVERSE_API_TOKEN or ~/.dataverse_api_key") + ")")
        else:
            _deposit_files = {}
            for entry in json.loads(run.stdout)["data"]:
                record = entry["dataFile"]
                # An ingested table is listed under its archival .tab name; the deposit path is the upload's.
                name = record.get("originalFileName") or record["filename"]
                label = entry.get("directoryLabel", "")
                _deposit_files[f"{label}/{name}" if label else name] = record
    if _deposit_error:
        raise LookupError(_deposit_error)
    return _deposit_files


def deposit_parts(row):
    """Return [(deposit path, record)] for a row: its one file, or every part of a split file."""
    files = deposit_files()
    if not split_kind(row):
        if row["deposit_path"] not in files:
            raise LookupError(f"{row['deposit_path']} is not in {deposit_doi()}")
        return [(row["deposit_path"], files[row["deposit_path"]])]
    pattern = part_pattern(row["deposit_path"])
    parts = sorted((path, record) for path, record in files.items() if pattern.match(path))
    if not parts:
        raise LookupError(f"no parts of {row['deposit_path']} in {deposit_doi()}")
    return parts


# ---- route dispatch ----------------------------------------------------------------------------------

def routes(row):
    """Return the remote routes open to a row, best first, as (kind, address)."""
    found = []
    if row["source"] == "gcs":
        found.append(("gcs", row["location"]))
    if row["deposit_path"]:
        found.append(("deposit", row["deposit_path"]))
    if row["source"] == "dataverse":
        found.append(("banc_dataverse", row["location"]))
    if row["public_url"]:
        found.append(("public", row["public_url"]))
    return found


def unavailable(kind, address):
    """Return '' if a route can be tried, else why not (said once per cause, not per file)."""
    if kind == "gcs":
        reason = gcs_unavailable(address)
        return f"no access to gs://{address[5:].split('/')[0]}: {reason}" if reason else ""
    if kind == "deposit":
        try:
            deposit_files()
        except LookupError as error:
            return str(error)
    return ""


class Md5Mismatch(Exception):
    """A route served bytes other than the recorded ones: the next route may still hold them."""


def checked_download(kind, address, partial, expected_md5, label):
    """Download one file to `partial` and stop if its md5 is not the expected one."""
    if kind == "gcs":
        import gcsfs
        gcsfs.GCSFileSystem(token="google_default").get(address[len("gs://"):], partial)
    elif kind == "banc_dataverse":
        dataverse_download(address.rsplit("/", 1)[1], partial)
    else:  # public
        curl(["-sSL", "--fail", "--retry", "3", "-o", partial, address], check=True)
    if expected_md5 and md5_of(partial) != expected_md5:
        raise Md5Mismatch(f"{label} there is not the recorded file (md5 {expected_md5}); it has changed at source")


def fetch_from_deposit(row, target):
    """Download a row's file from this paper's deposit: one file, or all parts into one folder or store."""
    token = dataverse_token()
    parts = deposit_parts(row)
    kind = split_kind(row)
    if not kind:
        path, record = parts[0]
        partial = target + ".partial"
        dataverse_download(record["id"], partial, token)
        expected = row["md5"] or record_md5(record)
        if expected and md5_of(partial) != expected:
            raise Md5Mismatch(f"{deposit_doi()}:{path} is not the recorded file (md5 {expected})")
        os.replace(partial, target)
        return target
    # Parts land in <target>.partial/ and the folder is renamed only when complete, so a folder at
    # local_path is always whole. Parts already downloaded with the right md5 are kept (a resumable fetch).
    folder = target + ".partial"
    os.makedirs(folder, exist_ok=True)
    for number, (path, record) in enumerate(parts, start=1):
        part_file = os.path.join(folder, os.path.basename(path))
        if os.path.exists(part_file) and md5_of(part_file) == record_md5(record):
            continue
        log(f"  part {number} of {len(parts)}: {os.path.basename(path)} ({record.get('filesize', 0) / 1e9:.2f} GB)")
        dataverse_download(record["id"], part_file + ".partial", token)
        if md5_of(part_file + ".partial") != record_md5(record):
            os.remove(part_file + ".partial")
            raise Md5Mismatch(f"part {path} does not match the md5 {deposit_doi()} lists for it")
        os.replace(part_file + ".partial", part_file)
    if kind == "parquet":
        os.replace(folder, target)
        return target
    # zarr: every zip holds paths under <store name>/, so unzipping all of them into one place rebuilds it
    unzipped = folder + "_unzipped"
    for path, _ in parts:
        with zipfile.ZipFile(os.path.join(folder, os.path.basename(path))) as archive:
            archive.extractall(unzipped)
    stores = os.listdir(unzipped)
    if len(stores) != 1:
        sys.exit(f"{row['file']}: expected one zarr store in the zips, found {stores}")
    os.replace(os.path.join(unzipped, stores[0]), target)
    shutil.rmtree(unzipped)
    shutil.rmtree(folder)
    return target


def fetch(row, strict=True):
    """Return the local path of a row's file (or folder), fetching it if no copy is on disk.

    A local copy whose md5 disagrees with the table stops the run when strict, and otherwise is used
    with a warning. Stopping is right for a deliberate fetch; the loaders use whatever copy a machine
    holds, and must say that it is not the recorded one.
    """
    if row["source"] == "derived":  # built from other rows by the script named in `location`
        # The script decides whether an existing file is current.
        subprocess.run([sys.executable, os.path.join(REPO, row["location"])], check=True, stdout=sys.stderr)
        return os.path.join(REPO, row["local_path"])
    found = local_copy(row, strict)
    if found:
        return found
    if not routes(row):
        sys.exit(f"{row['file']}: not on this machine and no public route exists ({row['source']}: "
                 f"{row['location'] or 'in the deposit only'}). See data/sources/data_sources.csv.")
    target = os.path.join(REPO, row["local_path"])
    os.makedirs(os.path.dirname(target), exist_ok=True)
    tried = []
    for kind, address in routes(row):
        reason = unavailable(kind, address)
        if reason:
            warn(f"skipping {ROUTE_NAMES[kind]}: {reason}. Trying the next route.")
            tried.append(kind)
            continue
        if kind == "public":
            warn(f"{row['file']}: reading from a public bucket, which is not an archive and can change ({address}).")
        log(f"fetching {row['file']} ({size_gb(row):.2f} GB) from {ROUTE_NAMES[kind]}")
        try:
            if kind == "deposit":
                return fetch_from_deposit(row, target)
            checked_download(kind, address, target + ".partial", row["md5"], row["file"])
            os.replace(target + ".partial", target)
            return target
        except (OSError, LookupError, subprocess.CalledProcessError, ImportError, Md5Mismatch) as error:
            if os.path.isfile(target + ".partial"):
                os.remove(target + ".partial")
            warn(f"{row['file']}: {ROUTE_NAMES[kind]} failed ({type(error).__name__}: {error}). Trying the next route.")
            tried.append(kind)
    sys.exit(f"{row['file']}: no route supplied the recorded file (tried {tried}; see the warnings above). If a "
             "source has changed, update the table only after checking what changed: the paper's numbers rest on it.")


def np_truth_file(file_name):
    """Return the local path of a file from the drosophila_neuropeptides repo (neuropeptide ground truth).

    A local clone wins, so edits made there reach the paper: $DROSOPHILA_NEUROPEPTIDES, then the
    np_ground_truth key ($DCV_NP_GROUND_TRUTH or data/private/paths.csv). With no clone, a file with a
    row in data/sources/data_sources.csv is fetched at the commit the paper used; any other file needs the
    clone and stops. np_truth_file() in R/startup/gcs_functions.R is the R twin.
    """
    from common.dcv_paths import dcv_path
    clones = [("DROSOPHILA_NEUROPEPTIDES", os.environ.get("DROSOPHILA_NEUROPEPTIDES", "")),
              ("np_ground_truth", dcv_path("np_ground_truth", default=""))]
    for setting, root in clones:
        if not root:
            continue
        path = os.path.join(root, file_name)
        if os.path.exists(path):
            log(f"np_truth_file: {file_name} from the LOCAL drosophila_neuropeptides clone ({setting}): {path}")
            return path
        warn(f"np_truth_file: {setting} points at {root!r}, which has no {file_name}; trying the next source.")
    table = read_table()
    if file_name not in table:
        sys.exit(f"np_truth_file: {file_name} is read from a local drosophila_neuropeptides clone only (no row in "
                 f"{TABLE}). Clone github.com/flyconnectome/drosophila_neuropeptides and set "
                 "DROSOPHILA_NEUROPEPTIDES or the np_ground_truth key in data/private/paths.csv.")
    warn(f"np_truth_file: no local drosophila_neuropeptides clone (set DROSOPHILA_NEUROPEPTIDES or the "
         f"np_ground_truth key to use one); FETCHING {file_name} at the commit recorded in {TABLE}.")
    path = fetch(table[file_name], strict=False)
    log(f"np_truth_file: {file_name} FETCHED via python/fetch/fetch_data.py: {path}")
    return path


def remote_md5(kind, address):
    """Return the md5 a route's host reports for its file (for --check)."""
    if kind == "banc_dataverse":
        doi, file_id = address.rsplit("/", 1)
        raw = curl(["-sSL", "--fail", f"{DATAVERSE_API}/datasets/:persistentId/?persistentId={doi}"],
                   capture_output=True, text=True, check=True).stdout
        for entry in json.loads(raw)["data"]["latestVersion"]["files"]:
            if str(entry["dataFile"]["id"]) == file_id:
                return record_md5(entry["dataFile"])
        raise LookupError(f"file id {file_id} not in {doi}")
    if kind == "deposit":
        return record_md5(deposit_files()[address])  # a split row raises KeyError: its parts have their own md5s
    if kind == "public":
        head = curl(["-sSIL", "--fail", address], capture_output=True, text=True, check=True).stdout
        match = re.search(r"x-goog-hash:\s*md5=(\S+)", head, re.I)
        if not match:
            raise LookupError("the host reports no md5")
        return base64.b64decode(match.group(1)).hex()
    reason = gcs_unavailable(address)
    if reason:
        raise LookupError(reason)
    import gcsfs
    info = gcsfs.GCSFileSystem(token="google_default").info(address[len("gs://"):])
    return base64.b64decode(info["md5Hash"]).hex() if info.get("md5Hash") else ""


def check(rows):
    """Compare each reachable route's md5 with the table; print what was and was not reachable."""
    moved, skipped, checked = [], [], 0
    for row in rows:
        for kind, address in routes(row):
            try:
                reported = remote_md5(kind, address)
            except Exception as error:
                skipped.append(f"{row['file']} [{kind}]: {type(error).__name__}")
                continue
            checked += 1
            if reported and row["md5"] and reported != row["md5"]:
                moved.append(f"{row['file']} [{kind}]")
    print(f"{len(rows)} rows, {checked} routes checked, {len(moved)} changed at source: {moved}")
    print(f"{len(skipped)} routes not reachable from here: {skipped}")
    return 1 if moved else 0


# ---- --for: the rows one script reads ------------------------------------------------------------------

# The resolvers name files in their examples; they read only what a caller asks for, so they are not scanned.
RESOLVERS = {"python/fetch/fetch_data.py", "python/fetch/fetch_single_cell_atlases.py", "R/startup/gcs_functions.R"}


def script_and_helpers(script):
    """Return {path: text} for a script and every repo file it source()s or imports, recursively."""
    texts, queue = {}, [os.path.relpath(os.path.abspath(script), REPO)]
    while queue:
        path = queue.pop()
        full = os.path.join(REPO, path)
        if path in texts or not os.path.isfile(full):
            continue
        with open(full, errors="replace") as handle:
            texts[path] = handle.read()
        queue += re.findall(r"""source\(\s*["']([^"']+\.R)["']""", texts[path])
        for module in re.findall(r"^\s*(?:from|import)\s+([A-Za-z_]\w*)", texts[path], re.M):
            queue.append(os.path.join(os.path.dirname(path), module + ".py"))
    return texts


def name_patterns(file_name):
    """Return regexes that find a file named in code: its name, its stem as a whole word, or the part
    after the dataset version as a quoted string, as in paste0(banc.version, "_meta.feather")."""
    stem = re.sub(r"(\.gz)?$", "", file_name).rsplit(".", 1)[0]
    found = [re.escape(file_name), r"(?<![\w.])" + re.escape(stem) + r"(?![\w])"]
    after_version = re.sub(r"^(banc_888|fafb_783)", "", file_name)
    if after_version != file_name:
        found.append(r"""["']""" + re.escape(after_version) + r"""["']""")
    return [re.compile(pattern) for pattern in found]


def rows_for(script):
    """Return [(table, row, files that name it)] for the data_sources and single-cell rows a script names."""
    texts = script_and_helpers(script)
    if not texts:
        sys.exit(f"--for: {script} is not a file")
    found = []
    with open(SINGLE_CELL_TABLE, newline="") as handle:
        single_cell = list(csv.DictReader(handle))
    for table, rows in (("data", read_table().values()), ("single_cell", single_cell)):
        for row in rows:
            patterns = name_patterns(row["file"])
            hits = [path for path, text in texts.items()
                    if path not in RESOLVERS and any(p.search(text) for p in patterns)]
            if hits:
                found.append((table, row, hits))
    return found, sorted(texts)


def describe(table, row):
    """One line saying where a row would come from."""
    if table == "single_cell":
        if row["unpack"] == "not_public":
            return f"NOT PUBLIC: {row['note']}"
        return f"single-cell atlas {row['accession']} ({row['dataset']})"
    if row["source"] == "stream":
        return f"streamed in place: {row['location']}"
    if row["source"] == "derived":
        return f"built by {row['location']}"
    have = "local" if any(os.path.exists(p) for p in local_candidates(row)) else "absent"
    return f"{have}, {size_gb(row):.2f} GB, routes: {' -> '.join(k for k, _ in routes(row)) or 'NONE'}"


def fetch_for(script, get):
    """List (and with get, fetch) the rows a script reads. Returns the exit status."""
    found, scanned = rows_for(script)
    log(f"scanned {len(scanned)} file(s): {', '.join(scanned)}")
    log("names built at run time from variables other than the dataset version are not seen by this scan")
    for table, row, hits in found:
        print(f"{row['file']}\t{describe(table, row)}\t(named in {', '.join(hits)})")
    if not found:
        print(f"{script} names no row of data/sources/data_sources.csv or data/sources/single_cell_sources.csv")
    if not get:
        return 0
    stopped = []
    for table, row, _ in found:
        if table == "data" and row["source"] != "stream":
            fetch(row)
        elif table == "single_cell":
            from fetch import fetch_single_cell_atlases as atlases
            try:
                atlases.fetch_row(row, atlases.singlecell_root())
            except SystemExit as stop:
                stopped.append(f"{row['file']}: {stop}")
    for message in stopped:
        log(f"NOT FETCHED  {message}")
    return 1 if stopped else 0


def read_table():
    """Return data/sources/data_sources.csv as a dict of rows keyed on file name."""
    with open(TABLE, newline="") as handle:
        return {row["file"]: row for row in csv.DictReader(handle)}


def main():
    global _path_mode
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="*")
    parser.add_argument("--for", dest="script", help="list the rows this script (and what it sources) names")
    parser.add_argument("--get", action="store_true", help="with --for, fetch those rows")
    parser.add_argument("--dataset", choices=["banc", "fafb", "dcv"])
    parser.add_argument("--max-gb", type=float, default=float("inf"))
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--routes", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--path", action="store_true", help="print the local path of each named file, fetching if absent")
    parser.add_argument("--o2", action="store_true", help="the files are paths below $DCV_SSL_DATA1: print where each is read from")
    parser.add_argument("--connectome", action="store_true", help="the files are paths below $DCV_CONNECTOMES: as --o2")
    args = parser.parse_args()
    _path_mode = args.path or args.o2 or args.connectome
    if args.o2 or args.connectome:
        if not args.files:
            parser.error("--o2 / --connectome need paths")
        for rel in args.files:
            print(o2_path(rel, kind="o2" if args.o2 else "connectome"))
        return
    if args.script:
        sys.exit(fetch_for(args.script, args.get))
    if args.get:
        parser.error("--get goes with --for")
    rows = list(read_table().values())
    chosen = [r for r in rows if (not args.files or r["file"] in args.files)
              and (not args.dataset or r["dataset"] == args.dataset)]
    if args.files and len(chosen) != len(set(args.files)):
        sys.exit(f"not in {TABLE}: {sorted(set(args.files) - {r['file'] for r in chosen})}")
    streamed = [r for r in chosen if r["source"] == "stream"]
    if args.list:
        for r in streamed:
            print(f"stream  {r['dataset']:5} {'stream':12} {'':>10}  {r['file']}  (read in place: {r['location']})")
        for r in (r for r in chosen if r["source"] != "stream"):
            have = "local " if any(os.path.exists(p) for p in local_candidates(r)) else "absent"
            print(f"{have}  {r['dataset']:5} {r['source']:12} {size_gb(r):7.2f} GB  {r['file']}")
    elif args.routes:
        for r in streamed:
            print(r["file"], "STREAMED IN PLACE: " + r["location"], sep="\t")
        for r in (r for r in chosen if r["source"] != "stream"):
            print(r["file"], " -> ".join(kind for kind, _ in routes(r)) or "NO REMOTE ROUTE", sep="\t")
    elif args.check:
        if streamed:
            log(f"not checked  {len(streamed)} streamed row(s): read in place, no md5")
        sys.exit(check([r for r in chosen if r["source"] != "stream"]))
    elif args.path:
        if not args.files:
            parser.error("--path needs file names")
        if streamed:
            sys.exit(f"streamed row(s) have no local path; read them in place: {[r['location'] for r in streamed]}")
        for r in chosen:
            print(fetch(r, strict=False))
    elif not (args.files or args.dataset):
        parser.error("name files, --for a script or --dataset, or use --list / --routes / --check")
    else:
        not_fetched = []
        for r in streamed:
            log(f"skipped  {r['file']}: streamed in place ({r['location']}), never downloaded")
        for r in (r for r in chosen if r["source"] != "stream"):
            if size_gb(r) > args.max_gb:
                log(f"skipped  {r['file']}: larger than --max-gb")
                continue
            try:
                fetch(r)
            except (SystemExit, subprocess.CalledProcessError) as stop:
                if args.files:  # a file asked for by name is the whole job, so its failure ends the run
                    raise
                # One file with no route yet must not stop a dataset fetch from reaching the rest.
                log(f"not fetched  {r['file']}: {stop}")
                not_fetched.append(r["file"])
        if not_fetched:
            sys.exit(f"{len(not_fetched)} file(s) not fetched: {', '.join(not_fetched)}")


if __name__ == "__main__":
    main()
