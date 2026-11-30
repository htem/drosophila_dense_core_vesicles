#!/usr/bin/env python3
"""Fetch the public single-cell atlases this paper reads, from GEO or Zenodo, to the folders the code expects.

The atlases are not part of the data deposit. data/sources/single_cell_sources.csv lists each file: GEO files are built from
their accession, and any other source gives its URL. Files land in <singlecell_root>/<folder>/, where singlecell_root is
$DCV_SINGLECELL_ROOT or the singlecell_root row of data/private/paths.csv.

    python3 python/fetch/fetch_single_cell_atlases.py                     # list files, sizes on the server and local state
    python3 python/fetch/fetch_single_cell_atlases.py --accession GSE162121 --execute
    python3 python/fetch/fetch_single_cell_atlases.py --execute           # everything; the listing prints the total

A partial download resumes. A finished file must match the size the server reports, or the script stops. `unpack` in the table
gunzips or untars where the code reads the unpacked file; `stream` marks a file that is only listed, never downloaded,
because the code that reads it streams the part it needs by HTTP byte range (the 30.7 GB and 4.0 GB mosquito h5ads that
python/dcv_appearance/pooled_pmf.py reads). Its size is left out of the download total.

This paper never re-hosts another lab's single-cell data. A file a script reads that is not public keeps a row with
`unpack` = not_public and a note saying whom to ask: the listing shows the note, fetching that row stops with it, and R
readers stop with it through dcv_single_cell_file() (R/startup/gcs_functions.R). Allen et al. 2026 is the case: GEO holds
the count matrices (GSE296540_RAW.tar), but the processed Seurat objects some scripts read
(GSE296540_central_brain_neuron__noKCs.rds, GSE296540_typeII.rds) are not in the GEO listing.

python/fetch/fetch_data.py --for <script> --get fetches the rows one script names, through fetch_row().
"""
import argparse, csv, os, subprocess, sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TABLE = os.path.join(REPO, "data", "sources", "single_cell_sources.csv")
PATHS = os.path.join(REPO, "data", "private", "paths.csv")


def singlecell_root():
    env = os.environ.get("DCV_SINGLECELL_ROOT", "")
    if env:
        return env
    if os.path.exists(PATHS):
        with open(PATHS) as f:
            for row in csv.reader(line for line in f if not line.startswith("#")):
                if row and row[0] == "singlecell_root":
                    return row[1]
    return ""


def url_of(row):
    if row["url"]:
        return row["url"]
    a = row["accession"]
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/{row['file']}"


def remote_size(url):
    """Bytes the server reports for url, or None if it does not answer. figshare refuses HEAD (403), so when HEAD fails
    the size is read from the Content-Range of a one-byte ranged GET."""
    out = subprocess.run(["curl", "-sIL", "--max-time", "40", url], capture_output=True, text=True).stdout
    sizes = [ln.split(":")[1].strip() for ln in out.lower().splitlines() if ln.startswith("content-length:")]
    ok = any(ln.startswith("http") and " 200" in ln for ln in out.lower().splitlines())
    if ok and sizes:
        return int(sizes[-1])
    out = subprocess.run(["curl", "-sL", "--max-time", "40", "-r", "0-0", "-o", os.devnull, "-D", "-", url],
                         capture_output=True, text=True).stdout
    ranges = [ln.split("/")[-1].strip() for ln in out.lower().splitlines() if ln.startswith("content-range:")]
    ok = any(ln.startswith("http") and " 206" in ln for ln in out.lower().splitlines())
    return int(ranges[-1]) if ok and ranges and ranges[-1].isdigit() else None


def fetch_row(r, root, size=None):
    """Download one table row to <root>/<folder>/<file> and unpack it; stop on a file that is not public."""
    if r["unpack"] == "not_public":
        sys.exit(f"{r['file']} ({r['dataset']}) is not public: {r['note']}")
    if r["unpack"] == "stream":
        print(f"  {r['file']}: streamed by the code that reads it, not downloaded", file=sys.stderr); return
    if not root:
        sys.exit("Set DCV_SINGLECELL_ROOT or the singlecell_root row of data/private/paths.csv")
    url = url_of(r)
    size = size or remote_size(url)
    if size is None:
        sys.exit(f"{url} did not answer")
    dest = os.path.join(root, r["folder"], r["file"])
    if os.path.exists(dest) and os.path.getsize(dest) == size:
        return
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    subprocess.run(["curl", "-L", "-C", "-", "--retry", "5", "-o", dest, url], check=True)
    if os.path.getsize(dest) != size:
        sys.exit(f"{dest}: {os.path.getsize(dest)} bytes, the server reports {size}")
    if r["unpack"] == "gunzip":
        subprocess.run(["gunzip", "-kf", dest], check=True)
    elif r["unpack"] == "tar":
        subprocess.run(["tar", "-xf", dest, "-C", os.path.dirname(dest)], check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accession", help="one accession; default all")
    ap.add_argument("--execute", action="store_true", help="download; without it, only list")
    a = ap.parse_args()
    root = singlecell_root()
    if a.execute and not root:
        sys.exit("Set DCV_SINGLECELL_ROOT or the singlecell_root row of data/private/paths.csv")
    rows = list(csv.DictReader(open(TABLE)))
    if a.accession:
        rows = [r for r in rows if r["accession"] == a.accession]
        if not rows:
            sys.exit(f"{a.accession} is not in {TABLE}")
    total, missing = 0, 0
    for r in rows:
        if r["unpack"] == "not_public":
            print(f"{r['accession']:<16} {r['file']:<62} {'NOT PUBLIC':>10} {r['note']}", flush=True)
            continue
        url = url_of(r); size = remote_size(url)
        if size is None:
            missing += 1
        if r["unpack"] != "stream":
            total += size or 0
        dest = os.path.join(root, r["folder"], r["file"]) if root else ""
        have = bool(dest) and os.path.exists(dest) and os.path.getsize(dest) == size
        tag = "have" if have else "streamed, not downloaded" if r["unpack"] == "stream" else ""
        print(f"{r['accession']:<16} {r['file']:<62} {('%.2f GB' % (size / 2**30)) if size else 'NO ANSWER':>10} {tag}", flush=True)
        if not a.execute or have or r["unpack"] == "stream":
            continue
        if size is None:
            print(f"  WARNING: {url} did not answer; skipped", file=sys.stderr); continue
        fetch_row(r, root, size)
    print(f"{len(rows)} files, {total / 2**30:.1f} GB to download (streamed files excluded); {missing} did not answer")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
