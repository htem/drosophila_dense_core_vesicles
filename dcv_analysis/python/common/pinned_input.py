"""Check a large input against the size and md5 in data/sources/data_sources.csv before reading it.

    from common.pinned_input import pinned_input
    edges = pd.read_feather(pinned_input("data/banc/banc_888_edgelist_simple_v3.feather"))

Stops when the file on disk is not the one the paper read, naming the expected and the found bytes.
DCV_PINNED_INPUTS=warn turns the stop into a warning (e.g. to run an analysis on another build on purpose).
R/startup/pinned_input.R is the R twin; python/checks/check_pinned_inputs.py checks every file at once.
"""
import csv
import hashlib
import os
import sys

from common.dcv_paths import REPO

TABLE = os.path.join(REPO, "data", "sources", "data_sources.csv")
_checked = set()   # files already checked in this process, by path, size and mtime


def read_pins():
    """Return the data_sources rows that name one local file, keyed on that file's name."""
    with open(TABLE, newline="") as handle:
        return {os.path.basename(row["local_path"]): row for row in csv.DictReader(handle) if row["local_path"]}


def accepted_md5(row):
    """Return the recorded md5, then those of other builds whose columns in common were found identical."""
    return [md5 for md5 in [row["md5"], *row["equivalent_md5"].split(";")] if md5]


def md5_of(path):
    """Return the hex md5 of a local file."""
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    return digest.hexdigest()


def compare(path, row):
    """Return (status, size, md5): status is 'match', 'equivalent' or 'MISMATCH'; md5 is '' if none is recorded."""
    size, accepted = os.path.getsize(path), accepted_md5(row)
    if not accepted:
        return ("match" if str(size) == row["size_bytes"] else "MISMATCH"), size, ""
    found = md5_of(path)
    if found == row["md5"]:
        return "match", size, found
    return ("equivalent" if found in accepted else "MISMATCH"), size, found


def pinned_input(path):
    """Return `path` unchanged once its bytes are known to match the table.

    `path` is a file whose name is the local_path file name of a data_sources.csv row. An absent file is
    returned as it is, so the caller's own handling of a missing input still applies.
    """
    if not os.path.exists(path):
        return path
    row = read_pins().get(os.path.basename(path))
    if row is None:
        sys.exit(f"pinned_input: {os.path.basename(path)} has no row in data/sources/data_sources.csv.")
    stat = os.stat(path)
    key = (os.path.realpath(path), stat.st_size, stat.st_mtime)
    if key in _checked:
        return path
    status, size, found = compare(path, row)
    if status == "MISMATCH":
        text = (f"pinned_input: {path} is not the file the paper read.\n"
                f"  expected {row['size_bytes']} bytes, md5 {row['md5']}\n  found    {size} bytes, md5 {found}\n"
                f"  Move it aside and run: python3 python/fetch/fetch_data.py {row['file']}\n"
                "  (DCV_PINNED_INPUTS=warn reads it anyway.)")
        if os.environ.get("DCV_PINNED_INPUTS") != "warn":
            sys.exit(text)
        print("WARNING " + text, file=sys.stderr, flush=True)
    _checked.add(key)
    return path
