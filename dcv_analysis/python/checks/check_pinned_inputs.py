#!/usr/bin/env python3
"""Compare every input of data/sources/data_sources.csv that is on this disk with its recorded size and md5.

    python3 python/checks/check_pinned_inputs.py

Prints one line per file present: match, equivalent (another build whose columns in common with the recorded
one were compared and are identical; equivalent_md5 in the table) or MISMATCH, then how many files are absent.
Exits 1 on a mismatch. A fresh clone has no inputs on disk yet; that is reported and is not a failure.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO  # noqa: E402
from common.pinned_input import compare, read_pins  # noqa: E402


def main():
    counts, absent, folders = {"match": 0, "equivalent": 0, "MISMATCH": 0}, 0, []
    for row in read_pins().values():
        path = os.path.join(REPO, row["local_path"])
        if os.path.isdir(path):   # a table deposited in parts; each part is checked when it is fetched
            folders.append(row["file"])
            continue
        if not os.path.exists(path):
            absent += 1
            continue
        status, size, found = compare(path, row)
        counts[status] += 1
        print(f"{status:10}  {row['local_path']}  {size:,} bytes  {'md5 ' + found if found else 'no md5 recorded'}")
        if status != "match":
            print(f"{'':10}  recorded: {int(row['size_bytes']):,} bytes, md5 {row['md5']}")
    print(f"{counts['match']} match, {counts['equivalent']} equivalent, {counts['MISMATCH']} mismatch; "
          f"{absent} recorded files not on this disk; folders not compared: {folders or 'none'}")
    if not sum(counts.values()):
        print("NOTHING COMPARED: no recorded input is on this disk yet; python/fetch/fetch_data.py downloads them")
    return 1 if counts["MISMATCH"] else 0


if __name__ == "__main__":
    sys.exit(main())
