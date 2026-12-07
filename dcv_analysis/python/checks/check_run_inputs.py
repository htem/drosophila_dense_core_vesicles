#!/usr/bin/env python3
"""check_run_inputs.py -- the tables of data/derived/npdcv_run/run_inputs.tsv come from the fetched O2 run, not from the checkout.

These are tables Figure 3 / S10-S12 read that used to be read as checked out (made on an earlier NP-DCV call or the published
skeletons) because no stage made them. Each row says where the table must come from:
  fetch   placed by O2 script npdcv/laptop_fetch.py from the run's collect or collect_extra: its content must be what the fetch recorded
          (md5 in data/derived/npdcv_run/fetch_files.json; a placed file keeps its O2 modification time, so its age says nothing)
  laptop  written by a step of O2 script npdcv/laptop_rebuild.sh after the fetch: newer than data/derived/npdcv_run/fetch.json

    python3 python/checks/check_run_inputs.py fetch     before the rebuild: the fetch rows (laptop_rebuild.sh stops on a failure)
    python3 python/checks/check_run_inputs.py           after it: every row
Exit 1 with one line per failure. No fetch record (a checkout that fetched nothing) is a failure, not a skipped test.
"""
import csv, hashlib, json, os, sys, time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(REPO)
MAN = "data/derived/npdcv_run/run_inputs.tsv"; FETCH = "data/derived/npdcv_run/fetch.json"; FILES = "data/derived/npdcv_run/fetch_files.json"


def md5(f):
    h = hashlib.md5()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


when = lambda t: time.strftime("%d %b %H:%M", time.localtime(t))
only_fetch = sys.argv[1:] == ["fetch"]
if not (os.path.exists(FETCH) and os.path.exists(FILES)):
    sys.exit(f"FAIL: {FETCH} or {FILES} ABSENT -- no O2 run was fetched into this tree (python3 O2 script npdcv/laptop_fetch.py RUN), "
             f"so every table of {MAN} is the checkout's copy")
fj = json.load(open(FETCH)); placed = json.load(open(FILES)).get("md5", {}); stamp = os.path.getmtime(FETCH)
rows = [r for r in csv.DictReader(open(MAN), delimiter="\t") if not (only_fetch and r["from"] != "fetch")]
bad = []
for r in rows:
    f = r["path"]
    if not os.path.isfile(f):
        bad.append(f"{f}: ABSENT ({r['by']})"); continue
    if r["from"] == "fetch":
        if f not in placed:
            bad.append(f"{f}: NOT PLACED BY THE FETCH -- the file here is the checkout's ({when(os.path.getmtime(f))}); it is made by {r['by']}"
                       + ("" if fj.get("extra", False) else "; the run had no collect_extra when it was fetched"))
        elif md5(f) != placed[f]:
            bad.append(f"{f}: CHANGED since the fetch placed it (md5 differs)")
    elif r["from"] == "laptop":
        if os.path.getmtime(f) < stamp:
            bad.append(f"{f}: OLDER THAN THE FETCH ({when(os.path.getmtime(f))} < {when(stamp)}) -- {r['by']} did not run after the fetch")
    else:
        bad.append(f"{f}: unknown source '{r['from']}' in {MAN}")
print(f"run inputs: {len(rows)} tables of {MAN} checked against the fetch of {when(stamp)} ({fj.get('run')}; collect_extra "
      f"{'laid over' if fj.get('extra') else 'ABSENT at the fetch'})" + (" [fetch rows only]" if only_fetch else ""))
if bad:
    print(f"FAIL: {len(bad)} table(s) are not from this run:")
    for b in bad:
        print("  " + b)
    sys.exit(1)
print("PASS")
