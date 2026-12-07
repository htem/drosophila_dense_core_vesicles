#!/usr/bin/env python3
"""check_held_inputs.py -- the tables the Figure 3 / S10-S12 rebuild reads and the O2 run did NOT make (data/derived/npdcv_run/held_inputs.tsv:
path, md5, made, reason) are the files they are meant to be.

For every row: the file exists here; its md5 equals the pinned md5 of the manifest (when one is given); and it equals the md5 of
the copy the O2 run read (data/derived/npdcv_run/held_inputs_o2.md5, written by O2 script npdcv/collect.sh and placed by
laptop_fetch.py). A file that differs, or is absent on either side, is listed and the check exits 1. Without the O2 list the
check FAILS unless --no-o2 is given (then only the pins are checked, and it says so).
Writes data/derived/npdcv_run/held_inputs.json (path, md5, made, reason), which R/startup/held_inputs.R quotes in the sidecars.

    python3 python/checks/check_held_inputs.py [--no-o2]
"""
import csv, hashlib, json, os, sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(REPO)
MAN = "data/derived/npdcv_run/held_inputs.tsv"; O2 = "data/derived/npdcv_run/held_inputs_o2.md5"; OUT = "data/derived/npdcv_run/held_inputs.json"


def md5(f):
    h = hashlib.md5()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


no_o2 = "--no-o2" in sys.argv[1:]
rows = list(csv.DictReader(open(MAN), delimiter="\t"))
o2 = None
if os.path.exists(O2):
    o2 = dict(reversed(ln.rstrip("\n").split("\t", 1)) for ln in open(O2) if ln.strip())
elif not no_o2:
    sys.exit(f"FAIL: {O2} ABSENT -- the held inputs cannot be compared with the copies the O2 run read "
             "(O2 script npdcv/collect.sh writes it; python3 O2 script npdcv/laptop_fetch.py places it). --no-o2 checks the pins only.")
bad, rec = [], []
for r in rows:
    f = r["path"]
    if not os.path.isfile(f):
        bad.append(f"{f}: ABSENT here"); continue
    m = md5(f)
    if r["md5"] and m != r["md5"]:
        bad.append(f"{f}: md5 {m} is not the pinned {r['md5']} ({MAN})")
    if o2 is not None:
        if f not in o2:
            bad.append(f"{f}: not in {O2} (the O2 list was written from another manifest)")
        elif o2[f] == "ABSENT":
            bad.append(f"{f}: ABSENT in the O2 worktree of the run")
        elif o2[f] != m:
            bad.append(f"{f}: md5 {m} here, {o2[f]} in the O2 worktree of the run")
    rec.append(dict(path=f, md5=m, made=r["made"], reason=r["reason"], o2_md5=(o2 or {}).get(f)))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(rec, open(OUT, "w"), indent=1)
n_pin = sum(bool(r["md5"]) for r in rows)
print(f"held inputs: {len(rows)} in {MAN}; {n_pin} with a pinned md5; O2 copies "
      + ("NOT COMPARED (--no-o2)" if o2 is None else f"compared ({O2})"))
if bad:
    print(f"FAIL: {len(bad)} held input(s) are not the files the run read:")
    for b in bad:
        print("  " + b)
    sys.exit(1)
print("PASS: every held input is present" + ("" if o2 is None else " and identical to the copy the O2 run read"))
