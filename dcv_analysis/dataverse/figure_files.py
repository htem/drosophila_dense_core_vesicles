#!/usr/bin/env python3
"""figure_files.py -- which deposited files feed each assembled page, for the deposit README.

For every page (figures/figure_N/figure_*.manifest.json) the panels are the assets the assembler recorded; each
panel's producer scripts come from figures/panel_producers.tsv. A file is listed for a page when one of those scripts
names it (its file name appears in the script), or when data/PROVENANCE.tsv lists the script among the file's consumers.
So the unit is the producer script: a page lists every file its scripts name, whichever panel reads it. Inputs read
through the startup loaders (neuron metadata, thresholds) are not traced.

  python3 dataverse/figure_files.py                    # print the table
  python3 dataverse/figure_files.py --write README.md  # replace the table between the markers in that file
"""
import argparse, csv, glob, json, os, re, subprocess, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BEGIN, END = "<!-- figure_files: begin -->", "<!-- figure_files: end -->"


def page_key(path):
    name = os.path.basename(path)
    return ("S" in name, int(re.findall(r"\d+", name)[0]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", help="markdown file holding the two markers")
    a = ap.parse_args()
    target = os.path.abspath(a.write) if a.write else None
    os.chdir(REPO)
    producers = {r["panel"]: r["producer"] for r in csv.DictReader(open("figures/panel_producers.tsv"), delimiter="\t")}
    tracked = subprocess.run(["git", "ls-files", "data"], capture_output=True, text=True, check=True).stdout.split("\n")
    skip = {ln.strip() for ln in open("dataverse/exclude_from_figure_inputs.txt") if ln.strip() and not ln.startswith("#")}
    tables = [t for t in tracked if t and t not in skip]
    consumers = {r["file"]: r["consumers"] for r in csv.DictReader(open("data/PROVENANCE.tsv"), delimiter="\t")}
    held = {r["deposit_name"] for r in csv.DictReader(open("dataverse/manifest.csv")) if r["action"] == "DEPOSIT"}
    deposit = {}   # local name -> deposit file name
    for r in csv.DictReader(open("data/sources/data_sources.csv")):
        if os.path.basename(r["deposit_path"]) in held:
            for k in {r["file"], os.path.basename(r["local_path"])} - {""}:
                deposit[k] = os.path.basename(r["deposit_path"])
    text = {}

    def script_text(s):
        if s not in text:
            text[s] = open(s, encoding="utf-8", errors="replace").read() if os.path.isfile(s) else ""
        return text[s]

    rows, untraced = [], []
    for man in sorted(glob.glob("figures/*/figure_*.manifest.json"), key=page_key):
        page = os.path.basename(man)[:-len(".manifest.json")].replace("figure_", "Figure ")
        panels = sorted({re.sub(r"(_main)?\.(png|pdf)$", "", os.path.basename(p)) for p in json.load(open(man))["assets"]})
        scripts, cluster = set(), set()
        for p in panels:
            found = [s for s in re.findall(r"[\w./-]+\.(?:R|py|sh)\b", producers.get(p, "")) if os.path.isfile(s)]
            # a cluster script is not in the release: its tables are those whose PROVENANCE consumers name it
            cluster.update(os.path.basename(c) for c in re.findall(r"O2 cluster script ([\w./-]+\.(?:R|py|sh))", producers.get(p, "")))
            if not found and "O2 cluster script" not in producers.get(p, ""):
                untraced.append(f"{page}: {p}")
            scripts.update(found)
        outside, inside = set(), set()
        for s in scripts:
            body, base = script_text(s), os.path.basename(s)
            outside.update(d for k, d in deposit.items() if k in body)
            inside.update(t for t in tables if os.path.basename(t) in body or base in consumers.get(t, ""))
        inside.update(t for t in tables if any(c in consumers.get(t, "") for c in cluster))
        inside = {t for t in inside if os.path.basename(t) not in deposit}
        rows.append(f"| {page} | {len(panels)} | {', '.join(f'`{d}`' for d in sorted(outside)) or 'none'} | {len(inside)} |")
    out = "\n".join(["| Page | Panels | Files outside the zip | Tables in `figure_inputs.zip` |", "|---|---|---|---|"] + rows)
    if untraced:
        print(f"WARNING: {len(untraced)} panels have no producer script on disk: {untraced[:5]}", file=sys.stderr)
    if not a.write:
        print(out)
        return
    s = open(target, encoding="utf-8").read()
    if s.count(BEGIN) != 1 or s.count(END) != 1:
        sys.exit(f"{a.write}: needs one '{BEGIN}' and one '{END}'")
    head, rest = s.split(BEGIN); tail = rest.split(END)[1]
    open(target, "w", encoding="utf-8").write(f"{head}{BEGIN}\n{out}\n{END}{tail}")
    print(f"{a.write}: table of {len(rows)} pages written")


if __name__ == "__main__":
    main()
