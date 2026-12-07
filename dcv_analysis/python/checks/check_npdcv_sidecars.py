#!/usr/bin/env python3
"""Fail when a panel on the Figure 3 / S9-S11 pages (the cytoneme, placement and membrane supplements), or its statistics sidecar, was not made by the current NP-DCV rebuild.

    python3 python/checks/check_npdcv_sidecars.py [page ...]     default pages: figure_3 figure_S9 figure_S10 figure_S11

The panels of a page are the assets of its manifest (figures/figure_3/<page>.manifest.json, written by the assembler).
For each panel <stem> the check reads figures/figure_3/links/<stem>_stats.txt and <stem>.labs.tsv and reports

  SIDECAR OLDER THAN PANEL   the sidecar was written more than 10 minutes before the panel file: the build that drew the
                             panel did not write it (a re-save that copies a sidecar which is not there keeps the old one)
  NOT REBUILT SINCE FETCH    the panel file or the sidecar is older than data/derived/npdcv_run/fetch.json, the stamp
                             O2 script npdcv/laptop_fetch.py writes when it places the tables of an O2 run. Without that stamp
                             (a checkout that fetched nothing) this test is NOT RUN and the check says so.
  RETIRED CALL NAMED         the sidecar or the drawn text names an NP-DCV call that settings/np_dcv_source.csv marks as
                             not active (core3, cut033, the placement classes as the call, the final chain)
  PLACEMENT-CLASS PANEL      PLACEMENT_CLASS lists the panels that may name the placement classes, with the reason. For the
                             one that IS the placement-class panel by decision (S10C) the test is turned round: its title
                             must say "placement class", its sidecar must carry the "Class membership:" line, and nothing
                             else in its sidecar or drawn text may say NP or NP-DCV (class membership is not the NP-DCV call)
  INPUT NOT FROM THIS RUN /  for the panels of INPUTS (a stage whose tables reach the laptop apart from the main fetch): an
  PANEL OLDER THAN INPUT     input the fetch placed must have the content the fetch recorded (md5 in
                             data/derived/npdcv_run/fetch_files.json; a placed file keeps its O2 modification time, so its
                             age says nothing); an input made on the laptop must be newer than the fetch stamp. A panel or
                             sidecar older than a laptop-made input was not redrawn from it; against a fetched input the
                             panel is dated by the fetch stamp (NOT REBUILT SINCE FETCH)
  NO SIDECAR                 reported, not failed: a drawing or image panel may have none

Panels that read no NP-DCV table are listed in NO_NP_INPUT with the reason and skip the two age tests.
Exit 1 on any failure, so O2 script npdcv/laptop_rebuild.sh lists the step as FAILED. Ages are mtimes, so run it in the tree
that was rebuilt; in a fresh clone every file carries the checkout time and only the wording test means anything.
"""
import hashlib
import json
import os
import re
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LINKS = "figures/figure_3/links"
FETCH = "data/derived/npdcv_run/fetch.json"
FETCH_FILES = "data/derived/npdcv_run/fetch_files.json"   # md5 of every file the fetch placed (O2 script npdcv/laptop_fetch.py)
SLACK_S = 600   # a producer writes the panel and then its sidecar; ten minutes covers the slowest one
# Panels on these pages that read no NP-DCV table: the age tests do not apply to them.
NO_NP_INPUT = {
    "cell_dcv_al_schematic": "a drawing of the antennal lobe, no data",
    "cell_dcv_s11_mvb_candidate_banc": "EM tiles at annotated coordinates of candidate multivesicular bodies",
    "cell_dcv_sifa_cytoneme_omega_fafb": "EM of one annotated omega profile and a mesh locator; NP-DCVs are not drawn",
}
RETIRED = re.compile(r"core3|cut ?0?\.?33\b|cut033|placement[- ]class(?:es)?|final[- ]chain|final call", re.I)
PLACEMENT = re.compile(r"placement[- ]class(?:es)?", re.I)
# Panels that may name the placement classes (appearance groupings), and why. "is_class_panel": membership in a class IS
# what the panel shows, so the NP wording is what is forbidden there.
PLACEMENT_CLASS = {
    "cell_dcv_s13v3_class_compartments_fafb": dict(
        why="the placement-class panel by decision (ASB, December 2026): appearance classes, never called NP-DCV", is_class_panel=True),
    "cell_dcv_s13v3_size_distance_fafb": dict(
        why="its thin lines split the NP-DCVs (per-DCV call) by placement class, and the sidecar says so", is_class_panel=False),
}
CLASS_TABLE = re.compile(r"np_metric_classes_\w+\.csv")      # the class table's file name is not a call named as NP-DCV
NP_WORD = re.compile(r"\bNP\b|NP-DCV|non-NP")
# Panels whose tables come from a stage placed apart from the main fetch (O2 script npdcv/laptop_fetch.py --only): each input must
# be newer than the fetch stamp, and the panel and its sidecar newer than every input.
CONTACT_IN = ["data/derived/cytoneme_survey/cytoneme_mesh_check_fafb.csv", "data/derived/cytoneme_survey/cytoneme_survey_exemplar_points_fafb.csv.gz",
              "data/derived/cytoneme_contacts/probes_fafb.csv"]
INPUTS = {
    "cell_dcv_s11_cb2919_soma_contact_fafb": CONTACT_IN + ["data/derived/cytoneme_contacts/apposed_pairs_fafb.csv.gz"],
    "cell_dcv_s11_cytoneme_apposition_matrix_fafb": CONTACT_IN + ["data/derived/cytoneme_contacts/apposition_matrix_fafb.csv"],
    "cell_dcv_s11_cytoneme_contact_em_fafb": CONTACT_IN + ["data/derived/cytoneme_contacts/o2/sites.csv", "data/derived/cytoneme_contacts/o2/sites_extra.csv"],
}


def md5(f):
    h = hashlib.md5()
    with open(f, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def when(t):
    return time.strftime("%d %b %H:%M", time.localtime(t))


def main():
    os.chdir(REPO)
    pages = sys.argv[1:] or ["figure_3", "figure_S9", "figure_S10", "figure_S11"]
    stamp = os.path.getmtime(FETCH) if os.path.exists(FETCH) else None
    if stamp is None:
        print(f"WARNING: {FETCH} ABSENT -- the test NOT REBUILT SINCE FETCH is NOT RUN (no O2 run was fetched into this tree)")
    else:
        print(f"fetch stamp: {when(stamp)} ({json.load(open(FETCH)).get('run')})")
    placed = json.load(open(FETCH_FILES)).get("md5", {}) if os.path.exists(FETCH_FILES) else None
    if stamp is not None and placed is None:
        print(f"WARNING: {FETCH_FILES} ABSENT (fetched before the fetch recorded hashes) -- a fetched input of INPUTS cannot "
              "be told from an older copy and is reported as INPUT NOT FROM THIS RUN; fetch again to record them")
    fails, n = [], 0
    for page in pages:
        mf = f"figures/figure_3/{page}.manifest.json"
        if not os.path.exists(mf):
            fails.append((page, "-", f"NO MANIFEST {mf}: the page's panels are unknown, so nothing on it was checked"))
            continue
        for asset in json.load(open(mf))["assets"]:
            stem = re.sub(r"(_main)?\.(pdf|png)$", "", os.path.basename(asset))
            n += 1
            side = f"{LINKS}/{stem}_stats.txt"
            labs = f"{LINKS}/{stem}.labs.tsv"
            if not os.path.exists(asset):
                fails.append((page, stem, f"PANEL FILE ABSENT {asset}"))
                continue
            t_panel = os.path.getmtime(asset)
            exempt = NO_NP_INPUT.get(stem)
            if os.path.exists(side):
                t_side = os.path.getmtime(side)
                if not exempt and t_side < t_panel - SLACK_S:
                    fails.append((page, stem, f"SIDECAR OLDER THAN PANEL: sidecar {when(t_side)}, panel {when(t_panel)}"))
                if not exempt and stamp is not None and t_side < stamp:
                    fails.append((page, stem, f"NOT REBUILT SINCE FETCH: sidecar {when(t_side)}"))
            else:
                print(f"  NO SIDECAR  {page}  {stem}" + (f"  ({exempt})" if exempt else ""))
            if not exempt and stamp is not None and t_panel < stamp:
                fails.append((page, stem, f"NOT REBUILT SINCE FETCH: panel {when(t_panel)}"))
            pc = PLACEMENT_CLASS.get(stem)
            for f in (side, labs):
                if os.path.exists(f):
                    txt = open(f, errors="replace").read()
                    if pc:      # the placement classes may be named here; the class table's file name is not a call
                        txt_r = PLACEMENT.sub("", CLASS_TABLE.sub("", txt))
                    else:
                        txt_r = txt
                    hits = sorted(set(m.group(0) for m in RETIRED.finditer(txt_r)))
                    if hits:
                        fails.append((page, stem, f"RETIRED CALL NAMED in {os.path.basename(f)}: {', '.join(hits)}"))
                    if pc and pc["is_class_panel"]:
                        bad = [ln.strip()[:90] for ln in CLASS_TABLE.sub("", txt).splitlines()
                               if NP_WORD.search(ln) and not ln.lstrip('"').startswith("Class membership:")]
                        if bad:
                            fails.append((page, stem, f"PLACEMENT-CLASS PANEL SAYS NP in {os.path.basename(f)} ({len(bad)} line(s)), e.g. '{bad[0]}'"))
            if pc and pc["is_class_panel"]:
                t_labs = open(labs, errors="replace").read() if os.path.exists(labs) else ""
                title = next((ln for ln in t_labs.splitlines() if ln.startswith('"title"')), "")
                if not PLACEMENT.search(title):
                    fails.append((page, stem, "PLACEMENT-CLASS PANEL: its title does not say 'placement class'"))
                if not (os.path.exists(side) and any(ln.startswith("Class membership:") for ln in open(side, errors="replace"))):
                    fails.append((page, stem, "PLACEMENT-CLASS PANEL: the sidecar has no 'Class membership:' line saying the classes are not the NP-DCV call"))
            for inp in INPUTS.get(stem, []):
                if not os.path.exists(inp):
                    fails.append((page, stem, f"INPUT ABSENT {inp}")); continue
                t_in = os.path.getmtime(inp)
                if placed is not None and inp in placed:     # a fetched table: the run's if its content is what the fetch placed
                    if md5(inp) != placed[inp]:
                        fails.append((page, stem, f"INPUT NOT FROM THIS RUN: {inp} is not the file the fetch placed (md5 differs)"))
                    continue
                if stamp is not None and t_in < stamp:
                    fails.append((page, stem, f"INPUT NOT FROM THIS RUN: {inp} is of {when(t_in)}, before the fetch, and the fetch did not place it"))
                for what, t in (("panel", t_panel), ("sidecar", os.path.getmtime(side) if os.path.exists(side) else None)):
                    if t is not None and t < t_in:
                        fails.append((page, stem, f"{what.upper()} OLDER THAN INPUT: {what} {when(t)}, {inp} {when(t_in)}"))
    for stem, why in NO_NP_INPUT.items():
        print(f"  no NP-DCV input, age tests skipped: {stem} ({why})")
    for stem, pc in PLACEMENT_CLASS.items():
        print(f"  may name the placement classes: {stem} ({pc['why']})")
    print(f"{n} panels on {len(pages)} pages checked; {len(fails)} failure(s)")
    for page, stem, msg in fails:
        print(f"  FAIL  {page}  {stem}: {msg}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
