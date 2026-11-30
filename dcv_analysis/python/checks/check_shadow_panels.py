#!/usr/bin/env python3
"""Find panels where an UNTRACKED `.png` shadows a NEWER tracked `.pdf`, and judge which differ in content.

`.find_panel_raw()` in assemble_manuscript.R prefers a PNG over a PDF of the same stem, and panel
PNGs are gitignored, so a stale PNG can shadow a fresh tracked PDF while all three staleness
checkers (which compare tracked content) pass. Both halves of a pair are checked: `_main` (can
shadow a page) and the draft (carries title/subtitle; can only mislead someone reviewing the panel).
Candidates: PNG older than its tracked PDF by > --gap-h hours, for stems an assembler names.
Each candidate's PDF is rendered at the PNG's resolution and the two ink boxes are registered.
Cairo PNG and pdftoppm renders of the same plot differ by a few per cent of pixels and ~1% in scale,
so pixel difference is not the verdict: CONTENT = ink-box scale off by > SCALE_FLAG on either axis,
or image size off by > 3 px. Balance and concentration are printed as context only.
A draft-only CONTENT verdict means the title block changed: check `<stem>.labs.tsv`, not the page.

    python3 python/checks/check_shadow_panels.py [--gap-h 12] [--verbose]     # run from the repo root

Exit 0 always: this reports candidates for a human to open, it does not fail a build.
"""
import argparse, glob, os, subprocess, sys, tempfile

import numpy as np
from PIL import Image

ASSEMBLERS = ["R/figures/assemble_manuscript.R"]
ASSEMBLER_GLOBS = ["python/*assemble*.py"]
# The verdict rests on the ink-box scale ratio only: identical panels sit at 0.99-1.01 on both
# axes, a real content change well outside. (Balance/concentration proved unstable as a key.)
SCALE_FLAG = 0.03          # |ink-box ratio - 1| on either axis


def assembler_source():
    src = ""
    for f in ASSEMBLERS + [p for g in ASSEMBLER_GLOBS for p in glob.glob(g)]:
        try:
            src += open(f, errors="ignore").read()
        except OSError:
            pass
    if not src:
        sys.exit("no assembler source found -- run from the repo root")
    return src


def candidates(gap_h):
    tracked = set(subprocess.run(["git", "ls-files", "figures"], capture_output=True,
                                 text=True).stdout.split("\n"))
    src = assembler_source()
    out = []
    for png in sorted(glob.glob("figures/*/links/*.png")):
        pdf = png[:-4] + ".pdf"
        if pdf not in tracked or not os.path.exists(pdf):
            continue
        base = os.path.basename(png)[:-len(".png")]
        # Drafts are checked too: a stale draft misleads a reviewer. A draft differing while its
        # `_main` does not means the title block changed (a legend-text issue, not a page one).
        kind = "_main" if base.endswith("_main") else "draft"
        stem = base[:-len("_main")] if kind == "_main" else base
        if stem not in src:          # not drawn by any assembler -- cannot shadow a page
            continue
        gap = (os.path.getmtime(pdf) - os.path.getmtime(png)) / 3600.0
        if gap > gap_h:
            out.append((gap, png, pdf, kind, stem))
    return sorted(out, reverse=True)


# Pillow raises on very large images (decompression-bomb guard); name such an asset and carry on
# rather than let one pathological file crash the check.
MAX_PX = 400_000_000


def render_like(pdf, png, tmp):
    """Render pdf at whatever dpi makes it the same pixel size as png (+-3 px of rounding).

    Returns None when the PNG cannot be measured, so the caller reports it and moves on.
    """
    from PIL import Image as I
    try:
        size = I.open(png).size
    except Exception as e:                      # bomb guard, truncated file, not a PNG at all
        sys.stderr.write(f"check_shadow_panels: WARNING -- cannot open {png} ({type(e).__name__}: "
                         f"{e}); NOT judged. A panel this check cannot read is a defect in the "
                         f"panel, not in the check.\n")
        return None
    if size[0] * size[1] > MAX_PX:
        sys.stderr.write(f"check_shadow_panels: WARNING -- {png} is {size[0]}x{size[1]} px "
                         f"({size[0] * size[1] / 1e9:.2f} Gpx), past the {MAX_PX / 1e6:.0f} Mpx "
                         f"sanity limit; NOT judged. No panel is legitimately this size -- open it "
                         f"and find out what wrote it.\n")
        return None
    w_px = size[0]
    info = subprocess.run(["pdfinfo", pdf], capture_output=True, text=True).stdout
    import re
    m = re.search(r"Page size:\s+([\d.]+) x ([\d.]+)", info)
    if not m:
        return None
    dpi = round(w_px / (float(m.group(1)) / 72.0))
    stem = os.path.join(tmp, "r")
    subprocess.run(["pdftoppm", "-png", "-r", str(dpi), "-singlefile", pdf, stem], check=True)
    return stem + ".png", dpi


def ink_bbox(X):
    m = X < 200
    ys, xs = np.where(m.any(axis=1))[0], np.where(m.any(axis=0))[0]
    if not len(ys) or not len(xs):
        return None
    return xs[0], xs[-1], ys[0], ys[-1]


def classify(png, rendered):
    """Register the two ink boxes (removing the ~1% cairo-vs-pdftoppm scale difference), then
    measure the residual: dict(pct, only_old, only_new, balance, conc, geom, scale)."""
    A = np.asarray(Image.open(png).convert("L")).astype(int)
    B = np.asarray(Image.open(rendered).convert("L")).astype(int)
    dh, dw = abs(A.shape[0] - B.shape[0]), abs(A.shape[1] - B.shape[1])
    ba, bb = ink_bbox(A), ink_bbox(B)
    scale = None
    if ba and bb:
        wa, ha = ba[1] - ba[0] + 1, ba[3] - ba[2] + 1
        wb, hb = bb[1] - bb[0] + 1, bb[3] - bb[2] + 1
        scale = (wb / wa, hb / ha)
        A = A[ba[2]:ba[3] + 1, ba[0]:ba[1] + 1]
        Bc = Image.fromarray(np.uint8(B[bb[2]:bb[3] + 1, bb[0]:bb[1] + 1]))
        B = np.asarray(Bc.resize((wa, ha), Image.LANCZOS)).astype(int)
    h, w = min(A.shape[0], B.shape[0]), min(A.shape[1], B.shape[1])
    A, B = A[:h, :w], B[:h, :w]
    d = np.abs(A - B) > 40
    only_old = int(((A < 200) & (B >= 200)).sum())
    only_new = int(((B < 200) & (A >= 200)).sum())
    balance = abs(only_old - only_new) / max(only_old, only_new, 1)
    ty, tx = max(1, h // 12), max(1, w // 12)
    tiles = np.array([[d[i * ty:(i + 1) * ty, j * tx:(j + 1) * tx].sum()
                       for j in range(12)] for i in range(12)], dtype=float)
    tot = tiles.sum()
    worst = np.sort(tiles.ravel())[::-1][:max(1, tiles.size // 10)].sum()
    conc = worst / tot if tot else 0.0
    return dict(pct=d.mean() * 100, only_old=only_old, only_new=only_new,
                balance=balance, conc=conc, geom=(dh, dw), scale=scale)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gap-h", type=float, default=12.0)
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    cands = candidates(a.gap_h)
    n_main = sum(1 for c in cands if c[3] == "_main")
    print(f"shadow candidates: {len(cands)} untracked .png older than its tracked .pdf by "
          f"> {a.gap_h:g} h, restricted to stems an assembler names "
          f"({n_main} _main, {len(cands) - n_main} draft)")
    print("COVERAGE: both halves of every panel pair. A `_main` hit can shadow a PAGE; a `draft` "
          "hit can only mislead someone reviewing the panel on its own -- report both, and say "
          "which, because the two need different fixes.")
    flagged = []
    for gap, png, pdf, kind, stem in cands:
        with tempfile.TemporaryDirectory() as tmp:
            r = render_like(pdf, png, tmp)
            if r is None:
                print(f"  ??  {png}  -- pdfinfo gave no page size, NOT judged")
                continue
            rendered, dpi = r
            m = classify(png, rendered)
        off = max(abs(m["scale"][0] - 1), abs(m["scale"][1] - 1)) if m["scale"] else 0.0
        verdict = "CONTENT" if (off > SCALE_FLAG or max(m["geom"]) > 3) else "registration"
        if verdict == "CONTENT":
            flagged.append(png)
        if a.verbose or verdict == "CONTENT":
            print(f"  {verdict:12s} [{kind:5s}] {os.path.basename(png):55s} gap {gap:6.1f} h  "
                  f"diff {m['pct']:5.2f}%  balance {m['balance']:.2f}  conc {m['conc']:.2f}  "
                  f"geom {m['geom']}  device scale "
                  f"{('%.3f/%.3f' % m['scale']) if m['scale'] else 'n/a'}  (rendered at {dpi} dpi)")
    print()
    if flagged:
        print(f"{len(flagged)} candidate(s) look like a CONTENT difference -- OPEN THEM, then move "
              f"the PNG aside so the tracked PDF is drawn:")
        for f in flagged:
            print("   ", f)
        draft_only = sorted({os.path.basename(f)[:-len(".png")] for f in flagged
                             if not os.path.basename(f).endswith("_main.png")})
        if draft_only:
            print()
            print("   READ THE draft HITS DIFFERENTLY. A draft carries the panel's TITLE and "
                  "SUBTITLE; `_main` has them stripped. So when a draft is flagged CONTENT and its "
                  "`_main` twin is not, the change is in the TITLE BLOCK and the assembled page is "
                  "not affected at all. Do NOT sweep the page for these. Check instead that "
                  "`<stem>.labs.tsv` carries the CURRENT title, since that sidecar is what reaches "
                  "`figure_N.txt` and the legend:")
            for st in draft_only:
                print("     draft-only:", st)
    else:
        print("no candidate shows a content difference -- every one is rasteriser registration, "
              "which is what a cairo PNG and a pdftoppm render of the same plot look like.")
    print("A verdict here is a reading aid, not proof. The only test that settles one is to stack "
          "the two images and read them.")


if __name__ == "__main__":
    main()
