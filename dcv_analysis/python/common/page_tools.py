#!/usr/bin/env python3
"""Page-assembly helpers shared by the python page assemblers.

O2 script panel_utils.py re-exports every name here. `_DRAWN` is one dict shared by both modules: imread_panel()
records each asset it reads, write_page_manifest() writes them to the page manifest.
"""
from __future__ import annotations
import os

import numpy as np

def trim_white(im, tol=0.995, pad=2):
    """Crop the white margin off an embedded raster.

    A panel drawn at a legible size renders small when the PNG carries its own
    wide white border -- the page spends inches on the raster's margins, not on its ink.
    Returns the array unchanged if it is not mostly white, so it cannot silently eat a
    panel with a pale background.
    """
    a = im[..., :3].mean(axis=2) if im.ndim == 3 else im
    ink = a < tol
    if not ink.any():
        return im
    ys, xs = np.where(ink)
    y0, y1 = max(int(ys.min()) - pad, 0), min(int(ys.max()) + pad + 1, im.shape[0])
    x0, x1 = max(int(xs.min()) - pad, 0), min(int(xs.max()) + pad + 1, im.shape[1])
    if (y1 - y0) * (x1 - x0) < 0.05 * im.shape[0] * im.shape[1]:
        return im                      # suspiciously aggressive: leave it alone
    return im[y0:y1, x0:x1]


# --- the page manifest: what a page was actually ASSEMBLED FROM -------------------------------
# `python/checks/check_asset_staleness.py` parses `assemble_manuscript.R`, so it cannot see a
# python-assembled page, nor R pages that place panels with `panel_group()`.
#
# It is a CONTENT hash, not an mtime: a no-op rebuild moves an mtime without changing a pixel.
#
# The assembler is the only thing that knows which assets it drew (the paths are built from a
# --suffix at run time), so the record is written HERE rather than parsed out of the source.
_DRAWN: "dict[str, str]" = {}


def _md5(path: str) -> str:
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_panel(path):
    """Which file a panel request reads when the caller leaves the choice open: (file, note or None).

    Panel PNGs are gitignored (exact-path exceptions aside) and the `_main.pdf` files are tracked, so a
    machine that did not build a panel has only the PDF: it is rasterised at 600 dpi, matching
    .find_panel() on the R side (the result is larger and may trim differently). A PNG older than its PDF
    is a stale local build (2026-12-01: one drew an old panel on a page) and is not used. Otherwise the
    PNG is read. The choice depends on what this machine holds and on file times, so it is NOT
    reproducible across checkouts: an assembler that must reproduce a committed page names the exact file
    from the page manifest and calls imread_panel(file, exact=True).
    """
    if path.endswith(".pdf"):
        return path, None
    pdf = path[:-4] + ".pdf"
    if path.endswith(".png") and os.path.exists(pdf):
        if not os.path.exists(path):
            return pdf, ("NOTE imread_panel: " + os.path.basename(path) + " is absent (panel PNGs are gitignored); "
                         "reading the TRACKED " + os.path.basename(pdf) + " at 600 dpi instead.")
        if os.path.getmtime(pdf) > os.path.getmtime(path) + 60:
            return pdf, ("WARNING imread_panel: " + os.path.basename(path) + " is OLDER than the tracked "
                         + os.path.basename(pdf) + "; reading the PDF at 600 dpi instead (the PNG is a stale local build).")
    return path, None


def imread_panel(path, trim=True, exact=False):
    """`trim_white(imread(path))`, and RECORD the md5 of the file read for the page manifest.

    Routing every assembler's panel read through here is what lets `write_page_manifest()` state what the
    page drew without a second list that could drift from the first. A PDF is rasterised at 600 dpi
    (matplotlib's imread cannot read one). With exact=False the file is chosen by resolve_panel() (PNG,
    or the tracked PDF when the PNG is absent or older), with a note on stderr when it swaps. With
    exact=True the file given is the file read, and a missing file is an error: no swap.
    """
    import sys
    import matplotlib.image as mpimg
    if not exact:
        path, note = resolve_panel(path)
        if note:
            print("  " + note, file=sys.stderr, flush=True)
    if not os.path.exists(path):
        raise FileNotFoundError(f"imread_panel: {path} is absent" + (" (exact=True: no fallback)" if exact else ""))
    _DRAWN[os.path.abspath(path)] = _md5(path)
    im = _pdf_to_array(path, dpi=600) if path.endswith(".pdf") else mpimg.imread(path)
    return trim_white(im) if trim else im


def panel_dpi(path):
    """Pixels per inch of the raster imread_panel() returns for `path`: a PNG's own dpi tag, 600 for a PDF or an untagged PNG."""
    if path.endswith(".png") and os.path.exists(path):
        from PIL import Image
        d = Image.open(path).info.get("dpi")
        if d:
            return float(d[0])
    return 600.0


def _pdf_to_array(pdf, dpi=600):
    """First page of `pdf` as an array, via pdftoppm (poppler)."""
    import subprocess, tempfile
    import os as _os
    import matplotlib.image as mpimg
    with tempfile.TemporaryDirectory() as td:
        stem = _os.path.join(td, "p")
        subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", pdf, stem], check=True)
        return mpimg.imread(stem + ".png")


def write_page_manifest(out_stem, repo=None, note=None):
    """Write `<out_stem>.manifest.json`: every asset `imread_panel()` saw, with its md5.

    Called by an assembler immediately after it writes the page, so the manifest and the page
    are one act. `check_page_manifests.py` re-hashes the assets and reports any that have moved
    since (a panel rebuilt without reassembling its page).

    Writes nothing and warns when no asset was recorded: a manifest claiming a page has no
    inputs would always read as clean.
    """
    import json
    import sys
    import time
    if repo is None:
        repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    if not _DRAWN:
        print("WARNING write_page_manifest: no panel was read through imread_panel(), so there "
              "is nothing to record -- NOT writing a manifest that would claim this page has no "
              "inputs. Route the assembler's imread calls through imread_panel().", flush=True)
        return None
    # The assembler's own hash: a page also goes stale when the assembler changes and every
    # panel is unchanged, which hashing panels alone cannot see.
    src = os.path.abspath(sys.argv[0]) if sys.argv and sys.argv[0] else ""
    man = {
        "page": os.path.relpath(out_stem, repo),
        "assembler": " ".join([os.path.basename(sys.argv[0])] + sys.argv[1:]),
        "assembler_src": os.path.relpath(src, repo) if os.path.isfile(src) else None,
        "assembler_md5": _md5(src) if os.path.isfile(src) else None,
        "written": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "evidence": "assembled",
        "assets": {os.path.relpath(p, repo): h for p, h in sorted(_DRAWN.items())},
    }
    if note:
        man["note"] = note
    path = out_stem + ".manifest.json"
    with open(path, "w") as fh:
        json.dump(man, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"wrote {os.path.relpath(path, repo)} ({len(man['assets'])} assets hashed)", flush=True)
    return path


def read_labs(path):
    """Read a `.labs.tsv` sidecar in EITHER shape, and return {"title": ..., "subtitle": ...}.

    THERE ARE TWO SHAPES AND THEY ARE TRANSPOSES OF EACH OTHER. R's `save_panel()` writes LONG and
    quoted -- a `"field"\t"text"` header and one row per label:

        "field"	"text"
        "title"	"How the error classes are identified"
        "subtitle"	"Each discovered class's enrichment for ..."

    The python panels write WIDE -- a `title\tsubtitle` header and one data row. A collector that
    assumes either shape does not fail on the other: it silently reads the wrong cells.

    Some python panels write LONG WITHOUT A HEADER -- `title\t<the title>` then
    `subtitle\t<the subtitle>`. Its first cell is `title`, like the wide header's, so the shape is
    detected rather than assumed.

    The header word for the key column is `field` in R's sidecars and `label` in figure 4's, so
    the test is on the content column's name.

    Separated on what the FIRST ROW is, in this order:
      [<anything>, "text"]           -> LONG, headed. The key word varies (`field`, `label`), so
                                        the test is on the CONTENT column's name, which does not.
      all cells are LABEL names      -> WIDE: row 0 is the header, row 1 the values.
      [<a LABEL name>, <content>]    -> LONG, unheaded: cell 2 is content, not a label name.
    """
    import csv
    LABELS = {"title", "subtitle", "caption", "tag", "note"}
    with open(path, newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t", quotechar='"') if r]
    if not rows:
        return {}
    head = [c.strip().strip('"') for c in rows[0]]

    def long_form(rs):
        return {r[0].strip().strip('"'): r[1].strip().strip('"') for r in rs if len(r) > 1}

    if len(head) >= 2 and head[1] == "text" and head[0] not in LABELS:
        return long_form(rows[1:])
    if len(head) >= 2 and all(c in LABELS for c in head):
        return ({k.strip(): v.strip() for k, v in zip(head, rows[1]) if k.strip()}
                if len(rows) > 1 else {})
    if head and head[0] in LABELS:
        return long_form(rows)
    return {k.strip(): v.strip() for k, v in zip(head, rows[1])} if len(rows) > 1 else {}
