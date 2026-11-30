#!/usr/bin/env python3
"""Page-assembly helpers shared by the python page assemblers.

`_DRAWN` is one dict: imread_panel() records each asset it reads, write_page_manifest() writes them to the page
manifest.
"""
from __future__ import annotations
import os

import numpy as np

def trim_white(im, tol=0.995, pad=2):
    """Crop the white margin off an embedded raster.

    A panel drawn at a legible size renders small because the PNG carries its own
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
# The gap this closes: `python/checks/check_asset_staleness.py` parses
# `assemble_manuscript.R`, so it cannot see a PYTHON-assembled page at all. On 2026-09-14
# ELEVEN of the thirty pages in `figures/` are outside
# it, and three of those (figure_S2, figure_S14, figure_S16) are assembled by R, missed because
# they place their panels with `panel_group()` rather than `panel()`.
#
# It is a CONTENT hash and not an mtime, because an mtime rule is what produced five
# phantom stale pages: the no-op rebuilds run that day to prove a shared builder had not disturbed
# production were md5-identical before and after, and only their mtimes moved. A hash cannot
# report those, and it still catches the rebuild that did change a pixel.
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


def imread_panel(path, trim=True):
    """`trim_white(imread(path))`, and RECORD the file's md5 for the page manifest.

    Every assembler read its panels as `trim_white(mpimg.imread(p))`; routing that one call
    through here is what lets `write_page_manifest()` state what the page drew without any
    assembler having to keep a second list that could drift from the first.

    THE TRACKED-PDF FALLBACK (2026-09-17) mirrors the R side. Panel PNGs
    are gitignored (.gitignore: figures/*/links/**/*.png) and the PDFs are tracked, so on any
    machine that did not BUILD a panel only the PDF is there -- and this assembler's FATAL then
    reports a missing input for a panel sitting right beside it. It rasterises at 600 dpi, matching
    .find_panel(), and it SAYS SO on stderr: the fallback is for machines with no choice, and
    599rb measured what taking it needlessly costs (a page 3.4x the file size, and a different
    trimmed height). Where the PNG exists it is still preferred.
    """
    import matplotlib.image as mpimg
    # HANDED A PDF DIRECTLY. Callers differ: some pass the .png and let the branch below swap it,
    # others (the supplement assemblers) resolve the .pdf themselves and pass that. matplotlib's
    # imread cannot read a PDF and dies in PIL with UnidentifiedImageError, which reads as a
    # corrupt file rather than an unsupported format -- so accept either and rasterise here.
    if path.endswith(".pdf") and os.path.exists(path):
        im = _pdf_to_array(path, dpi=600)
        _DRAWN[os.path.abspath(path)] = _md5(path)
        return trim_white(im) if trim else im
    if not os.path.exists(path) and path.endswith(".png"):
        pdf = path[:-4] + ".pdf"
        if os.path.exists(pdf):
            import sys
            print("  NOTE imread_panel: " + os.path.basename(path) + " is absent (panel PNGs are "
                  "gitignored); reading the TRACKED " + os.path.basename(pdf) + " at 600 dpi "
                  "instead. Rebuild the panel here before publishing this page.",
                  file=sys.stderr, flush=True)
            im = _pdf_to_array(pdf, dpi=600)
            _DRAWN[os.path.abspath(pdf)] = _md5(pdf)
            return trim_white(im) if trim else im
    _DRAWN[os.path.abspath(path)] = _md5(path)
    im = mpimg.imread(path)
    return trim_white(im) if trim else im


def _pdf_to_array(pdf, dpi=600):
    """First page of `pdf` as an array, via pdftoppm (poppler; present on O2 and in dcvssl)."""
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
    since -- which is the "rebuilt a panel, forgot to reassemble" defect CLAUDE.md calls the
    commonest in this repo, for the pages the existing checker cannot see.

    Writes NOTHING and warns loudly when no asset was recorded: a manifest claiming a page has
    no inputs would read as a clean check forever (the graceful-fallback tenet).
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
    # THE ASSEMBLER'S OWN HASH, and it is not an afterthought: the first real defect this
    # manifest was pointed at -- figure_2_encoder_version carrying the pre-swap (e)/(f) order
    # -- has EVERY PANEL UNCHANGED. The page went stale because the assembler
    # moved, which is the multi-page trap CLAUDE.md names ("THE UNIT IS THE BUILDER, NOT THE
    # PANEL"): one script writes figure_2, the encoder mirror and the fafbcell draft, and only
    # the first was rebuilt after ASB's swap. Hashing panels alone cannot see that.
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
    assumes either shape does not FAIL on the other: it reads row 2 and prints something. Measured
    2026-09-11 on figure_2_cell's draft legend, the wide reader gave the R panel the line
    `"title" "How the error classes are identified"` and silently dropped its subtitle, which is
    the whole legend for that panel.

    AND THERE IS A THIRD SHAPE, which is why this is detected rather than assumed: some python
    panels write LONG WITHOUT A HEADER -- `title\t<the title>` then `subtitle\t<the subtitle>`.
    Its first cell is `title`, exactly like the wide header's, so a two-way test reads it as wide
    and returns `{"title": "subtitle"}`. That is what the first version of this function did, and
    the draft legend then described a panel as, in full, "subtitle".

    FOUR shapes are in the tree, counted 2026-09-11 over every sidecar under figures/. The header
    word for the key column is `field` in R's and `label` in figure 4's, so matching one literal
    misses the other -- the first version of this function did, and returned an empty title for
    `cell_dcv_hdelta_dendrite_em_spotcheck`.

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
