#!/usr/bin/env python3
"""Lay the DCV-rich gallery's tiles out as one PDF: US Letter, 5 x 12 tiles a page, in gallery_neurons.tsv's order (intrinsic,
efferent, afferent, each by descending DCV density). Each flow starts a new page and each page names its flow in a header.
A cell type's name is also written as invisible text over its tile, so the file can be searched for a type.

    si_gallery_pdf.py <gallery_neurons.tsv> <tile dir> <out.pdf> [--quality 90]
"""
import argparse, io, os, re
import fitz
import pandas as pd
from PIL import Image

TILE_IN, TILE_H_IN, COLS, ROWS = 1.37, 0.76, 5, 12
HEAD = {"intrinsic": "Intrinsic neurons", "efferent": "Efferent neurons", "afferent": "Afferent neurons"}

ap = argparse.ArgumentParser()
ap.add_argument("neurons"); ap.add_argument("tiles"); ap.add_argument("out"); ap.add_argument("--quality", type=int, default=90)
a = ap.parse_args()
d = pd.read_csv(a.neurons, sep="\t", dtype=str)
d["tile"] = [os.path.join(a.tiles, re.sub(r"[^A-Za-z0-9]+", "_", c) + "_tile.png") for c in d.cell_type]
missing = d[~d.tile.map(os.path.exists)]
if len(missing):
    print(f"WARNING: {len(missing)} of {len(d)} tiles are absent and leave a gap in the order: {', '.join(missing.cell_type[:20])}")
d = d[d.tile.map(os.path.exists)]

W, H = 612, 792                       # US Letter, points
x0 = (W - COLS * TILE_IN * 72) / 2; top = 0.75 * 72
pdf = fitz.open()
pdf.set_metadata({"title": "DCV-rich cell types of the BANC connectome"})
for flow, head in HEAD.items():
    sub = d[d.flow == flow].reset_index(drop=True)
    print(flow, len(sub))
    for i, r in sub.iterrows():
        k = i % (COLS * ROWS)
        if k == 0:
            pg = pdf.new_page(width=W, height=H)
            pg.insert_text((x0, 0.55 * 72), head + ", by descending DCV density", fontname="hebo", fontsize=9)
            num = str(pdf.page_count)
            pg.insert_text((W - x0 - fitz.get_text_length(num, "helv", 8), 0.55 * 72), num, fontname="helv", fontsize=8)
        x = x0 + (k % COLS) * TILE_IN * 72; y = top + (k // COLS) * TILE_H_IN * 72
        buf = io.BytesIO(); Image.open(r.tile).convert("RGB").save(buf, "JPEG", quality=a.quality, subsampling=0, optimize=True)
        pg.insert_image(fitz.Rect(x, y, x + TILE_IN * 72, y + TILE_H_IN * 72), stream=buf.getvalue())
        pg.insert_text((x + 2, y + 8), r.cell_type, fontname="helv", fontsize=7, render_mode=3)
pdf.save(a.out, deflate=True, garbage=3)
print(f"{a.out}: {pdf.page_count} pages, {len(d)} tiles, {os.path.getsize(a.out) / 1e6:.0f} MB")
