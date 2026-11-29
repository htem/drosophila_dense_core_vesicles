"""Light-microscopy images out of M. Zandawala's finished gallery PDFs (2026-10-23), for Figures S3 and S14.

Python because it reads PDF page objects (embedded rasters, vector scale bars), which R's PDF tools do not expose.
Everything drawn from these images is done in R (R/figures/panels_lmem_galleries.R).

Inputs  data/external/meet_galleries/{fafb_np_gallery,banc_np_gallery,manc_mnad_gallery}.pdf   (Meet's finals, from ASB's Downloads)
Outputs data/external/meet_galleries/<name>.png        the page at 300 dpi (meshes and EM tiles are cut from this in R)
        data/derived/lm_images/<dataset>_<peptide>[_<k>].png   each LM image at its native resolution, with no overlay
        data/derived/lm_images/lm_images_index.csv     dataset, peptide, k, file, px size, um_per_px, placement on Meet's page
        (plus the EXTRA images below, which are not on Meet's pages)

Scale: each LM image carries a 50 um bar (a vector line) and a "50µm" label. um_per_px = 50 / bar_length_pt *
image_width_pt / image_width_px. An image without its own bar stops the script.

    python python/em_panels/extract_lm_images.py
"""
import csv, ctypes, os, re, sys
import pypdfium2 as pdfium
import pypdfium2.raw as R

SRC = "data/external/meet_galleries"
OUT = "data/derived/lm_images"
PNG_DPI = 300
BAR_UM = 50.0
PAGES = {"fafb": "fafb_np_gallery", "banc": "banc_np_gallery", "manc": "manc_mnad_gallery"}
# LM images that are NOT on Meet's pages, added as extra gallery rows. Each: the source image, a crop box
# (left, top, right, bottom px), a counterclockwise rotation (degrees) and the source's own scale (px per 50 um).
#   banc CCHa1 (ASB 2026-11-10: moved from Figure S2 e to S3, matched type AN05B100): CCHa1-M nerve-cord confocal from
#   Deng et al. 2019, ASB's file MAX_CCHa1-M-VNC(Deng_50micron_scale).png. Cropped to the cord (tissue at x 149-623,
#   y 0-758 of 778 x 839; the crop drops the source's bar, x 684-761 = 78 px = 50 um). Upright, anterior up (ASB
#   2026-11-11: turned back 90 degrees to match the AN05B100 render beside it; it was laid left-right 11-10).
#   fafb AstA, AstC (ASB 2026-11-11, from figure_S4.ai in ASB's Downloads): Deng et al. 2019 optic-lobe confocals
#   for Pm09 (AstA) and MLt5 (AstC). Each carries a white bar (AstA 144 px of 612, rows 862-866; AstC 108 px of 350,
#   rows 531-534), read as 50 um (Deng et al.'s bars; it puts the medulla at ~150 um in both); the crop drops it.
#   The sNPF image for Li03 (manual/snpf_optic_lobe_deng.png) has no bar, so it is not listed until its scale is known.
EXTRA = [dict(dataset="banc", peptide="CCHa1", src="figures/figure_1/links/manual/ccha1_m_vnc_deng.png",
              crop=(160, 0, 620, 770), rotate=0, bar_px=78),
         dict(dataset="fafb", peptide="AstA", src="figures/figure_1/links/manual/asta_optic_lobe_deng.png",
              crop=(0, 0, 612, 855), rotate=0, bar_px=144),
         dict(dataset="fafb", peptide="AstC", src="figures/figure_1/links/manual/astc_optic_lobe_deng.png",
              crop=(0, 0, 350, 525), rotate=0, bar_px=108)]


def bounds(o):
    l, b, r, t = (ctypes.c_float() for _ in range(4))
    R.FPDFPageObj_GetBounds(o.raw, l, b, r, t)
    return l.value, b.value, r.value, t.value


def lines(page):
    """(line text, x0, x1, y_top, y_bottom) for each text line, located by searching the page for the line, in pt."""
    tp = page.get_textpage(); h = page.get_size()[1]; out = []
    for ln in dict.fromkeys(x.strip() for x in tp.get_text_range().replace("\r", "").split("\n")):
        if not ln: continue
        sr = tp.search(ln, match_case=True, match_whole_word=False)
        while True:
            hit = sr.get_next()
            if not hit: break
            i0, n = hit; bx = [tp.get_charbox(i0 + q) for q in range(n)]
            out.append((ln, min(b[0] for b in bx), max(b[2] for b in bx), h - max(b[3] for b in bx), h - min(b[1] for b in bx)))
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for ds, stem in PAGES.items():
        pdf = os.path.join(SRC, stem + ".pdf"); assert os.path.exists(pdf), pdf
        doc = pdfium.PdfDocument(pdf); pg = doc[0]; W, H = pg.get_size()
        pg.render(scale=PNG_DPI / 72).to_pil().convert("RGB").save(os.path.join(SRC, stem + ".png"))
        objs = list(pg.get_objects(max_depth=3))
        bars = [bounds(o) for o in objs if o.type == R.FPDF_PAGEOBJ_PATH]
        bars = [b for b in bars if 0.15 * 72 < b[2] - b[0] < 0.9 * 72 and b[3] - b[1] < 4]
        imgs = []
        for o in objs:
            if o.type != R.FPDF_PAGEOBJ_IMAGE: continue
            l, b, r, t = bounds(o)
            # LM images: right half of the FAFB / BANC pages; on MANC the one image that is not a skeleton/EM tile
            if ds in ("fafb", "banc") and l < W / 2: continue
            if ds == "manc" and not any(l <= x0 and x1 <= r and b <= y0 and y1 <= t for x0, y0, x1, y1 in bars): continue
            pw, ph = ctypes.c_uint(), ctypes.c_uint(); R.FPDFImageObj_GetImagePixelSize(o.raw, pw, ph)
            imgs.append(dict(o=o, l=l, b=b, r=r, t=t, pw=pw.value, ph=ph.value))
        tx = lines(pg)
        # row anchors: peptide titles (FAFB / BANC: the bold peptide names; MANC: the label inside the image)
        if ds in ("fafb", "banc"):
            # titles: lines that are not "<type> (n = k)" and not a scale label
            meta = [w for w in tx if "(n =" not in w[0] and "µm" not in w[0] and "um" != w[0][-2:]]
        for k_img, im in enumerate(sorted(imgs, key=lambda d: -d["t"])):
            bar = [b for b in bars if im["l"] <= b[0] and b[2] <= im["r"] and im["b"] <= b[1] and b[3] <= im["t"]]
            assert len(bar) == 1, (ds, k_img, len(bar))
            bar_pt = bar[0][2] - bar[0][0]
            um_per_px = BAR_UM / bar_pt * (im["r"] - im["l"]) / im["pw"]
            top = H - im["t"]
            if ds == "manc":
                lab = " ".join(w[0] for w in tx if im["l"] <= w[1] <= im["r"] and H - im["t"] - 2 <= w[3] <= H - im["t"] + 30
                               and "µm" not in w[0])
                pep = re.sub(r"[^A-Za-z0-9]+", "", lab.split(">")[0]) or "LM"
            else:
                # the peptide whose title is the nearest at or above the image's top edge (+ 0.4 in slack)
                above = [w for w in meta if w[3] <= top + 0.4 * 72]
                pep = max(above, key=lambda w: w[3])[0]; lab = ""
            rows.append(dict(dataset=ds, peptide=pep, label=lab, top_in=round(top / 72, 3)))
            rows[-1].update(x0_in=round(im["l"] / 72, 3), x1_in=round(im["r"] / 72, 3), px_w=im["pw"], px_h=im["ph"],
                            um_per_px=round(um_per_px, 5), width_um=round(um_per_px * im["pw"], 1), source_pdf=pdf,
                            _o=im["o"])
    # order within a peptide by vertical position; name files
    out = []
    for ds in PAGES:
        for pep in dict.fromkeys(r["peptide"] for r in rows if r["dataset"] == ds):
            rs = sorted([r for r in rows if r["dataset"] == ds and r["peptide"] == pep], key=lambda r: r["top_in"])
            for k, r in enumerate(rs, 1):
                f = os.path.join(OUT, f"{ds}_{pep}" + (f"_{k}" if len(rs) > 1 else "") + ".png")
                r["_o"].get_bitmap(render=False).to_pil().convert("RGB").save(f)
                r.update(k=k, file=f); del r["_o"]; out.append(r)
    # extra images (EXTRA above): placed in the dataset's LM column, after its last row
    from PIL import Image
    for e in EXTRA:
        im = Image.open(e["src"]).convert("RGB").crop(e["crop"]).rotate(e["rotate"], expand=True)
        f = os.path.join(OUT, f"{e['dataset']}_{e['peptide']}.png"); im.save(f)
        same = [r for r in out if r["dataset"] == e["dataset"]]
        if not same: raise SystemExit(f"EXTRA {e['dataset']} {e['peptide']}: no Meet row in that dataset to take the column from")
        upx = BAR_UM / e["bar_px"]
        out.append(dict(dataset=e["dataset"], peptide=e["peptide"], k=1, label="", file=f, px_w=im.width, px_h=im.height,
                        um_per_px=round(upx, 5), width_um=round(upx * im.width, 1),
                        top_in=round(max(r["top_in"] for r in same) + 1.5, 3), x0_in=same[0]["x0_in"], x1_in=same[0]["x1_in"],
                        source_pdf=e["src"]))
    cols = ["dataset", "peptide", "k", "label", "file", "px_w", "px_h", "um_per_px", "width_um", "top_in", "x0_in", "x1_in", "source_pdf"]
    with open(os.path.join(OUT, "lm_images_index.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); [w.writerow({c: r[c] for c in cols}) for r in out]
    for r in out: print(r["dataset"], r["peptide"], r["k"], r["px_w"], "x", r["px_h"], "| %.3f um/px | %.0f um wide" % (r["um_per_px"], r["width_um"]), r["label"])


if __name__ == "__main__":
    sys.exit(main())
