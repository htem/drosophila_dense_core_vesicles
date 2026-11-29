import fitz, sys
src, out, rot = sys.argv[1], sys.argv[2], int(sys.argv[3])
# optional 4th argument "alln": draw one antennal-lobe LOCAL neuron (ASB 2026-11-02: "Figure 3G can also support the AL
# parts of figure 7, so should include an ALLN"). The thesis graphic has none -- its green local neurons are the
# lateral horn's, dropped below -- so it is drawn here: a soma below-right of the lobe, one neurite to a hub, and a
# branch with a small tuft into five glomeruli, in the palette's `alln` colour.
ALLN = len(sys.argv) > 4 and sys.argv[4] == "alln"
hexrgb = lambda h: tuple(int(h[i:i+2], 16) / 255 for i in (1, 3, 5))
RN, UPN, KC = hexrgb("#F0E442"), hexrgb("#d55e3a"), hexrgb("#B8B8B8")
near = lambda a, b, t=0.03: a is not None and all(abs(x - y) <= t for x, y in zip(a, b))
DROP = [(0.04, 0.69, 0.73), (0.61, 0.79, 0.23), (0.68, 0.36, 0.64), (0.67, 0.36, 0.64)]
def recol(c):
    if c is None: return None
    if near(c, (0.71, 0.12, 0.14)): return UPN
    if near(c, (0.77, 0.52, 0.73)): return KC
    if max(c) < 0.36 and max(c) - min(c) < 0.05: return RN      # the receptor neurons (dark grey)
    return c
p = fitz.open(src)[0]
dr = p.get_drawings()
keep = []
for x in dr:
    r, f, c = x["rect"], x.get("fill"), x.get("color")
    if f and near(f, (0.94, 0.94, 0.95), 0.01) and r.width * r.height > 5000: continue   # stage backgrounds
    if abs(r.width - 22) < 1.5 and abs(r.height - 22) < 1.5 and c and near(c, (0.21, 0.21, 0.21)): continue  # step numbers
    if any(near(f, d) or near(c, d) for d in DROP): continue                              # LH/MB output and local neurons
    keep.append(x)
bb = fitz.Rect(keep[0]["rect"])
for x in keep: bb |= x["rect"]
bb = bb + (-4, -4, 4, 4)
doc = fitz.open(); pg = doc.new_page(width=bb.width, height=bb.height)
sh = pg.new_shape()
for x in keep:
    for it in x["items"]:
        o = it[0]; m = fitz.Matrix(1, 1).pretranslate(-bb.x0, -bb.y0)
        if o == "l": sh.draw_line(it[1] * m, it[2] * m)
        elif o == "c": sh.draw_bezier(it[1] * m, it[2] * m, it[3] * m, it[4] * m)
        elif o == "re": sh.draw_rect(it[1] * m)
        elif o == "qu": sh.draw_quad(it[1] * m)
    sh.finish(fill=recol(x.get("fill")), color=recol(x.get("color")), width=x.get("width") or 1,
              closePath=x.get("closePath", False), even_odd=x.get("even_odd", False),
              fill_opacity=x.get("fill_opacity", 1) or 1, stroke_opacity=x.get("stroke_opacity", 1) or 1,
              lineCap=max(x.get("lineCap", (0,))) if isinstance(x.get("lineCap"), (list, tuple)) else (x.get("lineCap") or 0),
              lineJoin=x.get("lineJoin") or 0)
if ALLN:
    import csv   # the ALLN colour is the palette's `alln` key (ASB 2026-11-03: green), never a typed hex
    with open("settings/paper_colours.csv") as fh:
        _alln = [r["hex"] for r in csv.DictReader(fh) if r["label"] == "alln"]
    if not _alln:
        raise SystemExit("no `alln` key in settings/paper_colours.csv")
    LN = hexrgb(_alln[0]); LN_EDGE = tuple(0.7 * c for c in LN)   # edge = the same hue, darker
    m = fitz.Matrix(1, 1).pretranslate(-bb.x0, -bb.y0)
    P = lambda x, y: fitz.Point(x, y) * m
    soma, hub = (300, 532), (262, 500)
    gl = [(224, 479), (244, 459), (256, 514), (277, 495), (230, 506)]       # glomerulus centres, thesis coordinates
    sh.draw_line(P(*soma), P(*hub))
    for gx, gy in gl:
        sh.draw_line(P(*hub), P(gx, gy))
        for dx, dy in ((-4, -3), (4, -3), (0, 5)):                           # a small tuft in each glomerulus
            sh.draw_line(P(gx, gy), P(gx + dx, gy + dy))
    sh.finish(color=LN, width=1.4, lineCap=1, lineJoin=1)
    sh.draw_circle(P(*soma), 6.5)
    sh.finish(fill=LN, color=LN_EDGE, width=0.6)
sh.commit()
pg.set_rotation(rot)
doc.save(out)
print(len(dr), "drawings,", len(keep), "kept; box", bb)
