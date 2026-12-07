"""Frames for the thread animation of cell types with a known neuropeptide: one captioned frame per cell type (the
top N by cell body NP-DCV density), ordered by neuropeptide and then density.

  Rscript manuscript/thread/known_neuropeptide_types.R known.tsv        # the cell types, from the gallery roster
  python3 manuscript/thread/build_known_neuropeptide_animation.py known.tsv <tile dir> <frame dir> 60
  ffmpeg -framerate 1/0.7 -i <frame dir>/frame_%03d.png -vf fps=30 -pix_fmt yuv420p out.mp4

<tile dir> holds the Data S1 tiles (<stem>_tile.png, 822 x 456 px)."""
import csv, sys, os
from PIL import Image, ImageDraw, ImageFont
known, tiles, out, n_top = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
W, H = 1200, 676
HELV = "/System/Library/Fonts/Helvetica.ttc"
font = lambda px, bold=False: ImageFont.truetype(HELV, px, index=1 if bold else 0)
rows = list(csv.DictReader(open(known), delimiter="\t"))
for r in rows:
    r["density"] = float(r["density"])
    r["caption"] = r["label"].replace("natalisin", "Natalisin")   # FlyBase spelling; the tile prints it lower case
rows = sorted(rows, key=lambda r: -r["density"])[:n_top]
rows.sort(key=lambda r: (r["caption"].lower(), -r["density"]))
os.makedirs(out, exist_ok=True)
FOOT = "Dense core vesicles map neuropeptide signaling across the fly brain-and-cord"
for i, r in enumerate(rows):
    tile = Image.open(os.path.join(tiles, r["stem"] + "_tile.png")).convert("RGB")
    assert tile.size == (822, 456), (r["stem"], tile.size)
    body = tile.crop((0, 106, 822, 456))                 # drop the tile's own two-line header
    bw = 1160; bh = round(350 * bw / 822)
    body = body.resize((bw, bh), Image.LANCZOS)
    im = Image.new("RGB", (W, H), "white"); d = ImageDraw.Draw(im)
    f1 = font(62, True)
    while d.textlength(r["caption"], font=f1) > W - 80: f1 = font(f1.size - 2, True)
    d.text((20, 14), r["caption"], font=f1, fill=(17, 17, 17))
    f2 = font(34)
    d.text((20, 92), r["cell_type"], font=f2, fill=(40, 40, 40))
    pct = float(r["pct"]); f3 = font(22)
    num = f"{pct:.2f}".rstrip("0").rstrip(".")
    last, last2 = num[-1], num[-2:]
    suffix = "th" if last2 in ("11", "12", "13") else {"1": "st", "2": "nd", "3": "rd"}.get(last, "th")
    note = "cell body vesicle density: " + num + suffix + " percentile of cell types"
    d.text((W - 20 - d.textlength(note, font=f3), 102), note, font=f3, fill=(110, 110, 110))
    im.paste(body, (20, 146))
    f4 = font(19)
    d.text(((W - d.textlength(FOOT, font=f4)) / 2, H - 28), FOOT, font=f4, fill=(110, 110, 110))
    im.save(os.path.join(out, f"frame_{i:03d}.png"))
    print(i, r["caption"], "|", r["cell_type"], "|", r["peptides"], f"{pct:.2f}", sep="\t")
