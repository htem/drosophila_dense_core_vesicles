#!/usr/bin/env python3
"""Animation of the shared connectivity groups of DCV-rich cell types: neuroanatomy only.

Builds one frame per connectivity group (C1, C2, ...), each showing the group's neurons drawn over the brain or
nerve cord silhouette, with the group's name as a caption, and writes

    <out_dir>/<stem>.mp4          H.264, yuv420p, no audio
    <out_dir>/<stem>.gif          looping
    <out_dir>/<stem>_frame01.png  the first frame

Inputs
  --tile-dir   the tile directory of build_cluster_influence_gallery() (R/figures/panels_cluster_influence_gallery.R,
               set with DCV_CIG_TILE_DIR). It holds one grey PNG of neuron ink per group (C<n>.png) and the two region
               silhouettes (silhouette_brain.rds, silhouette_cord.rds). No mesh is rendered here.
  --names      data/derived/clusters/cluster_names.csv (columns cluster, cluster_name).

The composition follows the gallery: black ink over a flat grey silhouette, the nerve cord turned 180 degrees.
Every tile is enlarged by the same factor, so the brain and the cord are drawn at one scale in every frame.

Requires python3 with Pillow and numpy, Rscript with the png package (to read the silhouettes) and ffmpeg.

Run
  python3 build_scg_anatomy_animation.py --tile-dir <tiles> --names <cluster_names.csv> --out-dir <out>
"""
import argparse
import csv
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

INK_DARKEN = 0.65        # stored ink is raised to this power, as in the gallery (keeps thin cables black)
FRAME_W = 1200           # frame width, px
CAPTION_H = 120          # band at the top that holds the caption, px
MARGIN = 30              # white space under the caption band and at the foot, px
NAME_PX, TAG_PX = 50, 32 # caption sizes: group name, group number
NAME_COL, TAG_COL = (0, 0, 0), (120, 120, 120)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tile-dir", required=True, type=Path)
    p.add_argument("--names", required=True, type=Path)
    p.add_argument("--out-dir", required=True, type=Path)
    p.add_argument("--stem", default="11_scg_anatomy")
    p.add_argument("--seconds", type=float, default=0.8, help="time per frame")
    p.add_argument("--zoom", type=float, default=1.5, help="enlargement applied to every tile")
    p.add_argument("--silhouette-tone", type=float, default=0.90, help="grey level of the region silhouette (0-1)")
    p.add_argument("--font", default="/System/Library/Fonts/Helvetica.ttc", help="a sans-serif TrueType font")
    return p.parse_args()


def read_silhouettes(tile_dir, tmp):
    """The two silhouettes are R matrices; Rscript writes them as PNGs, which are read back as 0-1 arrays."""
    out = {}
    for block in ("brain", "cord"):
        rds, png = tile_dir / f"silhouette_{block}.rds", Path(tmp) / f"silhouette_{block}.png"
        if not rds.exists():
            raise FileNotFoundError(rds)
        subprocess.run(["Rscript", "-e", "a <- commandArgs(TRUE); png::writePNG(readRDS(a[1]) * 1, a[2])",
                        str(rds), str(png)], check=True, capture_output=True)
        out[block] = np.asarray(Image.open(png).convert("L"), dtype=float) / 255
    return out


def compose_tile(ink_png, silhouettes, tone):
    """Black neuron ink over the flat grey silhouette of the region the tile shows; returns (block, image)."""
    ink = np.asarray(Image.open(ink_png).convert("L"), dtype=float) / 255
    block = [b for b, s in silhouettes.items() if s.shape == ink.shape]
    if len(block) != 1:
        raise ValueError(f"{ink_png.name}: tile shape {ink.shape} matches {len(block)} silhouettes, expected 1")
    block = block[0]
    grey = (1 - (1 - tone) * silhouettes[block]) * (1 - ink ** INK_DARKEN)
    if block == "cord":                      # the cached cord tiles are upside down; the gallery turns them too
        grey = grey[::-1, ::-1]
    return block, Image.fromarray(np.round(grey * 255).astype(np.uint8), "L")


def draw_caption(frame, name, tag, font_path):
    """Group name, large, with the group number smaller and grey beside it, centred as one line."""
    draw = ImageDraw.Draw(frame)
    name_px, tag_px, gap = NAME_PX, TAG_PX, 18
    while True:                              # shrink a caption that would not fit the frame
        f_name, f_tag = ImageFont.truetype(font_path, name_px), ImageFont.truetype(font_path, tag_px)
        w = draw.textlength(name, font=f_name) + gap + draw.textlength(tag, font=f_tag)
        if w <= FRAME_W - 2 * MARGIN or name_px <= 20:
            break
        name_px, tag_px = name_px - 2, max(tag_px - 1, 14)
    x, base = (FRAME_W - w) / 2, CAPTION_H * 0.62
    draw.text((x, base), name, font=f_name, fill=NAME_COL, anchor="ls")
    draw.text((x + draw.textlength(name, font=f_name) + gap, base), tag, font=f_tag, fill=TAG_COL, anchor="ls")


def main():
    a = parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    with open(a.names, newline="") as fh:
        names = {r["cluster"]: r["cluster_name"] for r in csv.DictReader(fh)}
    clusters = sorted(names, key=lambda c: int(re.sub(r"\D", "", c)))
    missing = [c for c in clusters if not (a.tile_dir / f"{c}.png").exists()]
    if missing:
        raise FileNotFoundError(f"no tile for {', '.join(missing)} in {a.tile_dir}")

    with tempfile.TemporaryDirectory() as tmp:
        silhouettes = read_silhouettes(a.tile_dir, tmp)
        tiles = []
        for c in clusters:
            block, im = compose_tile(a.tile_dir / f"{c}.png", silhouettes, a.silhouette_tone)
            tiles.append((c, block, im.resize((round(im.width * a.zoom), round(im.height * a.zoom)), Image.LANCZOS)))
        tiles.sort(key=lambda t: t[1] != "brain")      # every brain group first, then the nerve cord groups (stable)
        if max(t[2].width for t in tiles) > FRAME_W:
            raise ValueError("--zoom makes a tile wider than the frame")
        body_h = max(t[2].height for t in tiles)
        frame_h = CAPTION_H + body_h + 2 * MARGIN
        frame_h += frame_h % 2               # H.264 needs even dimensions

        frames = []
        for i, (c, block, im) in enumerate(tiles, 1):
            frame = Image.new("RGB", (FRAME_W, frame_h), "white")
            frame.paste(im.convert("RGB"), ((FRAME_W - im.width) // 2, CAPTION_H + MARGIN + (body_h - im.height) // 2))
            draw_caption(frame, names[c], c, a.font)
            frame.save(Path(tmp) / f"frame_{i:03d}.png")
            frames.append(frame)

        frames[0].save(a.out_dir / f"{a.stem}_frame01.png", optimize=True)
        # the frames are grey, so one 32-level grey palette serves the whole GIF
        grey = [f.convert("L").quantize(32, dither=Image.Dither.NONE) for f in frames]
        grey[0].save(a.out_dir / f"{a.stem}.gif", save_all=True, append_images=grey[1:], duration=round(a.seconds * 1000),
                     loop=0, optimize=True, disposal=1)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", f"{1 / a.seconds:.6f}",
                        "-i", str(Path(tmp) / "frame_%03d.png"), "-vf", "fps=30,format=yuv420p", "-c:v", "libx264",
                        "-crf", "18", "-preset", "slow", "-movflags", "+faststart", "-an",
                        str(a.out_dir / f"{a.stem}.mp4")], check=True)
    print(f"{len(frames)} frames of {FRAME_W} x {frame_h} px, {a.seconds} s each; "
          f"{sum(b == 'brain' for _, b, _ in tiles)} brain, {sum(b == 'cord' for _, b, _ in tiles)} nerve cord")


if __name__ == "__main__":
    main()
