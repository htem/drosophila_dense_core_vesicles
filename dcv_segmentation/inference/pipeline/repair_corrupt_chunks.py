#!/usr/bin/env python3
"""Find (and optionally delete) chunk files left corrupt by a killed writer.

WHY THEY EXIST. Tiles are not chunk-aligned: chunks are 512x512x1 but tiles start
at EM_MIN_X + MARGIN = 8256, and 8256 % 512 = 64. So every tile write straddles
chunk boundaries and tensorstore must READ-MODIFY-WRITE the edge chunks. If a task
is SIGKILLed mid-write (OOM, timeout, scancel), the new shorter blosc stream lands
on top of the older longer one without truncation, leaving a file whose size
exceeds the compressed length in its own header.

WHY IT MATTERS. Every later write to that chunk fails on the read half:
    FAILED_PRECONDITION: Invalid blosc-compressed data; at byte 0
so write_to_zarr returns False, the slice joins failed_slices, and no marker is
written. RERUNNING THE SECTION DOES NOT HELP -- the rerun hits the same chunk and
fails identically. The corrupt file must be deleted first; a fresh write then
creates it cleanly with no read involved.

    python repair_corrupt_chunks.py --config ../configs/fafb_cell_783_v6.yaml --z 1700,1702
    python repair_corrupt_chunks.py --config ... --all            # whole volume (slow)
    python repair_corrupt_chunks.py --config ... --all --delete   # actually remove them
"""
import argparse, os, struct, sys, yaml

def corrupt(path):
    """True if the file is shorter/longer than its own blosc header says."""
    sz = os.path.getsize(path)
    if sz < 16:
        return True, sz, -1
    with open(path, "rb") as fh:
        h = fh.read(16)
    cbytes = struct.unpack("<III", h[4:16])[2]
    return cbytes != sz, sz, cbytes

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--z", default=None, help="comma list of z to check")
    p.add_argument("--all", action="store_true", help="check every chunk (slow)")
    p.add_argument("--delete", action="store_true", help="remove the corrupt files")
    p.add_argument("--out", default="/tmp/corrupt_chunks.txt")
    a = p.parse_args()
    if not (a.z or a.all):
        sys.exit("give --z or --all")
    root = yaml.safe_load(open(a.config))["global_dcvs"]["path"].rstrip("/")
    want = None if a.all else {s.strip() for s in a.z.split(",")}

    # Chunk paths are deterministic: <root>/<x>/<y>/<z>. For a --z list, stat the exact
    # file instead of listing the directory: a y-dir holds up to 7,060 entries and there
    # are ~33k of them, so listdir-and-filter is hundreds of millions of string compares
    # over NFS (measured: still unfinished after 90 minutes). os.stat on a known path is
    # O(1) and finishes in minutes.
    bad, checked = [], 0
    if want is not None:
        xs = sorted((d for d in os.listdir(root) if d.isdigit()), key=int)
        for i, x in enumerate(xs):
            xp = os.path.join(root, x)
            try: ys = [d for d in os.listdir(xp) if d.isdigit()]
            except OSError: continue
            for y in ys:
                for f in want:
                    fp = os.path.join(xp, y, f)
                    try: isbad, sz, cb = corrupt(fp)
                    except OSError: continue
                    checked += 1
                    if isbad: bad.append((fp, sz, cb))
            if (i + 1) % 25 == 0:
                print(f"  ...{i+1}/{len(xs)} x-dirs: {checked:,} chunks, "
                      f"{len(bad)} corrupt", flush=True)
        _report(bad, checked, a); return

    for x in sorted(os.listdir(root)):
        xp = os.path.join(root, x)
        if not os.path.isdir(xp):
            continue
        for y in os.listdir(xp):
            yp = os.path.join(xp, y)
            if not os.path.isdir(yp):
                continue
            for f in os.listdir(yp):
                if want is not None and f not in want:
                    continue
                fp = os.path.join(yp, f)
                checked += 1
                isbad, sz, cb = corrupt(fp)
                if isbad:
                    bad.append((fp, sz, cb))
        if a.all and checked and int(x) % 20 == 0:
            print(f"  ...{x}: {checked:,} checked, {len(bad)} corrupt", flush=True)

    _report(bad, checked, a)
    return


def _report(bad, checked, a):
    print(f"\nchecked {checked:,} chunks, CORRUPT {len(bad)}")
    zs = sorted({int(os.path.basename(p_)) for p_, _, _ in bad})
    if zs:
        print(f"affected z ({len(zs)}): {zs}")
    for fp, sz, cb in bad[:30]:
        print(f"   {fp.split('.zarr/')[1]:<24} size {sz:>8}  header {cb:>8}")
    with open(a.out, "w") as fh:
        fh.write("\n".join(p_ for p_, _, _ in bad))
    print(f"paths -> {a.out}")
    if a.delete and bad:
        for fp, _, _ in bad:
            try: os.remove(fp)
            except OSError as e: print("  could not remove", fp, e)
        print(f"DELETED {len(bad)} chunk files. Now rerun the sections covering z={zs}")
    elif bad:
        print("(dry run -- pass --delete to remove)")

if __name__ == "__main__":
    main()
