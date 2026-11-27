"""
Generic inference script for 2D UNet detection on large EM volumes.
Uses low-resolution island-finding and optional soma-mask filtering to target
specific biological regions and minimize redundant compute.
Identity-mapping logic for mirroring global BossDB coordinates 1-to-1.
"""

import argparse
import os

# Silence TensorFlow warnings
os.environ['TF_CPP_MIN_LOG_LEVEL'] = '3' 

import sys
import threading
import torch
import numpy as np
import yaml
import traceback
import tensorstore as ts
import concurrent.futures
import itertools
import time
from torch.amp import autocast
from tqdm import tqdm
from scipy import ndimage
from utils import open_tensorstore_vol

# --- GLOBAL CONSTANTS ---
# INNER_SIZE is the useful output per tile; the model actually computes
# (INNER+2*MARGIN)^2, so the margin is pure overhead: 21% at INNER=1024, 11% at 2048,
# 8% at 3072. Bigger tiles also read fewer, larger blocks, which matters more on the
# 4 nm volume (2048x2048x1 raw chunks) than it did on the sharded q75 one. Trade it
# against GPU memory by lowering inference_batch_size. Overridable with --inner-size.
INNER_SIZE = 1024
MARGIN = 64
TILE_SIZE = INNER_SIZE + 2 * MARGIN

CACHE_SIZE_BYTES = 256_000_000
IO_CONCURRENCY = 16
WRITE_THREADS = 16
# Each pending write holds one tile's output, INNER_SIZE^2 bytes (uint8). A fixed
# count was sized when INNER_SIZE was always 1024 (1024 x 1.05 MB = 1.1 GB); at
# inner 2048 the same count queues 4.3 GB, and on slower storage the queue sits at
# its cap instead of draining -- that is what OOMed the 36 G SLURM task after 8 min.
# Budget the QUEUE IN BYTES instead, so it does not scale with tile area.
PENDING_WRITE_BYTES = 768_000_000
MAX_PENDING_WRITES = 1024          # recomputed from INNER_SIZE once args are parsed
# ---------------------------

# Ensure custom models are discoverable
sys.path.append("../../train")
from models import UNet

def load_config():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, required=True)
    parser.add_argument("--slices_per_task", type=int, default=100)
    parser.add_argument("--prefetch_factor", type=int, default=8)
    parser.add_argument("--num_workers", type=int, default=8)
    parser.add_argument("--use_soma_filter", action="store_true", help="Enable targeted soma inference")
    parser.add_argument("--tile_order", choices=["z", "chunk"], default="chunk",
                        help="Order tiles are read in. 'z' finishes a whole slice before "
                             "moving to the next; 'chunk' groups each tile position's z "
                             "together so a source chunk (16 z deep at this mip) is consumed "
                             "while still cached. Same tiles and same output either way.")
    parser.add_argument("--inner-size", dest="inner_size", type=int, default=0,
                        help="Useful output per tile (default 1024). Larger wastes less "
                             "compute on the margin and reads bigger blocks; lower the "
                             "batch size to compensate. Must be a multiple of 16.")
    parser.add_argument("--z-context", dest="z_context", type=int, default=0,
                        help="Override the checkpoint's z_context (0 = use the checkpoint)")
    parser.add_argument("--channels-last", dest="channels_last", action="store_true",
                        help="channels_last memory format; faster convs under AMP on "
                             "tensor-core GPUs, identical output")
    parser.add_argument("--write-threads", dest="write_threads", type=int, default=0,
                        help="Zarr write threads (default WRITE_THREADS=%d). Use 1 when "
                             "the tile grid is NOT chunk-aligned: adjacent tiles then "
                             "share edge chunks, and two threads read-modify-writing the "
                             "same chunk file wedge each other (and can truncate it). "
                             "With --chunk-align this cannot happen, so leave it alone."
                             % WRITE_THREADS)
    parser.add_argument("--chunk-align", dest="chunk_align", type=int, default=0,
                        help="Round tile origins up to a multiple of this (the output "
                             "zarr's xy chunk size). With INNER_SIZE also a multiple, "
                             "every write covers whole chunks and never read-modify-"
                             "writes, so an interrupted task cannot corrupt a chunk. "
                             "0 = off (the FAFB v6 behaviour).")
    parser.add_argument("--batch-size", dest="batch_size", type=int, default=0,
                        help="Override model.inference_batch_size. Tile area scales as "
                             "(inner+2*margin)^2, so a larger --inner-size needs a "
                             "proportionally smaller batch or the forward pass OOMs: "
                             "inner 2048 is 3.6x the area of inner 1024.")
    parser.add_argument("--cache_mb", type=int, default=None,
                        help="tensorstore cache pool size in MB (default 256)")
    parser.add_argument("--http_concurrency", type=int, default=None,
                        help="Concurrent HTTP requests to the EM source")
    parser.add_argument("--no_write", action="store_true",
                        help="Benchmark aid: run inference but skip the Zarr writes, to "
                             "separate read+compute cost from write cost")
    parser.add_argument("--limit_positions", type=int, default=0,
                        help="Benchmark aid: keep only the first N (x, y) tile positions, "
                             "with all of their z. 0 = no limit.")
    args = parser.parse_args()
    
    with open(args.config, "r") as f:
        cfg = yaml.safe_load(f)
    return cfg, args


def get_islands_from_lowres(lr_z, lowres_vol, lowres_to_native_xy_ratio=64):
    """Finds connected components of EM data at low-res."""
    domain = lowres_vol.domain
    if lr_z < domain[2].inclusive_min or lr_z >= domain[2].exclusive_max:
        return [], None
        
    lowres_slice = lowres_vol[:, :, lr_z].read().result()
    lowres_slice = np.squeeze(lowres_slice)
    
    mask = lowres_slice > 0
    if not np.any(mask): return [], None
        
    mask = ndimage.binary_opening(mask, iterations=2)
    mask = ndimage.binary_dilation(mask, iterations=1)
    labeled, _ = ndimage.label(mask)
    
    islands_native = []
    objects = ndimage.find_objects(labeled)
    
    x_offset = int(domain[0].inclusive_min * lowres_to_native_xy_ratio)
    y_offset = int(domain[1].inclusive_min * lowres_to_native_xy_ratio)

    for obj in objects:
        if obj is not None:
            islands_native.append({
                'min_x': int(obj[0].start * lowres_to_native_xy_ratio) + x_offset,
                'max_x': int(obj[0].stop * lowres_to_native_xy_ratio) + x_offset,
                'min_y': int(obj[1].start * lowres_to_native_xy_ratio) + y_offset,
                'max_y': int(obj[1].stop * lowres_to_native_xy_ratio) + y_offset
            })
    return islands_native, mask

class SlabDataset(torch.utils.data.Dataset):
    """Yields (C, H, W) tiles, where C = z_context adjacent sections.

    z_context=1 reproduces the original 2D behaviour exactly. For k>1 the window
    [z-k//2, z+k//2] is fetched as ONE tensorstore request rather than k separate
    ones: the EM is chunked 16 deep at this mip, so the whole window almost always
    lands in a single already-cached chunk and costs no extra I/O. At the volume's
    first and last sections the window is clamped, which replicates the edge slice
    -- the same thing training does at a cutout boundary.
    """
    def __init__(self, tstore_vol, tile_tasks, tile_size, margin, z_context=1,
                 z_min=None, z_max=None, decimate=1):
        # decimate=2 reads the 4 nm volume and takes [::2, ::2] to land on the 8 nm
        # grid. This is NOT a convenience: the BANC ground truth is EM-4nm decimated
        # phase (0,0), while EM-sharded-8nm-jpegq75 is a different rendition, and a
        # model trained on one and run on the other is a domain shift. (The two q75
        # cutouts, bancdcvsoma044/045, are excluded from training for this reason.)
        # Coordinates everywhere else -- tasks, islands, output -- stay on the 8 nm
        # grid; only the read is scaled.
        self.decimate = int(decimate)
        self.vol = tstore_vol
        self.tasks = tile_tasks # format: (gx, gy, gz, out_x, out_y, out_z)
        self.tile_size = tile_size
        self.margin = margin
        self.z_context = int(z_context)
        self.r = self.z_context // 2
        d = tstore_vol.domain
        self.z_min = d[2].inclusive_min if z_min is None else z_min
        self.z_max = d[2].exclusive_max if z_max is None else z_max

    def __len__(self): return len(self.tasks)

    def __getitem__(self, idx):
        gx, gy, gz, ox, oy, oz = self.tasks[idx]
        m = self.margin
        inner = self.tile_size - 2 * m
        d = self.decimate
        xs = slice((gx - m) * d, (gx + inner + m) * d)
        ys = slice((gy - m) * d, (gy + inner + m) * d)
        if self.z_context == 1:
            patch = np.squeeze(self.vol[xs, ys, int(gz)].read().result())
            if d > 1:
                patch = patch[::d, ::d]
            if patch.ndim == 2:
                patch = patch[np.newaxis, ...]
        else:
            lo = int(gz) - self.r
            hi = int(gz) + self.r + 1
            clo, chi = max(lo, self.z_min), min(hi, self.z_max)
            blk = np.squeeze(self.vol[xs, ys, clo:chi].read().result())   # (X, Y, Zc)
            if blk.ndim == 2:                       # a single section came back
                blk = blk[..., np.newaxis]
            if d > 1:
                blk = blk[::d, ::d]                 # decimate in xy, keep every z
            blk = np.transpose(blk, (2, 0, 1))      # -> (Zc, X, Y)
            # clamp-pad to the full window, mirroring the dataset's edge behaviour
            if clo > lo:
                blk = np.concatenate([np.repeat(blk[:1], clo - lo, axis=0), blk], axis=0)
            if chi < hi:
                blk = np.concatenate([blk, np.repeat(blk[-1:], hi - chi, axis=0)], axis=0)
            patch = blk
        return torch.from_numpy(np.ascontiguousarray(patch)).float() / 255.0, \
               np.array([ox, oy, oz])

# --- Write instrumentation -------------------------------------------------------
# The local runs hang AFTER inference reaches 100%, inside the write drain, with no
# output at all -- so there is no way to tell a slow drain from one wedged write. These
# counters make the drain observable: every write registers its tile before starting and
# clears it on return, so at any moment we can name the tiles still in flight and how
# long each has been there. Cost is one dict insert/delete per tile.
SLOW_WRITE_S = 30.0          # warn about any single write taking longer than this
DRAIN_REPORT_S = 10.0        # how often the drain prints while it is still working

_write_lock = threading.Lock()
_write_inflight = {}         # seq -> (x, y, z, t_start)
_write_seq = itertools.count()
_write_stats = dict(n=0, total_s=0.0, max_s=0.0, slow=0, failed=0)


def _inflight_report(limit=5):
    """(count, 'oldest tiles' string) for the writes currently running."""
    now = time.time()
    with _write_lock:
        items = sorted(_write_inflight.values(), key=lambda v: v[3])
    desc = "  ".join(f"x{x} y{y} z{z} ({now - t:.0f}s)" for x, y, z, t in items[:limit])
    return len(items), desc


def write_to_zarr(ts_vol, data, x, y, z):
    seq = next(_write_seq)
    t0 = time.time()
    with _write_lock:
        _write_inflight[seq] = (x, y, z, t0)
    try:
        ts_vol[x : x + data.shape[0], y : y + data.shape[1], z].write(data).result()
        return True
    except Exception:
        with _write_lock:
            _write_stats["failed"] += 1
        traceback.print_exc()
        return False
    finally:
        dt = time.time() - t0
        with _write_lock:
            _write_inflight.pop(seq, None)
            _write_stats["n"] += 1
            _write_stats["total_s"] += dt
            if dt > _write_stats["max_s"]:
                _write_stats["max_s"] = dt
            if dt > SLOW_WRITE_S:
                _write_stats["slow"] += 1
                print(f"[write] SLOW {dt:.1f}s  x{x} y{y} z{z}", flush=True)


# --- Per-slice progress, so a timed-out task resumes instead of redoing its whole slab.
# One empty marker file per finished absolute z, written only once every tile of that
# slice has been confirmed written. A slice interrupted mid-way has no marker and is
# simply recomputed; nothing is ever skipped on the strength of a partial write.
def progress_dir_for(cfg):
    return f"{cfg['global_dcvs']['path'].rstrip('/')}_progress"


def load_done_slices(progress_dir):
    if not os.path.isdir(progress_dir):
        return set()
    done = set()
    for f in os.listdir(progress_dir):
        if f.startswith("z") and f.endswith(".done"):
            try:
                done.add(int(f[1:-5]))
            except ValueError:
                pass
    return done


def mark_slice_done(progress_dir, z):
    tmp = os.path.join(progress_dir, f".z{z:05d}.tmp")
    try:
        with open(tmp, "w"):
            pass
        os.replace(tmp, os.path.join(progress_dir, f"z{z:05d}.done"))
    except Exception:
        traceback.print_exc()

def out_metadata(cfg):
    """Zarr metadata for the prediction volume.

    chunks and fill_value come from the config so an EXISTING volume keeps the metadata
    it was created with -- tensorstore refuses to open one with a mismatched spec.

    fill_value 0 lets tensorstore omit all-zero chunks instead of writing them out. With
    the default null fill it cannot tell a written zero from an unwritten voxel, so every
    chunk over empty resin is materialised, and that is most of the inode load. Set it
    only on a NEW volume. Reads are unaffected either way (missing chunk reads as 0).
    """
    z = cfg['zarr']
    md = {
        'shape': z['zarr_shape'],
        'chunks': z.get('chunks', [512, 512, 1]),
        'dtype': '|u1', 'dimension_separator': '/',
    }
    if z.get('fill_value') is not None:
        md['fill_value'] = int(z['fill_value'])
    return md


if __name__ == "__main__":
    import torch.multiprocessing as mp
    try: mp.set_start_method('spawn', force=True)
    except RuntimeError: pass

    cfg, args = load_config()
    if args.inner_size:
        INNER_SIZE = args.inner_size
        TILE_SIZE = INNER_SIZE + 2 * MARGIN
        assert TILE_SIZE % 16 == 0, (
            f"tile {TILE_SIZE} must be a multiple of 16: the UNet pools 4x and the "
            f"decoder concatenation fails otherwise")
        print(f"inner {INNER_SIZE}, tile {TILE_SIZE} "
              f"({100 * (1 - (INNER_SIZE / TILE_SIZE) ** 2):.0f}% of compute is margin)")
    MAX_PENDING_WRITES = max(64, PENDING_WRITE_BYTES // (INNER_SIZE * INNER_SIZE))
    print(f"write queue: <= {MAX_PENDING_WRITES} tiles "
          f"({MAX_PENDING_WRITES * INNER_SIZE * INNER_SIZE / 2**30:.2f} GiB held)")
    CHUNK_ALIGN = int(args.chunk_align)
    if CHUNK_ALIGN:
        print(f"chunk-align: tile origins rounded up to a multiple of {CHUNK_ALIGN}"
              f"  (INNER_SIZE {INNER_SIZE} % {CHUNK_ALIGN} = {INNER_SIZE % CHUNK_ALIGN})")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.backends.cudnn.benchmark = True

    # 1. Resolutions
    NATIVE_Z_RES = cfg['highres_em']['mip'][2]
    LOWRES_Z_RES = cfg['lowres_em']['mip'][2]
    SOMA_Z_RES   = cfg.get('soma_mask', {}).get('res_z_nm', NATIVE_Z_RES)
    
    Z_RATIO_LOWRES = LOWRES_Z_RES // NATIVE_Z_RES
    Z_RATIO_SOMA   = SOMA_Z_RES   // NATIVE_Z_RES

    # 2. Volumes
    cache_bytes = (args.cache_mb * 1_000_000) if args.cache_mb else CACHE_SIZE_BYTES
    ctx_spec = {'cache_pool': {'total_bytes_limit': cache_bytes},
                'data_copy_concurrency': {'limit': IO_CONCURRENCY}}
    if args.http_concurrency:
        ctx_spec['http_request_concurrency'] = {'limit': args.http_concurrency}
    ctx = ts.Context(ctx_spec)
    EM_DECIMATE = int(cfg['highres_em'].get('decimate', 1))
    em_vol = open_tensorstore_vol(cfg['highres_em']['path'], cfg['highres_em']['mip'], ctx,
                                  coord_offset=cfg['highres_em'].get('coord_offset'))
    if EM_DECIMATE > 1:
        print(f"EM read at {cfg['highres_em']['mip']} and decimated [::{EM_DECIMATE},"
              f"::{EM_DECIMATE}] onto the "
              f"{[cfg['highres_em']['mip'][0]*EM_DECIMATE, cfg['highres_em']['mip'][1]*EM_DECIMATE, cfg['highres_em']['mip'][2]]} grid "
              f"-- matches how the ground-truth cutouts were made.")
    lowres_vol = open_tensorstore_vol(cfg['lowres_em']['path'], cfg['lowres_em']['mip'], ctx,
                                      coord_offset=cfg['lowres_em'].get('coord_offset'))
    
    em_domain = em_vol.domain
    # Bounds are expressed on the OUTPUT grid (post-decimation); z is never decimated.
    EM_MIN_Z = em_domain[2].inclusive_min
    EM_MAX_Z = em_domain[2].exclusive_max
    EM_MIN_X = em_domain[0].inclusive_min // EM_DECIMATE
    EM_MAX_X = em_domain[0].exclusive_max // EM_DECIMATE
    EM_MIN_Y = em_domain[1].inclusive_min // EM_DECIMATE
    EM_MAX_Y = em_domain[1].exclusive_max // EM_DECIMATE

    # Output Zarr
    out_vol = ts.open({
        'driver': 'zarr',
        'kvstore': {'driver': 'file', 'path': cfg['global_dcvs']['path']},
        'metadata': out_metadata(cfg),
        'create': True, 'open': True,
    }, context=ctx).result()

    soma_roi_vol = None
    if args.use_soma_filter:
        soma_roi_vol = open_tensorstore_vol(cfg['soma_mask']['path'], None, ctx, driver='zarr')

    # 3. Task Generation
    task_id = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))
    z_start_abs = EM_MIN_Z + (task_id * args.slices_per_task)
    z_end_abs = min(z_start_abs + args.slices_per_task, EM_MAX_Z)

    progress_dir = progress_dir_for(cfg)
    os.makedirs(progress_dir, exist_ok=True)
    done_slices = load_done_slices(progress_dir)
    n_done_here = sum(1 for z in range(z_start_abs, z_end_abs) if z in done_slices)
    print(f"Precomputing Task List for absolute Z={z_start_abs} to {z_end_abs}...")
    if n_done_here:
        print(f"Resuming: {n_done_here}/{z_end_abs - z_start_abs} slices already complete "
              f"(markers in {progress_dir}); recomputing the remaining "
              f"{z_end_abs - z_start_abs - n_done_here}.")
    slab_tasks = []

    last_lr_z = -1; last_s_z = -1; current_em_mask = None; current_islands = []; current_soma_mask = None

    for z in tqdm(range(z_start_abs, z_end_abs)):
        if z in done_slices:
            continue
        lr_z = z // Z_RATIO_LOWRES
        s_z = z // Z_RATIO_SOMA
        
        if lr_z != last_lr_z:
            current_islands, current_em_mask = get_islands_from_lowres(lr_z, lowres_vol)
            last_lr_z = lr_z
            
        if current_em_mask is None: continue
        
        if args.use_soma_filter and s_z != last_s_z:
            if s_z < soma_roi_vol.shape[2]:
                current_soma_mask = np.squeeze(soma_roi_vol[:, :, s_z].read().result())
                last_s_z = s_z

        for island in current_islands:
            # CHUNK-ALIGN THE TILE GRID. Writes are chunk-aligned only if the tile
            # origin is a multiple of the output chunk width AND INNER_SIZE is too.
            # Otherwise tensorstore must READ-MODIFY-WRITE each edge chunk, and a task
            # SIGKILLed mid-write leaves a chunk whose file is longer than its blosc
            # header claims -- after which EVERY later write to it fails and the section
            # can never be marked, however many times it is rerun (FAFB lost 3 sections
            # this way; see repair_corrupt_chunks.py). Aligning costs at most one chunk
            # width at the volume edge, which is outside the tissue.
            offset_x = EM_MIN_X + MARGIN
            offset_y = EM_MIN_Y + MARGIN
            if CHUNK_ALIGN and INNER_SIZE % CHUNK_ALIGN == 0:
                offset_x = -(-offset_x // CHUNK_ALIGN) * CHUNK_ALIGN
                offset_y = -(-offset_y // CHUNK_ALIGN) * CHUNK_ALIGN
            max_safe_x = EM_MAX_X - INNER_SIZE - MARGIN
            max_safe_y = EM_MAX_Y - INNER_SIZE - MARGIN

            if island['min_x'] <= offset_x:
                ix_s = offset_x
            else:
                ix_s = offset_x + ((island['min_x'] - offset_x) // INNER_SIZE) * INNER_SIZE

            if island['min_y'] <= offset_y:
                iy_s = offset_y
            else:
                iy_s = offset_y + ((island['min_y'] - offset_y) // INNER_SIZE) * INNER_SIZE
            
            for x in range(ix_s, min(island['max_x'], max_safe_x), INNER_SIZE):
                for y in range(iy_s, min(island['max_y'], max_safe_y), INNER_SIZE):
                    lx = (x - int(lowres_vol.domain[0].inclusive_min * 64)) // 64
                    ly = (y - int(lowres_vol.domain[1].inclusive_min * 64)) // 64

                    # Footprint of ONE tile on the 64x-coarser lowres grid. This was
                    # hardcoded to 16, which is INNER_SIZE//64 only when INNER_SIZE is
                    # 1024: at --inner-size 2048 it tested just the top-left quarter of
                    # the tile and silently skipped tiles whose tissue lay outside that
                    # quadrant (523 tiles emitted where 586 hold data, ~11% of the
                    # section dropped). Clamp rather than skip at the edge, so a tile
                    # that runs past the lowres bound is still tested on what overlaps.
                    lw = max(1, INNER_SIZE // 64)
                    if lx < 0 or ly < 0 or lx >= current_em_mask.shape[0] or ly >= current_em_mask.shape[1]:
                        continue
                    lx1 = min(lx + lw, current_em_mask.shape[0])
                    ly1 = min(ly + lw, current_em_mask.shape[1])

                    valid = np.any(current_em_mask[lx : lx1, ly : ly1])
                    if valid and args.use_soma_filter:
                        valid = np.any(current_soma_mask[lx : lx1, ly : ly1])
                    
                    if valid:
                        # IDENTITY MAPPING: Output index equals global EM index
                        slab_tasks.append((x, y, z, x, y, z))

    unique_tasks = []
    seen = set()
    for t in slab_tasks:
        if t not in seen:
            unique_tasks.append(t); seen.add(t)
    if args.limit_positions:
        keep, seen_xy = [], []
        for t in unique_tasks:
            xy = (t[0], t[1])
            if xy not in seen_xy:
                if len(seen_xy) >= args.limit_positions:
                    continue
                seen_xy.append(xy)
            keep.append(t)
        print(f"--limit_positions {args.limit_positions}: {len(unique_tasks)} -> {len(keep)} "
              f"tiles over {len(seen_xy)} positions")
        unique_tasks = keep

    # The EM is chunked (128, 128, 16) at this mip: one fetched chunk carries 16 z. Reading a
    # whole slice before moving on means each chunk is fetched, used for one z, and evicted
    # before the next z needs it. Grouping by z-block then tile position keeps every chunk hot
    # for all 16 of its slices. Tiles and outputs are identical; only the order changes.
    if args.tile_order == "chunk":
        try:
            z_chunk = int(em_vol.chunk_layout.read_chunk.shape[2])
        except Exception:
            z_chunk = 16
        unique_tasks.sort(key=lambda t: ((int(t[2]) - EM_MIN_Z) // z_chunk,
                                         int(t[0]), int(t[1]), int(t[2])))
        print(f"tile order: chunk-major (z blocks of {z_chunk})")
    else:
        print("tile order: z-major (one slice at a time)")

    slab_tasks = np.array(unique_tasks, dtype=np.int32)
    print(f"Total tiles in slab: {len(slab_tasks)}")

    # Tiles still owed per slice. A slice is finished when its count reaches zero; slices
    # with no tiles at all (outside the lowres domain, or no EM islands) are done already.
    tiles_left = {}
    if len(slab_tasks):
        zs, counts = np.unique(slab_tasks[:, 5], return_counts=True)
        tiles_left = {int(z): int(c) for z, c in zip(zs, counts)}
    for z in range(z_start_abs, z_end_abs):
        if z not in done_slices and z not in tiles_left:
            mark_slice_done(progress_dir, z)

    progress_lock = threading.Lock()
    failed_slices = set()

    def make_write_callback(z):
        def _cb(fut):
            try:
                ok = fut.result()
            except Exception:
                ok = False
            with progress_lock:
                if not ok:
                    failed_slices.add(z)      # never marked; recomputed on the next run
                    return
                tiles_left[z] -= 1
                finished = tiles_left[z] == 0 and z not in failed_slices
            if finished:
                mark_slice_done(progress_dir, z)
        return _cb

    if len(slab_tasks) == 0: sys.exit(0)
    
    # 4. Model Setup
    # z_context and the head count come FROM THE CHECKPOINT, not from constants here:
    # a 2.5D model loaded as in_channels=1 fails outright, and a 2-head (binary+distance)
    # model loaded as out_channels=1 fails the same way. Both were hardcoded before.
    ck = torch.load(cfg['model']['checkpoint'], map_location=device, weights_only=False)
    z_context = int(args.z_context if args.z_context
                    else ck.get("z_context", cfg['model'].get('z_context', 1)))
    out_channels = 1 + int(ck.get("predict_dist", False))
    print(f"model: z_context={z_context}  out_channels={out_channels}  "
          f"(epoch {ck.get('epoch','?')}, step {ck.get('step','?')})")
    model = UNet(in_channels=z_context, out_channels=out_channels,
                 depth=4, initial_features=16).to(device)
    model.load_state_dict(ck["model"])
    model.eval()
    if args.channels_last:
        model = model.to(memory_format=torch.channels_last)

    # 5. Launch Inference
    dataset = SlabDataset(em_vol, slab_tasks, tile_size=TILE_SIZE, margin=MARGIN,
                          z_context=z_context, z_min=EM_MIN_Z, z_max=EM_MAX_Z,
                          decimate=EM_DECIMATE)
    loader = torch.utils.data.DataLoader(
        dataset, batch_size=(args.batch_size or cfg['model']['inference_batch_size']),
        num_workers=args.num_workers, 
        pin_memory=True, multiprocessing_context='spawn', prefetch_factor=args.prefetch_factor
    )

    n_wt = int(args.write_threads) or WRITE_THREADS
    if n_wt == 1:
        print("[write] 1 write thread: no two tiles can read-modify-write a shared "
              "chunk at the same time", flush=True)
    write_executor = concurrent.futures.ThreadPoolExecutor(max_workers=n_wt)
    write_futures = []

    with torch.inference_mode(), autocast('cuda'):
        for i, (tiles, out_coords) in tqdm(enumerate(loader), total=len(loader), desc=f"Inference for Z={z_start_abs} to {z_end_abs}"):
            tiles = tiles.to(device, non_blocking=True)
            if args.channels_last:
                tiles = tiles.contiguous(memory_format=torch.channels_last)
            out = model(tiles)
            probs = (torch.sigmoid(out[:, 0, MARGIN:-MARGIN, MARGIN:-MARGIN]) * 255).to(torch.uint8).cpu().numpy()

            for j in range(probs.shape[0]):
                tx_o, ty_o, tz_o = out_coords[j][0].item(), out_coords[j][1].item(), out_coords[j][2].item()
                if args.no_write:
                    continue
                fut = write_executor.submit(write_to_zarr, out_vol, probs[j].copy(), tx_o, ty_o, tz_o)
                fut.add_done_callback(make_write_callback(tz_o))
                write_futures.append(fut)
                
                if len(write_futures) >= MAX_PENDING_WRITES:
                    # Backpressure. If this ever blocks for long the writes, not the GPU,
                    # are the bottleneck -- and the progress bar would show it as a stall
                    # with no explanation, so say so explicitly.
                    t_bp = time.time()
                    done, write_futures = concurrent.futures.wait(
                        write_futures, return_when=concurrent.futures.FIRST_COMPLETED,
                        timeout=DRAIN_REPORT_S)
                    write_futures = list(write_futures)
                    while not done:
                        n_if, desc = _inflight_report()
                        print(f"[write] backpressure {time.time() - t_bp:.0f}s: "
                              f"{len(write_futures)} queued, {n_if} in flight | {desc}",
                              flush=True)
                        done, write_futures = concurrent.futures.wait(
                            write_futures, return_when=concurrent.futures.FIRST_COMPLETED,
                            timeout=DRAIN_REPORT_S)
                        write_futures = list(write_futures)

    # Drain the write queue with progress. shutdown(wait=True) blocks silently, which is
    # exactly the state the local runs got stuck in -- inference at 100%, nothing printed,
    # no way to tell whether it was progressing. Report until the queue is empty, naming
    # the tiles still in flight and whether the count is actually falling. Interrupting
    # HERE is what risks a truncated chunk, so it is worth being able to see the end.
    t_drain = time.time()
    n_start = len(write_futures)
    print(f"[write] draining {n_start} queued writes...", flush=True)
    last_n = None
    while write_futures:
        done, pend = concurrent.futures.wait(
            write_futures, return_when=concurrent.futures.ALL_COMPLETED,
            timeout=DRAIN_REPORT_S)
        write_futures = list(pend)
        if write_futures:
            n_if, desc = _inflight_report()
            stalled = "" if last_n is None or len(write_futures) < last_n else "  NO PROGRESS"
            print(f"[write] drain {time.time() - t_drain:.0f}s: "
                  f"{len(write_futures)}/{n_start} queued, {n_if} in flight{stalled} | {desc}",
                  flush=True)
            last_n = len(write_futures)
    write_executor.shutdown(wait=True)
    st = _write_stats
    print(f"[write] drained in {time.time() - t_drain:.1f}s | {st['n']} writes, "
          f"mean {st['total_s'] / max(st['n'], 1) * 1000:.0f}ms, max {st['max_s']:.1f}s, "
          f"{st['slow']} slow, {st['failed']} failed", flush=True)