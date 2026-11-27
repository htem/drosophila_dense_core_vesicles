"""
generate_per_soma_instance_seg_v2.py
--------------------
V2 of the per-soma Dense Core Vesicle (DCV) instance-segmentation pipeline. Runs as a
SLURM array job. Differs from v1 in HOW the soma mask is used, to stop the lacy proofread
cytoplasm mask from deforming DCVs:

  * SOLIDIFY the cytoplasm mask: morphological close + hole-fill on the neuron mask, then
    punch out the nucleus via the nucleus segmentation (repairs supervoxel-coverage gaps
    while preserving the nucleus exactly).
  * DETECT on the FULL bbox: the 2D watershed runs on the UNMASKED DCV prediction, so DCV
    morphology is never carved by the mask (v1 clipped ~80% of DCVs on lacy masks).
  * OWNERSHIP BY CENTROID: keep an instance iff its per-slice centroid falls inside the
    solidified cytoplasm mask; drop the rest (neighbouring neurons' DCVs). Vectorised
    (bincount centroids + O(N) keep-LUT) and threaded across z-slices.

Safety / isolation:
  * Reuses the existing bbox_v3.json (never regenerates or overwrites it).
"""
import argparse
import os
import sys
import yaml
import json
import numpy as np
import pandas as pd
import zarr
import cloudvolume
from tqdm import tqdm
from scipy import ndimage
from skimage.measure import regionprops_table
from skimage.morphology import disk
from joblib import Parallel, delayed
import traceback
import tensorstore as ts
from meshparty import trimesh_io
import time
from numcodecs import Blosc
import gc
from datetime import datetime, timezone

# Utils
from utils import (
    get_df_batch, 
    pad_to_shape_3d, 
    segment_dcvs_watershed_par, 
    generate_soma_bbox_v3, # Old method for bbox_v2 files
    generate_soma_bbox_v4,
    get_mesh,
    get_nuc_mesh,
    merge_tiny_oversegmentations_to_soma,
    open_tensorstore_vol,
    segment_dcvs_watershed_to_zarr
)


def load_config():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, default="configs/fafb.yaml", help="Path to YAML config")
    parser.add_argument("--table_batch_size", type=int, default=1000, help="Neurons per task")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing results")
    parser.add_argument("--overwrite_before", type=str, default=None, help="Overwrite if modification time is before this date (YYYY-MM-DD)")
    parser.add_argument("--verbose", action="store_true", help="Print verbose output")
    parser.add_argument("--skip_oom", action="store_true", help="Skip somas that are too large")
    parser.add_argument("--skip_old_rootids", action="store_true", help="Skip somas that have older root ids")
    parser.add_argument("--debug-masks", dest="debug_masks", action="store_true",
                        help="Also compute+write soma_mask_64nm_raw (lacy pre-solidify mask) for inspection")
    args = parser.parse_args()
    
    with open(args.config, "r") as f:
        cfg = yaml.safe_load(f)
    return cfg, args

def print_verbose(soma_id, msg, verbose=False):
    if verbose:
        print(f"[SOMA ID {soma_id}] {msg}")


def solidify_soma_mask(mask, close_radius=4):
    """Repair the lacy per-soma cytoplasm mask, per z-slice.

    The proofread supervoxels cover the soma cytoplasm sparsely, so the mask is
    riddled with thin cracks (open to the boundary) and enclosed holes that carve
    DCV predictions. A morphological CLOSING (dilate->erode) bridges the cracks and
    a hole-fill closes enclosed gaps, turning the lace into a solid cytoplasm region.

    NOTE: run this on the NEURON mask (nucleus still included) and subtract the
    nucleus AFTERWARDS via the nucleus segmentation — that preserves the nucleus
    exactly instead of guessing it from the largest hole.

    mask: (X, Y, Z) uint8/bool at 64nm. Returns uint8, same shape.
    """
    selem = disk(close_radius)
    out = np.zeros_like(mask, dtype=np.uint8)
    for z in range(mask.shape[2]):
        m2d = mask[:, :, z].astype(bool)
        if not m2d.any():
            continue
        s = ndimage.binary_closing(m2d, structure=selem)   # bridge lace / cracks
        s = ndimage.binary_fill_holes(s)                    # fill enclosed gaps
        out[:, :, z] = s.astype(np.uint8)
    return out

def main():
    cfg, args = load_config()
    
    # Paths & Resolution
    batch_size = args.table_batch_size
    overwrite = args.overwrite
    
    # Process overwrite_before if provided
    overwrite_before_ts = None
    if args.overwrite_before:
        try:
            # Assume local time for the date string
            dt = pd.to_datetime(args.overwrite_before)
            overwrite_before_ts = dt.timestamp()
            print(f"Overwriting data modified before: {dt} (TS: {overwrite_before_ts})")
        except ValueError:
            print(f"Error: Could not parse --overwrite_before datetime. Got: {args.overwrite_before}")
            sys.exit(1)
    
    # Volume resolutions
    dcv_res = tuple(cfg["global_dcvs"]["mip"])
    seg_res = tuple(cfg["segmentation"]["mip"]) 
    
    # Processing resolution. Resolution data will be saved
    process_res = cfg["process_res_mip"]

    # Model threshold of instance segmentation
    probability_threshold = cfg["model"]["probability_threshold"]

    # Memory Guard: ROIs larger than this (~2.0 GVoxels) will be skipped to prevent OOM
    MAX_VOXELS = 2_000_000_000

    ctx = ts.Context({'cache_pool': {'total_bytes_limit': 512_000_000}, 'data_copy_concurrency': {'limit': 16}})

    # DCV global volume
    dcv_global_zarr = ts.open({
        'driver': 'zarr',
        'kvstore': {'driver': 'file', 'path': cfg["global_dcvs"]["path"]},
    }, context=ctx).result()

    # Use positional arguments for downsample (no keywords like factors= or method=)
    dcv_global_zarr_2x = ts.downsample(dcv_global_zarr, [2, 2, 1], 'mean')
    
    # Segmentation volume for soma mask generation
    seg_vol = open_tensorstore_vol(
        path=cfg["segmentation"]["path"], 
        mip=cfg["segmentation"]["mip"], 
        ctx=ctx) 

    # Nucleus segmentation volume
    nuc_vol = open_tensorstore_vol(
        path=cfg["nucleus_segmentation"]["path"], 
        mip=cfg["nucleus_segmentation"]["mip"], 
        ctx=ctx)

    # Meshparty to download meshes
    mm_seg = trimesh_io.MeshMeta(
        cv_path = cfg["segmentation"]["path"],
        disk_cache_path = cfg["meshes"]["path"],
        map_gs_to_https=True)

    if cfg["segmentation"]["use_caveclient"]:
        import caveclient
        client = caveclient.CAVEclient(datastack_name=cfg["cave"]["datastack_name"])
    
    # Metadata and Output Dirs
    soma_metadata_dir = cfg["paths"]["soma_metadata_dir"]
    os.makedirs(soma_metadata_dir, exist_ok=True)

    # Nucleus Table (Spatial sorting for cache efficiency)
    somas_df = pd.read_parquet(cfg["soma_table_path"])
    # (v2) full table — the SLURM array batching below selects this task's chunk.
    # To debug a single soma, uncomment and set the id:
    # somas_df = somas_df[somas_df['nucleus_id'] == 73043100120907821]

    # Keep compression level to 3
    compressor = Blosc(cname="zstd", clevel=3, shuffle=Blosc.BITSHUFFLE)
    
    # SLURM Array Filtering
    batch_idx = int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if batch_idx != -1:
        print(f"BATCH {batch_idx}/{len(somas_df)//batch_size}")
        somas_df = get_df_batch(somas_df, batch_size=batch_size, batch_index=batch_idx)
        print(f"({batch_idx*batch_size} - {batch_idx*batch_size+len(somas_df)})\n")
        
    for _, row in tqdm(somas_df.iterrows(), total=len(somas_df), desc="Generating Instance Seg"):
        soma_id = row[cfg['soma_table_nucleusid_colname']]
        soma_root_id = row[cfg['soma_table_rootid_colname']]
        nucleus_xyz_nm = np.array(row[cfg['soma_table_nucleusposition_colname']])

        if args.skip_old_rootids and cfg["segmentation"]["use_caveclient"]:
            if 'is_latest' in row.keys():
                if not row['is_latest']:
                    continue
            else:
                print_verbose(soma_id, "Skipping. is_latest column not in table.", args.verbose)
        
        soma_meta_dir = os.path.join(soma_metadata_dir, f"soma_{soma_id}")
        os.makedirs(soma_meta_dir, exist_ok=True)

        # bbox json
        soma_bbox_json_path = os.path.join(soma_meta_dir, cfg["paths"]["bbox_file_name"])

        # per-soma zarr path (v2 -> masks_v4.zarr; production masks_v3.zarr untouched)
        soma_zarr_path = os.path.join(soma_meta_dir, cfg["paths"]["mask_zarr_name"])

        # Check if bbox json exists. If it does, check if it is old. 
        should_overwrite = overwrite
        
        # If we need to overwrite, skip all this. Else final check to see if we need to overwrite
        if not should_overwrite:
            if os.path.exists(soma_bbox_json_path):
                
                if not should_overwrite and overwrite_before_ts: # If "before" is provided
                    mtime = os.path.getmtime(soma_bbox_json_path)
                    mtime_dt = datetime.fromtimestamp(mtime)
                    # print_verbose(soma_id, f"Checking existing data. mtime is: {mtime_dt} (TS: {mtime})", args.verbose)
                    
                    if mtime < overwrite_before_ts:
                        should_overwrite = True
                        print_verbose(soma_id, f"Existing data is old. Overwriting.", args.verbose)

                if not should_overwrite and os.path.exists(soma_zarr_path):
                    try:
                        g_check = zarr.open_group(soma_zarr_path, mode="r")
                        # Skip ONLY if the run fully completed (atomic flag set at the very end).
                        # Dataset presence alone is not trusted: a task killed mid-write can leave
                        # a partial instance_seg_v1_16nm that would otherwise be silently skipped.
                        if (g_check.attrs.get("complete", False)
                                and "soma_mask_64nm" in g_check
                                and "instance_seg_v1_16nm" in g_check):
                            continue
                    except (zarr.errors.GroupNotFoundError, zarr.errors.PathNotFoundError):
                        raise FileNotFoundError(f"Zarr path is corrupted: {soma_zarr_path}")
        
        try:
            if os.path.exists(soma_bbox_json_path):
                with open(soma_bbox_json_path, "r") as f:
                    bbox_data = json.load(f)
                bbox_min_nm = np.array([bbox_data["x_min"], bbox_data["y_min"], bbox_data["z_min"]])
                bbox_max_nm = np.array([bbox_data["x_max"], bbox_data["y_max"], bbox_data["z_max"]])
                # print_verbose(soma_id, f"Using existing bounding box for soma {soma_id}", args.verbose)
            else:

                print_verbose(soma_id, f"Generating bounding box for soma {soma_id} with center {nucleus_xyz_nm}", args.verbose)

                neuron_mesh = get_mesh(soma_id, mm=mm_seg, latest_root_id=soma_root_id)
                if neuron_mesh == None: # Skip if the mesh file doesnt exist
                    print(f"Skipping {soma_id}. No mesh data available.")
                    continue

                # Get nucleus mesh
                nucleus_mesh_path = cfg["meshes"]["nucleus_meshes_path"]
                nuc_mesh = get_nuc_mesh(soma_id, nucleus_mesh_path)
                if nuc_mesh == None: # Skip if the mesh file doesnt exist
                    print(f"Skipping {soma_id}. No nucleus mesh data available.")
                    continue
                
                # Generate soma bounding box
                bbox_min_nm, bbox_max_nm = generate_soma_bbox_v4(neuron_mesh, nuc_mesh, nucleus_xyz_nm)

                # Save min and max bounding max to json
                bbox_data = {
                    "soma_id": str(soma_id),
                    "flatseg_id": None, # deprecated when reading proofread segmentation volume
                    "proofreadseg_id": str(soma_root_id),
                    "x_min": int(bbox_min_nm[0]), "x_max": int(bbox_max_nm[0]),
                    "y_min": int(bbox_min_nm[1]), "y_max": int(bbox_max_nm[1]),
                    "z_min": int(bbox_min_nm[2]), "z_max": int(bbox_max_nm[2]),
                    "timestamp": datetime.now().isoformat()
                }

                os.makedirs(os.path.dirname(soma_bbox_json_path), exist_ok=True)
                with open(soma_bbox_json_path, "w") as f:
                    json.dump(bbox_data, f, indent=2)

            # continue # TODO: Temporarily skipping soma bbox generation after we validate bbox_v2. We will use it in the future.

            # Manually apply padding for safety
            padding_nm = cfg["nm_padding"]
            bbox_min_nm = bbox_min_nm - padding_nm
            bbox_max_nm = bbox_max_nm + padding_nm

            # OOM safety
            # Calculate target 16nm voxel volume before downloading a single byte
            width = (bbox_max_nm[0] - bbox_min_nm[0]) // process_res[0]
            height = (bbox_max_nm[1] - bbox_min_nm[1]) // process_res[1]
            depth = (bbox_max_nm[2] - bbox_min_nm[2]) // process_res[2]
            total_voxels = width * height * depth

            if args.skip_oom and total_voxels > MAX_VOXELS:
                print(f"[SKIP] Soma {soma_id} is GIGANTIC ({total_voxels/1e9:.2f} GVoxels). Skipping to avoid OOM.")
                continue

            print_verbose(soma_id, f"Soma bounding box: {bbox_min_nm} - {bbox_max_nm}", args.verbose)
            
            # Download Soma Mask at segmentation resolution
            xmin, ymin, zmin = (bbox_min_nm // seg_res).astype(int)
            xmax, ymax, zmax = (bbox_max_nm // seg_res).astype(int)
            
            st_mask = time.time()
            # Download neuron mask
            print_verbose(soma_id, "Downloading neuron and nucleus masks", args.verbose)
            soma_cutout = np.array(seg_vol[xmin:xmax, ymin:ymax, zmin:zmax].read().result()).squeeze()

            # Neuron mask (Cell body)
            if cfg['segmentation']['use_caveclient']:
                st_cc = time.time()
                print_verbose(soma_id, "Using CaveClient for soma masking", args.verbose)
                # Create bounds for 16nm data (expected for caveclient)
                xmin_cc, ymin_cc, zmin_cc = (bbox_min_nm // cfg["cave"]["annot_mip"]).astype(int)
                xmax_cc, ymax_cc, zmax_cc = (bbox_max_nm // cfg["cave"]["annot_mip"]).astype(int)
                bounds = np.array([[xmin_cc, xmax_cc], [ymin_cc, ymax_cc], [zmin_cc, zmax_cc]])

                # Get supervoxels for the soma root_id
                supervoxels = client.chunkedgraph.get_leaves(soma_root_id, bounds=bounds).astype(np.uint64)

                # Supervoxels need to be converted to uint64. Supervoxel cutout is already in uint64
                soma_mask = np.isin(soma_cutout, supervoxels).astype(np.uint8)

                # unique_svs, inverse = np.unique(soma_cutout, return_inverse=True)
                # current_roots = client.chunkedgraph.get_roots(unique_svs) 
                # soma_mask = (current_roots == soma_root_id)[inverse].reshape(soma_cutout.shape).astype(np.uint8)

                print_verbose(soma_id, f"CaveClient masking took {time.time() - st_cc:.2f}s", args.verbose)

            else:
                # Merge oversegmentations (expensive) but doable with flat segmentations
                soma_cutout = merge_tiny_oversegmentations_to_soma(soma_cutout, root_id=soma_root_id, size_threshold=1000)
                soma_mask = np.array(soma_cutout == soma_root_id).astype(np.uint8)

            # Nucleus cutout (used to punch out the nucleus after solidifying)
            nuc_cutout = np.array(nuc_vol[xmin:xmax, ymin:ymax, zmin:zmax].read().result()).squeeze()

            # RAW cytoplasm mask (previous behavior) — nucleus subtracted from the lacy
            # supervoxel mask. Only for before/after inspection; skipped unless --debug-masks.
            soma_mask_raw = None
            if args.debug_masks:
                soma_mask_raw = soma_mask.copy()
                soma_mask_raw[nuc_cutout == soma_id] = 0

            # SOLIDIFIED cytoplasm mask: close+fill the neuron mask (nucleus still in), THEN
            # punch out the nucleus via the nucleus segmentation. This repairs the cytoplasm
            # gaps that were carving DCVs while preserving the nucleus exactly.
            soma_mask = solidify_soma_mask(soma_mask, close_radius=4)
            soma_mask[nuc_cutout == soma_id] = 0
            print_verbose(soma_id, f"Mask processing took {time.time() - st_mask:.2f}s", args.verbose)

            if np.sum(soma_mask) == 0:
                print(f"Warning: Root ID {soma_root_id} not found in valid radius for Soma {soma_id}")
                continue

            g = zarr.open_group(soma_zarr_path, mode="w")
            _mask_writes = [("soma_mask_64nm", soma_mask)]
            if soma_mask_raw is not None:   # only when --debug-masks
                _mask_writes.append(("soma_mask_64nm_raw", soma_mask_raw))
            for _name, _arr in _mask_writes:
                g.require_dataset(
                    name=_name,
                    shape=_arr.shape,
                    chunks=tuple(min(256, s) for s in _arr.shape),
                    dtype="uint8",
                    compressor=compressor,
                    overwrite=True,
                )[:] = _arr

            # Pull DCV Predictions (Global Zarr)
            xmin_em, xmax_em = int(bbox_min_nm[0]//dcv_res[0]), int(bbox_max_nm[0]//dcv_res[0])
            ymin_em, ymax_em = int(bbox_min_nm[1]//dcv_res[1]), int(bbox_max_nm[1]//dcv_res[1])
            zmin_em, zmax_em = int(bbox_min_nm[2]//dcv_res[2]), int(bbox_max_nm[2]//dcv_res[2])
            
            st_dcv = time.time()
            print_verbose(soma_id, "Downloading DCV predictions (Strided 16nm)", args.verbose)
            dcv_pred = dcv_global_zarr[xmin_em:xmax_em:2, ymin_em:ymax_em:2, zmin_em:zmax_em].read().result()
            print_verbose(soma_id, f"Download Size: {dcv_pred.shape} took {time.time() - st_dcv:.2f}s", args.verbose)

            st_align = time.time()
            #  Resample to Processing Resolution (16nm XY)
            scale_xy = seg_res[0] // process_res[0]

            # Carve mask = solidified cytoplasm DILATED by > max DCV radius, computed cheaply
            # at 64nm then upsampled. The solidified mask has no internal lace, and dilating it
            # by a margin larger than a DCV radius (area<=400px -> r~11px@16nm = 181nm;
            # disk(4)@64nm = 256nm) guarantees every DCV whose centroid is inside the cytoplasm
            # keeps FULL morphology — only neighbour DCVs well outside the cytoplasm are trimmed
            # before the watershed. Ownership below still uses the UNDILATED soma_mask.
            CARVE_DILATE_64 = 4
            selem_carve = disk(CARVE_DILATE_64)
            carve_mask = np.zeros_like(soma_mask, dtype=np.uint8)
            for z in range(soma_mask.shape[2]):
                m2d = soma_mask[:, :, z].astype(bool)
                if m2d.any():
                    carve_mask[:, :, z] = ndimage.binary_dilation(m2d, structure=selem_carve)

            soma_mask = np.repeat(np.repeat(soma_mask, scale_xy, axis=0), scale_xy, axis=1)
            carve_mask = np.repeat(np.repeat(carve_mask, scale_xy, axis=0), scale_xy, axis=1)

            # Align shapes by cropping (Zero-copy views)
            target_shape = tuple(np.minimum(dcv_pred.shape, soma_mask.shape))
            dcv_pred = dcv_pred[:target_shape[0], :target_shape[1], :target_shape[2]]
            soma_mask = soma_mask[:target_shape[0], :target_shape[1], :target_shape[2]]
            carve_mask = carve_mask[:target_shape[0], :target_shape[1], :target_shape[2]]
            
            # --- SPEED: carve the prediction to the DILATED cytoplasm SHAPE before watershed ---
            # NOT the lacy-mask carve that deformed DCVs: the mask is solidified (no internal
            # lace) and dilated by > a DCV radius, so DCVs whose centroid is inside keep FULL
            # morphology. This drops the ~83% of neighbour-neuron DCVs interleaved through the
            # bbox *before* the watershed instead of after, shrinking BOTH watershed and
            # ownership. Ownership below uses the UNDILATED soma_mask, so results are unchanged.
            fg_before = int((dcv_pred >= (probability_threshold * 255 if dcv_pred.dtype == np.uint8
                                          else probability_threshold)).sum())
            dcv_pred[carve_mask == 0] = 0
            fg_after = int((dcv_pred >= (probability_threshold * 255 if dcv_pred.dtype == np.uint8
                                         else probability_threshold)).sum())
            pct = 100.0 * fg_after / max(fg_before, 1)
            print_verbose(soma_id, f"Dilated-mask carve: DCV fg px {fg_before} -> {fg_after} "
                          f"({pct:.1f}% kept)", args.verbose)
            del carve_mask
            print_verbose(soma_id, f"Alignment took {time.time() - st_align:.4f}s", args.verbose)
        
            # Instance Segmentation (Batch-Stream directly to Zarr)
            print_verbose(soma_id, "Running Watershed (Direct-to-Zarr)", args.verbose)
            
            # Initialize Zarr dataset for segmentation
            ds_seg = g.create_dataset(
                name="instance_seg_v1_16nm",
                shape=target_shape,
                chunks=(512, 512, 1),
                dtype=np.uint32,
                compressor=compressor,
                overwrite=True
            )
            
            st_ws = time.time()
            # This function runs batches of 32 slices and writes directly to ds_seg
            global_label_counter = segment_dcvs_watershed_to_zarr(
                dcv_pred, 
                zarr_ds=ds_seg, 
                threshold_value=probability_threshold,
                n_jobs=8,
                batch_size=32
            )
            print_verbose(soma_id, f"Watershed segmentation took {time.time() - st_ws:.2f}s", args.verbose)

            # --- OWNERSHIP FILTER (centroid-in-cytoplasm), vectorised + threaded ---
            # The watershed ran on the FULL bbox, so instance_seg also contains DCVs from
            # neighbouring neurons. Keep an instance iff its 2D centroid lands inside THIS
            # neuron's solidified cytoplasm mask; zero the rest. Labels are per-z-slice (2D
            # watershed w/ global counter), so this is a per-slice centroid test. Each z is
            # its own zarr chunk -> slices are independent and safe to process in parallel.
            # `soma_mask` here = filled cytoplasm mask, upsampled to 16nm, cropped to target_shape.
            st_own = time.time()
            own16 = soma_mask                      # 16nm ownership map (same grid as instance_seg)
            Xt, Yt, Zt = target_shape
            _rows = np.repeat(np.arange(Xt, dtype=np.float64), Yt)   # per-pixel row idx (shared, read-only)
            _cols = np.tile(np.arange(Yt, dtype=np.float64), Xt)     # per-pixel col idx

            def _filter_z(z):
                s = ds_seg[:, :, z]
                maxid = int(s.max())
                if maxid == 0:
                    return (0, 0)
                idx = s.ravel()
                counts = np.bincount(idx, minlength=maxid + 1).astype(np.float64)
                sum_r = np.bincount(idx, weights=_rows, minlength=maxid + 1)   # vectorised centroids
                sum_c = np.bincount(idx, weights=_cols, minlength=maxid + 1)
                valid = counts > 0; valid[0] = False
                ids = np.nonzero(valid)[0]
                cr = np.clip(np.round(sum_r[ids] / counts[ids]).astype(int), 0, Xt - 1)
                cc = np.clip(np.round(sum_c[ids] / counts[ids]).astype(int), 0, Yt - 1)
                inside = own16[cr, cc, z] > 0
                keep_lut = np.zeros(maxid + 1, dtype=bool)   # O(N) relabel instead of np.isin
                keep_lut[ids[inside]] = True
                ds_seg[:, :, z] = np.where(keep_lut[s], s, 0)
                return (int(inside.sum()), int((~inside).sum()))

            # Only visit slices that actually carry a prediction: labels can exist ONLY where
            # dcv_pred >= threshold, so all other z are guaranteed empty in ds_seg. This avoids
            # reading (and re-writing) hundreds of blank slices back out of the zarr.
            # NOTE: per-slice threaded reads outperform batched block reads here — tensorstore's
            # async per-chunk concurrency beats serially decompressing one large block.
            thr_raw = probability_threshold * 255 if dcv_pred.dtype == np.uint8 else probability_threshold
            active_z = np.nonzero(dcv_pred.max(axis=(0, 1)) >= thr_raw)[0]
            print_verbose(soma_id, f"Ownership over {len(active_z)}/{Zt} active z-slices", args.verbose)

            results = Parallel(n_jobs=8, backend="threading")(
                delayed(_filter_z)(int(z)) for z in active_z)
            kept_total = sum(r[0] for r in results)
            removed_total = sum(r[1] for r in results)
            print_verbose(soma_id, f"Ownership filter: kept {kept_total}, removed {removed_total} "
                          f"(neighbour) instances in {time.time() - st_own:.1f}s", args.verbose)

            # ATOMIC COMPLETION MARKER: set only after every step (mask + watershed + ownership)
            # has finished. The resume check requires this flag, so a task killed mid-write (e.g.
            # at the wall clock) leaves an unflagged zarr that is reprocessed rather than trusted.
            g.attrs["complete"] = True

            del soma_mask, dcv_pred, soma_cutout, nuc_cutout
            gc.collect()

        except Exception as e:
            print(f"Error on Soma {soma_id}: {str(e)}")
            traceback.print_exc()

if __name__ == "__main__":
    main()
