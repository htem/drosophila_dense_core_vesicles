import cloudvolume
import numpy as np
import matplotlib.pyplot as plt
import zarr
import os
from caveclient import CAVEclient
import h5py
import pandas as pd
from scipy import ndimage
from skimage.measure import label as sk_label, regionprops
from tqdm import tqdm
from scipy.ndimage import zoom
from skimage.morphology import convex_hull_image, convex_hull_object
from joblib import Parallel, delayed
import time
import torch
import trimesh
from meshparty import trimesh_io
from concurrent.futures import ThreadPoolExecutor
from scipy import ndimage as ndi
from skimage.segmentation import watershed
from skimage.feature import peak_local_max
from skimage.morphology import remove_small_objects
from skimage.filters import gaussian
from skimage.morphology import disk
import ast
from skimage.morphology import ball, dilation
from scipy.ndimage import binary_dilation, binary_erosion
from scipy.signal import savgol_filter 
import tensorstore as ts
from joblib import Parallel, delayed
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


def open_tensorstore_vol(path, mip, ctx, driver=None, coord_offset=None):
    """
    Shared utility for opening EM volumes from GCS, S3, or Local.
    Handles MIP/Resolution targeting and kvstore driver selection.

    coord_offset: optional (x, y, z) added to the volume's domain, so a mirror whose
                  voxel_offset differs from the source presents the source's coordinates.
    """
    clean_path = path.replace('precomputed://', '').replace('gs://', '').replace('https://', '')
    kvstore_driver = 'gcs' if 'gs://' in path else 'http' if 'http' in path else 'file'

    if kvstore_driver == 'gcs':
        spec = {
            'kvstore': {
                'driver': kvstore_driver,
                'bucket': clean_path.split('/')[0],
                'path': '/'.join(clean_path.split('/')[1:])
            }
        }
    elif kvstore_driver == 'http':
        spec = {
            'kvstore': {
                'driver': kvstore_driver,
                'base_url': "https://" + clean_path
            }
        }
    else: 
        spec = {'kvstore': {'driver': 'file', 'path': clean_path}}
    
    if driver:
        spec['driver'] = driver
    elif 'precomputed' in path:
        spec['driver'] = 'neuroglancer_precomputed'
    else:
        spec['driver'] = 'zarr'
        
    # Scale selection is a neuroglancer_precomputed concept. This used to be skipped for
    # local (file) kvstores, which silently returned the FIRST scale in `info` rather than
    # the requested mip -- asking a local copy for its 512 nm scale handed back the 8 nm one.
    if mip and spec['driver'] == 'neuroglancer_precomputed':
        spec['scale_metadata'] = {'resolution': mip}

    store = ts.open(spec, context=ctx).result()

    # Optional origin shift, for a mirror stored with a different voxel_offset than the
    # source it copies. Translating the domain makes the local volume present the SAME
    # global coordinates as the remote one, so callers (and any output written in those
    # coordinates) need no changes. Offsets are per-scale: FAFB v14 is [8192, 0, 4] at
    # 8 nm and [128, 0, 0] at 512 nm.
    if coord_offset and any(coord_offset):
        store = store[ts.d[0, 1, 2].translate_by[list(coord_offset)]]

    return store


def create_bounds(coordinates, xysize=None, xsize=None, ysize=None, zsize=None):
    """ Create a bounding box given 8nm coordinate """
    x = coordinates[0]
    y = coordinates[1]
    z = coordinates[2]

    if xysize: # If not equal to None
        xysize = xysize // 2
        xsize = xysize
        ysize = xysize
    else:
        xsize = xsize // 2
        ysize = ysize // 2

    zsize = zsize // 2
    xslice = slice(x-xsize, x+xsize)
    yslice = slice(y-ysize, y+ysize)
    zslice = slice(z-zsize, z+zsize)

    return xslice, yslice, zslice


def estimate_soma_extent(mask, center, axis, threshold_ratio=0.05):
    # Project along two axes to get mass along one axis
    axes = [0, 1, 2]
    axes.remove(axis)
    proj = np.sum(mask, axis=tuple(axes))

    # Normalize and find bounds
    max_val = np.max(proj)
    threshold = threshold_ratio * max_val

    left = center[axis]
    while left > 0 and proj[left] > threshold:
        left -= 1
    right = center[axis]
    while right < proj.shape[0] and proj[right] > threshold:
        right += 1

    #Ensure even width
    if (right - left) % 2 != 0:
        left += 1  # or right -= 1

    return left, right


def estimate_extent_from_vertices_centered(vertices, axis, center_coord, threshold_ratio=0.05, bin_size=100):
    """
    Estimate the extent of a soma along a given axis, centered around a known soma center

    Parameters:
        vertices (numpy arr): (N, 3) array of xyz coordinates (in nm).
        axis (int): 0=x, 1=y, 2=z
        center_coord (float): The soma coordinate along the given axis (in nm).
        threshold_ratio (float): Fraction of the peak histogram count to define bounds.
        bin_size (int): Size of bins in nm.
    """
    coord = vertices[:, axis]

    # Histogram of vertex density along axis
    min_coord, max_coord = np.min(coord), np.max(coord)
    bins = np.arange(min_coord, max_coord + bin_size, bin_size)
    hist, bin_edges = np.histogram(coord, bins=bins)

    max_val = np.max(hist)
    threshold = threshold_ratio * max_val

    # Center at known soma coordinate
    center_idx = np.searchsorted(bin_edges, center_coord) - 1
    center_idx = np.clip(center_idx, 0, len(hist) - 1)

    left = center_idx
    while left > 0 and hist[left] > threshold:
        left -= 1

    right = center_idx
    while right < len(hist) - 1 and hist[right] > threshold:
        right += 1

    min_bound = bin_edges[left]
    max_bound = bin_edges[right + 1]

    return min_bound, max_bound

def apply_hull_to_slice(slice_data):
    if np.any(slice_data):
        return convex_hull_image(slice_data) #return convex_hull_object(slice_data, connectivity=2)
    return slice_data 

def remove_over_segmented_blobs_v2(vol, root_id):
    """ Remove over segmented blobs using convex hull """

    modified_vol = vol.copy() # volume to modify
    component_mask = vol == root_id
    
    slices = [component_mask[:, :, i] for i in range(vol.shape[-1])]

    st = time.time()
    with ThreadPoolExecutor() as executor:
        hulled_slices = list(executor.map(apply_hull_to_slice, slices))
    component_mask = np.stack(hulled_slices, axis=-1)
    print('Applied convex hull', time.time() - st)

    # --- FULLY OPTIMIZED FILTERING BASED ON OVERLAP RATIO ---
    print('Starting fully optimized filtering...') # Updated print message
    st_filter = time.time() # Use a different timer variable
    
    # Flatten the volumes once
    flat_mod_vol = modified_vol.ravel()
    flat_component_mask = component_mask.ravel()
    
    # Get global segment counts for all IDs in the entire volume
    all_ids_in_vol, total_counts_in_vol = np.unique(flat_mod_vol, return_counts=True)

    total_counts_map = dict(zip(all_ids_in_vol, total_counts_in_vol)) 
    
    # Get intersection counts for IDs that overlap with the hulled component mask
    ids_in_intersecting_area = flat_mod_vol[flat_component_mask]
    
    # Handle case where the intersecting area might be empty
    if ids_in_intersecting_area.size == 0:
        intersection_counts_map = {}
    else:
        intersecting_ids, intersection_counts = np.unique(ids_in_intersecting_area, return_counts=True)
        intersection_counts_map = dict(zip(intersecting_ids, intersection_counts))
    
    # Get all unique IDs that are *not* 0 and *not* root_id
    ids_to_check = all_ids_in_vol[(all_ids_in_vol != 0) & (all_ids_in_vol != root_id)]

    # Initialize with zeros for IDs that might not be in intersection_counts_map
    total_counts_arr_for_check = np.array([total_counts_map.get(idx, 0) for idx in ids_to_check], dtype=np.uint64)
    intersection_counts_arr_for_check = np.array([intersection_counts_map.get(idx, 0) for idx in ids_to_check], dtype=np.uint64)
    
    # Handle division by zero
    valid_mask_for_ratio_calc = total_counts_arr_for_check > 0
    
    # Filter arrays using this mask
    ids_to_calculate_ratio = ids_to_check[valid_mask_for_ratio_calc]
    total_counts_for_ratio = total_counts_arr_for_check[valid_mask_for_ratio_calc]
    intersection_counts_for_ratio = intersection_counts_arr_for_check[valid_mask_for_ratio_calc]

    # Calculate overlap ratios vectorized
    overlap_ratios = intersection_counts_for_ratio / total_counts_for_ratio.astype(np.float64) # Ensure float division

    # Identify IDs to clear based on the overlap ratio threshold (0.2)
    ids_to_clear = ids_to_calculate_ratio[overlap_ratios < 0.2]
    
    # Convert list of IDs to clear into a NumPy array with the correct dtype
    ids_to_clear_np = np.array(ids_to_clear, dtype=vol.dtype) 

    # 4. Apply the clearing mask efficiently
    if ids_to_clear_np.size > 0: 
        clear_mask_boolean = np.isin(modified_vol, ids_to_clear_np)
        component_mask[clear_mask_boolean] = 0
    
    # 5. Final update: assign root_id to remaining mask
    modified_vol[component_mask] = root_id
    
    print(f'Optimized filtering complete: {time.time()-st_filter:.4f} seconds')

    return modified_vol


def sliding_window(image, window_size, stride):
    height, width = image.shape
    win_h, win_w = window_size
    patches = []
    for i in range(0, height, stride):
        imin, imax = i,i+win_h # height range
        done_after_i = False # end after i has reached height limit
        if imax > height:
            hdif = height - imin
            hneeded = win_h - hdif
            imin -= hneeded
            imax = height
            done_after_i = True
    
        for j in range(0, width, stride):
            jmin, jmax = j, j+win_w
            done_after_j = False
            if jmax > width:
                wdif = width - jmin
                wneeded = win_w - wdif
                jmin -= wneeded
                jmax = width
            patches.append([image[imin:imax, jmin:jmax], (imin,imax, jmin,jmax)])
            if done_after_j:
                break # skip if width reaches limit
                
        if done_after_i: # end after i reached limit
            break
    return patches


def sliding_window_improved(image, window_size, stride):
    height, width = image.shape
    win_h, win_w = window_size
    patches_info = []

    for i in range(0, height, stride):
        imin, imax = i, i + win_h
        # Handle cases where the patch goes beyond the image boundary
        if imax > height:
            imin = height - win_h
            imax = height
            if imin < 0: # If window_size > height, just take the whole image
                imin = 0
        
        for j in range(0, width, stride):
            jmin, jmax = j, j + win_w
            if jmax > width:
                jmin = width - win_w
                jmax = width
                if jmin < 0: # If window_size > width, just take the whole image
                    jmin = 0
            
            patches_info.append([image[imin:imax, jmin:jmax], (imin, imax, jmin, jmax)])
            
            if jmax == width and jmin == width - win_w and width > win_w: # Break for width if we've hit the edge and done the final patch
                break
        
        if imax == height and imin == height - win_h and height > win_h: # Break for height if we've hit the edge and done the final patch
            break

    return patches_info


def segment_dcvs_watershed(prediction_volume, soma_id, threshold_value, sigma_smooth=1.0, global_label_counter=0, resolution=8, min_size_nm=25):
    """ Applies watershed segmentation for each 2D slice for DCV predictions """

    # Initialize a 3D array to store the final labeled volume
    labeled_volume_3d = np.zeros_like(prediction_volume, dtype=np.uint32)

    selem_2d = disk(1) # 1 is best for 16nm dcv res

    LOCAL_BITS = 20
    SHIFT = np.uint64(LOCAL_BITS)
    SOMA_PREFIX = np.uint64(soma_id) << SHIFT

    for zidx in range(prediction_volume.shape[-1]):
        prediction_slice = prediction_volume[:,:,zidx]
        smoothed_slice = prediction_slice #gaussian(prediction_slice, sigma=sigma_smooth)
    
        # Create a binary mask of potential DCV regions
        binary_mask = smoothed_slice > threshold_value

        if not binary_mask.any():
            continue

        binary_mask = ndi.binary_opening(binary_mask, structure=selem_2d)
        if not binary_mask.any():
            continue

        xs, ys = np.where(binary_mask)
        y0, y1 = ys.min(), ys.max() + 1
        x0, x1 = xs.min(), xs.max() + 1

        pad = 8  # pixels, tune (small number, just to avoid boundary effects)
        y0p = max(y0 - pad, 0); y1p = min(y1 + pad, binary_mask.shape[1])
        x0p = max(x0 - pad, 0); x1p = min(x1 + pad, binary_mask.shape[0])

        roi_mask = binary_mask[x0p:x1p, y0p:y1p]
        roi_dist = ndi.distance_transform_edt(roi_mask).astype(np.float32, copy=False)

        peaks = peak_local_max(
            roi_dist,
            labels=roi_mask,
            min_distance=2,         # tune
            exclude_border=False,
        )

        if peaks.size == 0:
            roi_markers = sk_label(roi_mask).astype(np.int32, copy=False)
        else:
            m = np.zeros_like(roi_mask, dtype=np.int32)
            m[peaks[:, 0], peaks[:, 1]] = 1
            roi_markers, _ = ndi.label(m)

        labels = watershed(-roi_dist, roi_markers, mask=roi_mask, connectivity=2)

        if labels.max() > 0:
            # offset to make slice IDs unique in this job
            labels = labels.astype(np.uint32, copy=False)
            labels[labels > 0] += global_label_counter

            global_label_counter = int(labels.max())
            labeled_volume_3d[x0p:x1p, y0p:y1p, zidx] = labels

        # # Compute Distance Transform
        # distance_map = ndi.distance_transform_edt(binary_mask).astype(np.float32, copy=False)
    
        # peaks = peak_local_max(
        #     distance_map,
        #     labels=binary_mask,
        #     exclude_border=False,
        # )

        # if peaks.size == 0:
        #     # fallback: one marker per connected component
        #     markers = sk_label(binary_mask)
        # else:
        #     markers = np.zeros_like(binary_mask, dtype=np.int32)
        #     markers[peaks[:, 0], peaks[:, 1]] = 1
        #     markers, _ = ndi.label(markers)
    
        # labels = watershed(-distance_map, markers, mask=binary_mask, connectivity=2)

        # if labels.max() > 0:
        #     # offset to make slice IDs unique in this job
        #     labels = labels.astype(np.uint32, copy=False)
        #     labels[labels > 0] += global_label_counter

        #     global_label_counter = int(labels.max())
        #     labeled_volume_3d[:, :, zidx] = labels
    
    return labeled_volume_3d, global_label_counter


# Watershed seeding (see _process_single_slice for the measurements behind these).
#
# IN NANOMETRES, NOT PIXELS. These were tuned at 8 nm (every WS/FINAL run in eval/results
# is instance_xy_stride=1), but the cell-level pipeline instances at 16 nm, where a
# constant in pixels silently means twice the physical distance. Measured on BANC soma GT
# -- identical annotations, same watershed, only the grid differing -- a fixed md=4 loses
# 14-31% of ground-truth objects at 16 nm, while the scale-preserving md=2 recovers
# 99.4-100.4% of the 8 nm count:
#
#   cutout            8 nm md4   16 nm md4      16 nm md2
#   bancdcvsoma000      2330      2009 (86.2%)   2329 (100.0%)
#   bancdcvsoma042      1110       819 (73.8%)   1114 (100.4%)
#
# Expressing them in nm keeps the 8 nm tuning and makes every other grid correct for free.
# A 14-31% undercount is invisible in detection metrics and lands straight in per-cell DCV
# density -- exactly the quantity the cross-dataset comparison rests on.
SEED_MIN_DISTANCE_NM = 32.0      # -> md 4 at 8 nm, md 2 at 16 nm
SEED_SMOOTH_SIGMA_NM = 8.0       # -> sigma 1 at 8 nm, sigma 0.5 at 16 nm

# Default xy grid the watershed runs on, in nm. Callers that instance at another
# resolution pass grid_nm= explicitly rather than relying on this.
GRID_NM = 8.0


def seed_params(grid_nm=None):
    """(min_distance_px, sigma_px) for an xy grid of grid_nm nanometres."""
    g = float(GRID_NM if grid_nm is None else grid_nm)
    return max(1, int(round(SEED_MIN_DISTANCE_NM / g))), SEED_SMOOTH_SIGMA_NM / g


# Back-compat: the 8 nm values. Code should call seed_params(grid_nm) instead -- these do
# NOT follow grid_nm and are kept only so older callers keep their previous behaviour.
SEED_MIN_DISTANCE, SEED_SMOOTH_SIGMA = seed_params(8.0)


def _process_single_slice(zidx, prediction_slice, threshold_value, selem_2d,
                          grid_nm=None):
    """Worker function to process a single 2D slice for watershed.

    grid_nm: xy resolution of prediction_slice, in nm. The seeding scale is defined in
    nm (SEED_MIN_DISTANCE_NM / SEED_SMOOTH_SIGMA_NM) and converted here, so instancing
    at 16 nm uses md 2 / sigma 0.5 rather than silently doubling the physical distance.
    """
    
    # Early Exit Optimization: If no pixel even touches the threshold, skip everything
    # Check against 255-scaled value if it's uint8 for maximum speed
    thresh_raw = threshold_value * 255 if prediction_slice.dtype == np.uint8 else threshold_value
    if prediction_slice.max() < thresh_raw:
        return zidx, None, 0

    # Just-in-Time conversion: only convert to float32 when we actually process the slice
    if prediction_slice.dtype == np.uint8:
        prediction_slice = prediction_slice.astype(np.float32) / 255.0

    binary_mask = prediction_slice > threshold_value

    if not binary_mask.any():
        return zidx, None, 0

    binary_mask = ndi.binary_opening(binary_mask, structure=selem_2d)
    if not binary_mask.any():
        return zidx, None, 0

    # Narrow down to ROI to speed up downstream ops
    xs, ys = np.where(binary_mask)
    y0, y1 = ys.min(), ys.max() + 1
    x0, x1 = xs.min(), xs.max() + 1

    pad = 8 
    y0p = max(y0 - pad, 0); y1p = min(y1 + pad, binary_mask.shape[1])
    x0p = max(x0 - pad, 0); x1p = min(x1 + pad, binary_mask.shape[0])

    roi_mask = binary_mask[x0p:x1p, y0p:y1p]
    roi_dist = ndi.distance_transform_edt(roi_mask).astype(np.float32, copy=False)

    # SEEDING. min_distance=2 with the raw distance transform over-seeds: a single
    # vesicle picks up several maxima and the watershed splits it. Measured against
    # ground truth, predicted-object counts ran 20-38% above the true count --
    #   cutout            deployed (md2)   md4 + sigma 1
    #   BANC soma042        1.195             0.953      (pred/GT ratio)
    #   BANC soma000        1.383             1.127
    #   FAFB dcvsoma394     1.195             1.017
    # and instance F1 rose 0.024 / 0.045 / 0.054 respectively, for under 0.01 of
    # recall. No detection metric surfaces this -- only the count ratio does, and the
    # count is what per-cell DCV density depends on.
    #
    # Smoothing is for FINDING SEEDS ONLY. The watershed below still runs on the
    # unsmoothed roi_dist, so object boundaries stay exactly as sharp as before.
    # min_distance=4 is safe at the 50 nm floor: two 6.25 px vesicles in contact have
    # centres >= 6.25 px apart, and merging only begins at ~5 px separation, which
    # needs them to overlap. md=5 scores marginally better but loses that margin.
    seed_md, seed_sigma = seed_params(grid_nm)
    roi_dist_seed = ndi.gaussian_filter(roi_dist, seed_sigma)

    peaks = peak_local_max(
        roi_dist_seed,
        labels=roi_mask,
        min_distance=seed_md,
        exclude_border=False,
    )

    if peaks.size == 0:
        roi_markers = sk_label(roi_mask).astype(np.int32, copy=False)
    else:
        m = np.zeros_like(roi_mask, dtype=np.int32)
        m[peaks[:, 0], peaks[:, 1]] = 1
        roi_markers, _ = ndi.label(m)

    labels = watershed(-roi_dist, roi_markers, mask=roi_mask, connectivity=2)
    num_labels = int(labels.max())

    if num_labels > 0:
        # Return slice info and the labeled sub-volume
        return zidx, (x0p, x1p, y0p, y1p, labels.astype(np.uint32)), num_labels
    
    return zidx, None, 0


def segment_dcvs_watershed_par(prediction_volume, threshold_value, n_jobs=8,
                               grid_nm=None):
    """
    Parallel version of segment_dcvs_watershed.
    Processes Z-slices in parallel using joblib threading backend.
    """
    from joblib import Parallel, delayed
    
    labeled_volume_3d = np.zeros_like(prediction_volume, dtype=np.uint32)
    selem_2d = disk(1)
    
    # Run in parallel
    results = Parallel(n_jobs=n_jobs, backend='threading')(
        delayed(_process_single_slice)(z, prediction_volume[:,:,z], threshold_value, selem_2d, grid_nm)
        for z in range(prediction_volume.shape[-1])
    )
    
    # Serial pass to apply offsets and stitch into 3D volume
    global_label_counter = 0
    results.sort(key=lambda x: x[0]) # Ensure slices are ordered
    
    for zidx, roi_data, num_labels in results:
        if roi_data is not None:
            x0p, x1p, y0p, y1p, labels = roi_data
            
            # Apply offset to ensure unique IDs across the soma
            labels[labels > 0] += global_label_counter
            labeled_volume_3d[x0p:x1p, y0p:y1p, zidx] = labels
            
            global_label_counter += num_labels
            
    return labeled_volume_3d, global_label_counter


def segment_dcvs_watershed_to_zarr(prediction_volume, zarr_ds, threshold_value, n_jobs=8, batch_size=32,
                                   grid_nm=None):
    """
    Highly memory-efficient version of watershed.
    Processes slices in batches and writes directly to a Zarr dataset to avoid RAM spikes.
    """
    from joblib import Parallel, delayed
    
    # We need disk selem for the worker
    selem_2d = disk(1)
    Z = prediction_volume.shape[-1]
    global_label_counter = 0
    
    # Persistent Parallel Pool (Optimization #1)
    with Parallel(n_jobs=n_jobs, backend='threading') as parallel:
        for z_start in range(0, Z, batch_size):
            z_end = min(z_start + batch_size, Z)
            
            # Parallel computation using the persistent pool
            results = parallel(
                delayed(_process_single_slice)(z, prediction_volume[:,:,z], threshold_value, selem_2d, grid_nm)
                for z in range(z_start, z_end)
            )
            
            # Sequential write-to-Zarr for this batch to maintain order and offset
            results.sort(key=lambda x: x[0])
            for zidx, roi_data, num_labels in results:
                if roi_data is not None:
                    x0p, x1p, y0p, y1p, labels = roi_data
                    
                    # Apply global offset for this specific soma
                    labels[labels > 0] += global_label_counter
                    
                    # Commit directly to Zarr storage (slice-by-slice)
                    zarr_ds[x0p:x1p, y0p:y1p, zidx] = labels
                    
                    global_label_counter += num_labels
            
            # Clean RAM for the batch immediately
            del results
            
    return global_label_counter


class UnionFind:
    def __init__(self, n):
        self.parent = np.arange(n, dtype=np.int32)
        self.rank = np.zeros(n, dtype=np.int8)

    def find(self, a):
        while self.parent[a] != a:
            self.parent[a] = self.parent[self.parent[a]]
            a = self.parent[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            self.parent[ra] = rb
        elif self.rank[ra] > self.rank[rb]:
            self.parent[rb] = ra
        else:
            self.parent[rb] = ra
            self.rank[ra] += 1

def stitch_2d_labels_to_3d(labels3d, iou_thresh=0.15, min_overlap_px=3):
    """
    labels3d: uint32 label volume, shape (X,Y,Z).
             IDs are unique across slices (your global_label_counter already ensures this).
    Returns:
      group_of_label: array mapping label_id -> group_id (both int32), label_id includes 0 background.
      group_count: number of 3D groups (excluding background)
    """
    max_id = int(labels3d.max())
    if max_id == 0:
        return np.zeros(1, dtype=np.int32), 0

    uf = UnionFind(max_id + 1)  # include 0

    # Precompute per-label areas per slice (cheap enough) or compute per pair
    for z in range(labels3d.shape[2] - 1):
        A = labels3d[:, :, z]
        B = labels3d[:, :, z + 1]

        mask = (A > 0) & (B > 0)
        if not np.any(mask):
            continue

        a = A[mask].astype(np.int64, copy=False)
        b = B[mask].astype(np.int64, copy=False)

        # contingency counts for overlaps: count((a_i, b_i))
        # encode pair into single int: a*(max_id+1) + b
        key = a * (max_id + 1) + b
        uniq, cnt = np.unique(key, return_counts=True)

        a_ids = (uniq // (max_id + 1)).astype(np.int32)
        b_ids = (uniq %  (max_id + 1)).astype(np.int32)

        # filter tiny overlaps
        keep = cnt >= min_overlap_px
        if not np.any(keep):
            continue

        a_ids = a_ids[keep]
        b_ids = b_ids[keep]
        inter = cnt[keep].astype(np.int32)

        # areas needed for IoU
        # compute areas for only those labels seen
        a_area = np.bincount(A.ravel(), minlength=max_id + 1)
        b_area = np.bincount(B.ravel(), minlength=max_id + 1)

        union = a_area[a_ids] + b_area[b_ids] - inter
        iou = inter / np.maximum(union, 1)

        link = iou >= iou_thresh
        for aa, bb in zip(a_ids[link], b_ids[link]):
            uf.union(int(aa), int(bb))

    # compress to group ids (1..G), background 0
    roots = np.array([uf.find(i) for i in range(max_id + 1)], dtype=np.int32)
    roots[0] = 0

    # remap unique roots to consecutive group IDs
    unique_roots = np.unique(roots[roots > 0])
    root_to_group = np.zeros(max_id + 1, dtype=np.int32)
    root_to_group[unique_roots] = np.arange(1, unique_roots.size + 1, dtype=np.int32)

    group_of_label = root_to_group[roots]  # label_id -> group_id
    return group_of_label, int(unique_roots.size)

def relabel_volume_by_group(labels3d, group_of_label):
    # group_of_label is indexed by label_id
    return group_of_label[labels3d]


def stitch_2d_labels_to_3d_zarr(zarr_ds, iou_thresh=0.15, min_overlap_px=3, max_id=None):
    """
    Optimized version of stitch_2d_labels_to_3d specifically for Zarr/Streaming.
    Reduces I/O by 50% by reusing the previously read slice.
    """
    if max_id is None:
        # Warning: This is expensive on Zarr as it reads the whole volume
        max_id = int(zarr_ds.max())
    
    if max_id == 0:
        return np.zeros(1, dtype=np.int32), 0

    uf = UnionFind(max_id + 1)
    Z = zarr_ds.shape[2]
    
    # Pre-read the first slice
    A = zarr_ds[:, :, 0]
    
    for z in range(Z - 1):
        # Read the next slice
        B = zarr_ds[:, :, z + 1]
        
        # Only process if both slices have labels
        if A.any() and B.any():
            mask = (A > 0) & (B > 0)
            if np.any(mask):
                a = A[mask].astype(np.int64, copy=False)
                b = B[mask].astype(np.int64, copy=False)
                
                # Pair encoding for unique identification
                key = a * (max_id + 1) + b
                uniq, cnt = np.unique(key, return_counts=True)
                
                a_ids = (uniq // (max_id + 1)).astype(np.int32)
                b_ids = (uniq % (max_id + 1)).astype(np.int32)
                
                # Filter noise
                keep = cnt >= min_overlap_px
                if np.any(keep):
                    a_ids = a_ids[keep]
                    b_ids = b_ids[keep]
                    inter = cnt[keep].astype(np.int32)
                    
                    # IoU Calculation
                    a_area = np.bincount(A.ravel(), minlength=max_id + 1)
                    b_area = np.bincount(B.ravel(), minlength=max_id + 1)
                    union = a_area[a_ids] + b_area[b_ids] - inter
                    iou = inter / np.maximum(union, 1)
                    
                    link = iou >= iou_thresh
                    for aa, bb in zip(a_ids[link], b_ids[link]):
                        uf.union(int(aa), int(bb))
        
        # DISK I/O WIN: Carry over the slice so we don't re-read it from Zarr
        A = B

    # Standard remapping logic (same as original)
    roots = np.array([uf.find(i) for i in range(max_id + 1)], dtype=np.int32)
    roots[0] = 0
    unique_roots = np.unique(roots[roots > 0])
    root_to_group = np.zeros(max_id + 1, dtype=np.int32)
    root_to_group[unique_roots] = np.arange(1, unique_roots.size + 1, dtype=np.int32)
    
    return root_to_group[roots], int(unique_roots.size)
    

def segment_dcvs_with_cca(volume, threshold_value):
    """ Standard method of applying CCA """
    binary_mask_3d = volume > threshold_value
    binary_mask_3d = remove_small_objects(binary_mask_3d, min_size=64) # Adjust min_size as needed for your DCVs
    labeled_mask, num_features = label(binary_mask_3d, structure=np.ones((3,3,3)))
    return labeled_mask, binary_mask_3d


def match_shape_centered(arr, target_shape, fill_value=False):
    """
    Center-crop or pad arr to target_shape.
    arr: boolean or numeric array
    target_shape: tuple
    fill_value: value used for padding
    """
    out = arr

    for axis in range(len(target_shape)):
        cur = out.shape[axis]
        tgt = target_shape[axis]

        if cur == tgt:
            continue

        if cur > tgt:
            # center crop
            start = (cur - tgt) // 2
            end = start + tgt
            slc = [slice(None)] * out.ndim
            slc[axis] = slice(start, end)
            out = out[tuple(slc)]

        else:
            # symmetric pad
            pad_before = (tgt - cur) // 2
            pad_after = tgt - cur - pad_before
            pad_width = [(0, 0)] * out.ndim
            pad_width[axis] = (pad_before, pad_after)
            out = np.pad(out, pad_width, constant_values=fill_value)

    return out

def extract_min_max_from_soma_mesh(root_id, potential_mesh_dirs=[], nm_resolution=64, z_nm_resolution=45, buffer_size=10):
    """ Use to extract the min and max along xy axis given the nucleus mesh.
        Assumes mesh was already generated """

    found = False
    for potential_dir in potential_mesh_dirs:
        mesh_file_path = os.path.join(potential_dir, f"{root_id}.h5")
        mesh_file_path_2 = os.path.join(potential_dir, f"{root_id}_0.h5")
        if os.path.exists(mesh_file_path):
            found = True
            break
        elif os.path.exists(mesh_file_path_2):
            found = True
            mesh_file_path = mesh_file_path_2
            break
    
    if found: # mesh file found
        with h5py.File(mesh_file_path, "r") as f:
            vertices = f["vertices"][()]
            faces = f["faces"][()]
        if vertices.shape[-1] != faces.shape[-1]: # if faces are flatten
            assert faces.shape[0] % 3 == 0 # reshape to Nx3
            faces = faces.reshape(faces.shape[-1]//3, 3)
    else:
        raise FileNotFoundError("Mesh file not found.")

    mesh_x_min, mesh_x_max = vertices[:, 0].min(), vertices[:,0].max()
    mesh_y_min, mesh_y_max = vertices[:, 1].min(), vertices[:,1].max()
    mesh_z_min, mesh_z_max = vertices[:, 2].min(), vertices[:,2].max()
    
    # Convert to 64 nm coordinates
    xmin, xmax = (mesh_x_min//nm_resolution)-buffer_size, (mesh_x_max//nm_resolution)+buffer_size
    ymin, ymax = (mesh_y_min//nm_resolution)-buffer_size, (mesh_y_max//nm_resolution)+buffer_size
    zmin, zmax = (mesh_z_min//z_nm_resolution)-buffer_size, (mesh_z_max//z_nm_resolution)+buffer_size


    return (xmin,xmax,ymin,ymax, zmin, zmax)


def create_lut(labels):
    unique_labels = np.unique(labels)
    for i, label in enumerate(unique_labels):
        if label == 0:
            continue
        labels[labels==label] = i+1
    max_label = np.max(labels)
    lut = np.random.randint(low=0,high=255,size=(int(max_label + 1), 3),dtype=np.uint8)
    lut = np.append(lut,np.zeros((int(max_label + 1), 1),dtype=np.uint8) + 255,axis=1)
    lut[0] = 0
    colored_labels = lut[labels]
    return colored_labels


def pad_to_shape_3d(arr, target_shape, mode='constant', constant_values=0):
    """
    Pad a 3D array `arr` with zeros (or other mode) to match `target_shape`.

    arr.shape -> (X, Y, Z)
    target_shape -> (X_target, Y_target, Z_target)
    """
    x, y, z = arr.shape
    X, Y, Z = target_shape

    pad_x = max(0, X - x)
    pad_y = max(0, Y - y)
    pad_z = max(0, Z - z)

    pad_x0 = pad_x // 2
    pad_x1 = pad_x - pad_x0
    pad_y0 = pad_y // 2
    pad_y1 = pad_y - pad_y0
    pad_z0 = pad_z // 2
    pad_z1 = pad_z - pad_z0

    pads = ((pad_x0, pad_x1),
            (pad_y0, pad_y1),
            (pad_z0, pad_z1))

    return np.pad(arr, pads, mode=mode, constant_values=constant_values)


def merge_tiny_oversegmentations_to_soma(labels, root_id, size_threshold=500):
    """
    labels: 3D integer label volume (instance segmentation)
    root_id: label of the soma to keep as main object
    size_threshold: max size (in voxels) of objects to merge into soma
    """
    labels = labels.copy()

    # Soma mask
    soma_mask = (labels == root_id)

    # Find neighboring labels that touch the soma
    #    Use morphological dilation to get soma neighborhood
    selem = ball(1)  # 6/18/26-connectivity; adjust radius if needed
    soma_dilated = dilation(soma_mask, selem)

    # All labels in the dilated region except soma and background
    neighbor_labels = labels[soma_dilated & (labels != root_id) & (labels != 0)]
    neighbor_ids = np.unique(neighbor_labels)

    if neighbor_ids.size == 0:
        return labels  # nothing to merge

    # Compute sizes of all labels once (could be large int64s)
    flat = labels.ravel()
    uniq, counts = np.unique(flat[flat != 0], return_counts=True)
    size_map = dict(zip(uniq.tolist(), counts.tolist()))

    # Among neighbors, pick the tiny ones
    tiny_ids = [lid for lid in neighbor_ids if size_map.get(int(lid), 0) < size_threshold]

    if not tiny_ids:
        return labels  # nothing under threshold

    tiny_ids = np.array(tiny_ids, dtype=labels.dtype)

    # Merge: set those tiny labels to root_id (This is safe because we only change voxels with those IDs)
    mask_tiny = np.isin(labels, tiny_ids)
    labels[mask_tiny] = root_id

    return labels

def get_mesh(seg_id, mm, latest_root_id=None, must_exist=False):

    if latest_root_id:
        file_name_to_consider = f"{latest_root_id}_{seg_id}"
    else:
        file_name_to_consider = seg_id

    potential_mesh_file_names = [
        os.path.join(mm.disk_cache_path, str(file_name_to_consider) + ".h5"),
        os.path.join(mm.disk_cache_path, str(file_name_to_consider) + "_0.h5"),                 
    ]
    mesh_file_exists = False
    for mesh_file_path in potential_mesh_file_names:
        if os.path.exists(mesh_file_path):
            expected_cache_path = mesh_file_path
            mesh_file_exists = True
        break

    if (not mesh_file_exists) and must_exist:
        return None
    
    if not mesh_file_exists:
        print("Reading w/ MeshParty")
        mesh = mm.mesh(seg_id=seg_id)
    else:
        vertices, faces, normals, link_edges, node_mask = trimesh_io.read_mesh(expected_cache_path)
        if node_mask == None:
            mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
                        node_mask=node_mask)
        else:
            mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
                                node_mask=node_mask[:vertices.shape[0]])
    return mesh

def get_nuc_mesh(soma_id, mesh_dir):
    nucleus_mesh_path = os.path.join(mesh_dir, f"{soma_id}.h5")

    if not os.path.exists(nucleus_mesh_path):
        return None

    vertices, faces, normals, link_edges, node_mask = trimesh_io.read_mesh(nucleus_mesh_path)
    if node_mask == None:
        nucleus_mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
                            node_mask=node_mask)
    else:
        nucleus_mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
                            node_mask=node_mask[:vertices.shape[0]])
    return nucleus_mesh

def find_max_id_in_mask(mask, id_space, exclude_list=(0)):
    id_list, counts = get_ids_in_mask(mask, id_space, exclude_list=exclude_list)
    if len(id_list) > 0:
        max_ind = np.argmax(counts)
        max_id = id_list[max_ind]
        max_frac = counts[max_ind] / np.sum(counts)
        return max_id, max_frac
    else:
        print("could not find")

def get_ids_in_mask(mask, id_space, exclude_list=(0)):
    id_list = id_space[mask]
    id_list = id_list[~np.isin(id_list, exclude_list)]
    vals, counts = np.unique(id_list, return_counts=True)
    return vals, counts


def generate_soma_bbox_legacy(
    mesh,
    nucleus_coords,
    MIN_RADIUS_NM=2_000,
    MAX_SOMA_RADIUS_NM=15_000,
    HIST_CAP_NM=40_000,     # cap to ignore far neurites in histogram
    bins=300,
):
    verts = np.asarray(mesh.vertices)  # (N,3)
    dists = np.linalg.norm(verts - nucleus_coords, axis=1)

    # Only use near distances to estimate the knee (ignore long neurite tail)
    d_hist = dists[dists <= HIST_CAP_NM]
    if d_hist.size < 1000:  # fallback if mesh is tiny or cap too strict
        d_hist = dists

    hist, bin_edges = np.histogram(d_hist, bins=bins)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # Smooth
    wl = min(31, len(hist) - (len(hist)+1) % 2)  # ensure odd and <= len(hist)
    wl = max(wl, 5)
    hist_smooth = savgol_filter(hist, window_length=wl, polyorder=3)

    grad = np.gradient(hist_smooth)

    valid = bin_centers > MIN_RADIUS_NM
    grad_valid = grad[valid]
    centers_valid = bin_centers[valid]

    # Better knee: first strong drop, not global argmin
    scale = np.median(np.abs(grad_valid - np.median(grad_valid))) + 1e-6
    thr = -5 * scale
    drops = np.where(grad_valid < thr)[0]
    if len(drops) > 0:
        soma_radius = centers_valid[drops[0]]
    else:
        soma_radius = centers_valid[np.argmin(grad_valid)]

    soma_radius = min(float(soma_radius), MAX_SOMA_RADIUS_NM)

    soma_vertices = verts[dists <= soma_radius]
    bbox_min = soma_vertices.min(axis=0)
    bbox_max = soma_vertices.max(axis=0)
    return bbox_min, bbox_max


def generate_soma_bbox_v1(
    mesh,
    nucleus_coords,
    MIN_RADIUS_NM=2_000,
    MAX_SOMA_RADIUS_NM=25_000,
    HIST_CAP_NM=40_000,     # cap to ignore far neurites in histogram
    bins=300,
    BUFFER_NM=2000          # Added padding safety
):
    verts = np.asarray(mesh.vertices)  # (N,3)
    dists = np.linalg.norm(verts - nucleus_coords, axis=1)

    # Only use near distances to estimate the knee (ignore long neurite tail)
    d_hist = dists[dists <= HIST_CAP_NM]
    if d_hist.size < 1000:  # fallback if mesh is tiny or cap too strict
        d_hist = dists

    hist, bin_edges = np.histogram(d_hist, bins=bins)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    # Smooth
    wl = min(31, len(hist) - (len(hist)+1) % 2)  # ensure odd and <= len(hist)
    wl = max(wl, 5)
    hist_smooth = savgol_filter(hist, window_length=wl, polyorder=3)

    grad = np.gradient(hist_smooth)

    valid = bin_centers > MIN_RADIUS_NM
    grad_valid = grad[valid]
    centers_valid = bin_centers[valid]

    # Better knee: first strong drop, not global argmin
    scale = np.median(np.abs(grad_valid - np.median(grad_valid))) + 1e-6
    thr = -5 * scale
    drops = np.where(grad_valid < thr)[0]
    if len(drops) > 0:
        soma_radius = centers_valid[drops[0]]
    else:
        soma_radius = centers_valid[np.argmin(grad_valid)]

    soma_radius = min(float(soma_radius), MAX_SOMA_RADIUS_NM)

    soma_vertices = verts[dists <= soma_radius]
    
    # Apply padding to the min/max
    bbox_min = np.maximum(soma_vertices.min(axis=0) - BUFFER_NM, mesh.vertices.min(axis=0))
    bbox_max = np.minimum(soma_vertices.max(axis=0) + BUFFER_NM, mesh.vertices.max(axis=0))
    
    return bbox_min, bbox_max


def generate_soma_bbox_v2(
    mesh,
    nucleus_coords,
    GEODESIC_RADIUS_NM=15_000,
    BUFFER_NM=2000,
):
    """
    Estimate soma bbox using mesh geodesic distance from nucleus.

    Steps:
    1. Find mesh vertex nearest nucleus center
    2. Build weighted graph from mesh faces
    3. Compute geodesic distances from nucleus vertex
    4. Keep vertices within geodesic radius
    5. Return padded bbox
    """

    verts = np.asarray(mesh.vertices)   # (N,3)
    faces = np.asarray(mesh.faces)      # (M,3)

    n_verts = len(verts)

    # Find mesh vertex nearest nucleus
    euclidean_dists = np.linalg.norm(verts - nucleus_coords, axis=1)
    nucleus_vertex_idx = np.argmin(euclidean_dists)

    # Build edges from triangular faces
    edges = np.vstack([
        faces[:, [0, 1]],
        faces[:, [1, 2]],
        faces[:, [2, 0]],
    ])

    # Remove duplicate direction ambiguity later by symmetrizing
    edge_u = edges[:, 0]
    edge_v = edges[:, 1]

    # Edge weights = Euclidean edge lengths
    edge_weights = np.linalg.norm(
        verts[edge_u] - verts[edge_v],
        axis=1
    )

    # Symmetric graph
    row = np.concatenate([edge_u, edge_v])
    col = np.concatenate([edge_v, edge_u])
    data = np.concatenate([edge_weights, edge_weights])

    graph = coo_matrix(
        (data, (row, col)),
        shape=(n_verts, n_verts)
    ).tocsr()

    # Geodesic distances from nucleus vertex
    geodesic_dists = dijkstra(
        csgraph=graph,
        directed=False,
        indices=nucleus_vertex_idx
    )

    # Keep vertices within geodesic radius
    soma_mask = geodesic_dists <= GEODESIC_RADIUS_NM

    if not np.any(soma_mask):
        raise ValueError("No vertices found within geodesic radius.")

    soma_vertices = verts[soma_mask]

    bbox_min = soma_vertices.min(axis=0)
    bbox_max = soma_vertices.max(axis=0)

    return bbox_min, bbox_max


def generate_soma_bbox_v3(mesh, nucleus_coords, n_rays=1000, buffer_nm=1000):
    """ Implemented using ray-casting """
    ray_directions = trimesh.sample.sample_surface_sphere(n_rays)
    
    # 1. Get intersections
    locations, index_ray, index_tri = mesh.ray.intersects_location(
        ray_origins=[nucleus_coords] * n_rays,
        ray_directions=ray_directions
    )
    
    if len(locations) == 0:
        return None, None

    # 2. Calculate radial distances from the nucleus
    dist_to_hits = np.linalg.norm(locations - nucleus_coords, axis=1)

    # 3. IQR Outlier Detection
    # We define outliers as anything beyond 1.5 * IQR above the 75th percentile
    q75, q25 = np.percentile(dist_to_hits, [75 ,25])
    iqr = q75 - q25
    upper_bound = q75 + (1.5 * iqr)
    
    # 4. Optional: "Common Sense" Cap
    # Even with outliers, if the upper bound is 1mm, something is wrong.
    # We can cap the upper bound at a generous 30um just in case.
    upper_bound = min(upper_bound, 30_000)

    # 5. Filter hits
    valid_mask = dist_to_hits <= upper_bound
    valid_hits = locations[valid_mask]

    # 6. Final check: ensure we didn't filter out everything
    if len(valid_hits) < (n_rays * 0.1): # If we lost 90% of rays, something is weird
         # Fallback to a very tight median-based box
         upper_bound = np.median(dist_to_hits) * 1.5
         valid_hits = locations[dist_to_hits <= upper_bound]

    bbox_min = valid_hits.min(axis=0) #- buffer_nm
    bbox_max = valid_hits.max(axis=0) #+ buffer_nm
    
    return bbox_min, bbox_max


def generate_soma_bbox_v4(mesh, nuc_mesh, nucleus_coords, initial_radius=15_000, buffer_nm=0, bin_size_nm=250, min_radius_nm=1500):
    """
    Extracts a robust bounding box around the neuron's cell body (soma) by identifying
    the morphometric "elbow" transition where high-density somatic cytoplasm drops 
    off into thin neurite tracks (axons/dendrites).

    This method addresses unproofread connectomics mesh challenges (such as spindle-shaped 
    cells and topological mergers) by calculating point-to-surface distances relative 
    to the nucleus mesh, rather than relying on a single central coordinate point.

    Algorithm Workflow:
      1. Spatial Pre-Filter: Crops the global mesh to a bounding sphere of 'initial_radius' 
         and extracts the largest connected component nearest to the nucleus center to isolate 
         the immediate cellular mass.
      2. Local Thickness Mapping: Maps every remaining neuron vertex to its absolute 
         closest neighbor on the nucleus surface to calculate a local cytoplasmic width profile.
      3. Histogram Elbow Detection: Computes a 1D density histogram of these surface distances. 
         It identifies the peak density of the soma mass, then sweeps outward until vertex frequency 
         drops below a 15% threshold cliff (enforcing a biological minimum floor of 3.5µm).
      4. Extent Calculation: Discards vertices beyond this cliff distance and computes the final 
         axis-aligned 3D bounding box coordinates from the surviving somatic core.

    Args:
        mesh (trimesh.Trimesh): The unproofread input neuron mesh object.
        nuc_mesh (trimesh.Trimesh): The reconstructed internal nucleus mesh object.
        nucleus_coords (numpy.ndarray): Center point coordinates (X, Y, Z) of the nucleus in nm.
        initial_radius (int, optional): Initial distance limit for the spatial crop in nm. 
            Defaults to 15,000 (15µm).
        buffer_nm (int, optional): Extra padding added uniformly to all sides of the final bounding 
            box. Defaults to 0.
        bin_size_nm (int, optional): Step size resolution for the radial thickness histogram 
            bins in nm. Defaults to 500 (0.5µm).

    Returns:
        tuple: (bbox_min, bbox_max) as two 1D numpy arrays of shape (3,) containing the 
            minimum and maximum spatial coordinates of the tight soma crop, or (None, None) 
            if component isolation fails.
    """
    # Distance Filter + Component Isolation
    verts = mesh.vertices
    dists_all = np.linalg.norm(verts - nucleus_coords, axis=1)
    
    near_mask = dists_all <= initial_radius
    face_mask = np.all(near_mask[mesh.faces], axis=1)
    submesh = trimesh.Trimesh(vertices=verts, faces=mesh.faces[face_mask])

    if len(submesh.vertices) < 50:
        # moed to 50 vertex minimum
        raise ValueError("Submesh.vertices is less than 50.")

    components = submesh.split(only_watertight=False)
    best_comp = None
    max_score = -1
    
    for comp in components:
        num_verts = len(comp.vertices)
        if num_verts < 50:
            continue
        if num_verts > max_score:
            max_score = num_verts
            best_comp = comp

    if best_comp is None:
        # if no best_comp is found we try again with a smaller filter
        for comp in components:
            num_verts = len(comp.vertices)
            if num_verts < 30:
                continue
            if num_verts > max_score:
                max_score = num_verts
                best_comp = comp

        if best_comp is None:
            raise ValueError("Best component not found.")

    # Map vertices to nucleus surface
    soma_verts = best_comp.vertices

    # Map distances straight to the Nucleus Surface (No global center errors)
    nuc_tree = cKDTree(nuc_mesh.vertices)
    # dir_norms contains the true, local thickness of the cytoplasm pocket at every vertex
    dir_norms, _ = nuc_tree.query(soma_verts)

    # Find the "Elbow" Cliff using a Distance Histogram
    # We bin vertices based on how far they are from the nucleus surface
    max_dist = np.max(dir_norms)
    bins = np.arange(0, max_dist + bin_size_nm, bin_size_nm)
    counts, bin_edges = np.histogram(dir_norms, bins=bins)
    
    max_count_idx = np.argmax(counts)
    max_shell_density = counts[max_count_idx]
    
    # Track outward past the peak density of the soma mass to find the cliff
    cutoff_distance = initial_radius # Fallback
    
    for i in range(max_count_idx, len(counts)):
        # The Elbow Rule: The moment vertex density per shell falls below 15% 
        # of the maximum soma body density, we have exited the soma wall into the neurite tracks.
        if counts[i] < 0.15 * max_shell_density:
            # Enforce a biological floor: somas are rarely thinner than 3.5um from the nucleus
            if bin_edges[i] >= min_radius_nm:
                cutoff_distance = bin_edges[i]
                # print(f"Elbow drop-off detected at {cutoff_distance:.1f} nm from nucleus surface.")
                break

    # 4. Filter and Apply the Convex Hull Wrap (The Hole Filler)
    soma_field_mask = dir_norms <= cutoff_distance
    pruned_verts = soma_verts[soma_field_mask]
    
    final_points = pruned_verts

    # Final Bounding Box
    bbox_min = final_points.min(axis=0) - buffer_nm
    bbox_max = final_points.max(axis=0) + buffer_nm

    return bbox_min, bbox_max




import numpy as np
import trimesh
import networkx as nx
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

def compute_geodesic_distances(mesh, source_idx):
    """
    Compute geodesic distances from source vertex.
    """
    edges = mesh.edges_unique
    edge_lengths = mesh.edges_unique_length

    n = len(mesh.vertices)

    row = np.concatenate([edges[:, 0], edges[:, 1]])
    col = np.concatenate([edges[:, 1], edges[:, 0]])
    data = np.concatenate([edge_lengths, edge_lengths])

    graph = coo_matrix((data, (row, col)), shape=(n, n)).tocsr()

    dist = dijkstra(graph, directed=False, indices=source_idx)
    return dist


def get_df_batch(df, batch_size, batch_index):
    """
    Deterministically return batch_index-th batch of size batch_size
    from df, based on row order.
    """
    start = batch_index * batch_size
    end = min(start + batch_size, len(df))
    if start >= len(df):
        return df.iloc[0:0]  # empty df
    return df.iloc[start:end]


# def get_nuc_mesh(seg_id, mm):
#     potential_mesh_file_names = [
#         os.path.join(mm.disk_cache_path, str(seg_id) + ".h5"),
#         os.path.join(mm.disk_cache_path, str(seg_id) + "_0.h5"),                 
#     ]
    
#     mesh_file_exists = False
#     for mesh_file_path in potential_mesh_file_names:
#         if os.path.exists(mesh_file_path):
#             expected_cache_path = mesh_file_path
#             mesh_file_exists = True
#         break
    
#     if not mesh_file_exists:
#         mesh = mm.mesh(seg_id=seg_id)
#     else:
#         vertices, faces, normals, link_edges, node_mask = trimesh_io.read_mesh(expected_cache_path)
#         if node_mask == None:
#             mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
#                         node_mask=node_mask)
#         else:
#             mesh = trimesh_io.Mesh(vertices=vertices, faces=faces, link_edges=link_edges, normals=normals,
#                                 node_mask=node_mask[:vertices.shape[0]])

#     return mesh


# class SliceTileDataset(torch.utils.data.Dataset):
#     def __init__(self, vol, tile_size=256, margin=64):
#         """
#         vol: np.ndarray of shape (C, X, Y, Z) or (X, Y, Z)
#         tile_size: full size of each tile along X/Y
#         margin: border to crop from each tile after model forward
#         """
#         # ensure volume has channel dimension
#         if vol.ndim == 3:
#             vol = vol[np.newaxis]  # add channel dimension
#         self.vol = vol
#         self.tile = tile_size
#         self.margin = margin
#         self.inner = tile_size - 2 * margin

#         C, X, Y, Z = vol.shape
#         self.coords = []

#         for z in range(Z):
#             for y in range(0, Y, self.inner):
#                 for x in range(0, X, self.inner):
#                     self.coords.append((z, x, y))  # order = (z, x, y)

#     def __len__(self):
#         return len(self.coords)

#     def __getitem__(self, idx):
#         z, x, y = self.coords[idx]

#         tile = self.vol[:,x:x+self.tile,y:y+self.tile,z]

#         # Pad if needed
#         pad_x = self.tile - tile.shape[1]
#         pad_y = self.tile - tile.shape[2]

#         if pad_x > 0 or pad_y > 0:
#             tile = np.pad(
#                 tile,
#                 ((0, 0), (0, pad_x), (0, pad_y)),
#                 mode="constant",
#                 constant_values=0,
#             )

#         tile = torch.from_numpy(tile / 255.0).float()
#         return tile, z, x, y

from scipy.ndimage import binary_dilation

def ceil_div(a, b):
    return (a + b - 1) // b

class SliceTileDataset(torch.utils.data.Dataset):
    def __init__(
        self,
        vol8,                  # (C,X8,Y8,Z) or (X8,Y8,Z)
        soma_mask32,           # (X32,Y32,Z) or (1,X32,Y32,Z)
        tile_size=256,
        margin=64,
        scale_xy=4,            # 32nm -> 8nm scaling
        gate_dilate_8nm=32,    # safety margin in 8nm pixels
    ):
        # Ensure channel dim for vol
        if vol8.ndim == 3:
            vol8 = vol8[np.newaxis]
        self.vol = vol8
        self.tile = int(tile_size)
        self.margin = int(margin)
        self.inner = self.tile - 2 * self.margin

        C, X8, Y8, Z = self.vol.shape

        # Normalize soma_mask32 shape to (X32,Y32,Z) boolean
        if soma_mask32.ndim == 4:
            # (1,X32,Y32,Z) -> (X32,Y32,Z)
            soma_mask32 = soma_mask32[0]
        soma_mask32 = soma_mask32.astype(bool, copy=False)

        X32, Y32, Zm = soma_mask32.shape
        assert Zm == Z, f"Mask Z ({Zm}) must match vol Z ({Z}) for slice-wise tiling."

        # # Optional dilation done at mask resolution (cheap)
        # if gate_dilate_8nm > 0:
        #     gate_dilate_32 = max(1, int(round(gate_dilate_8nm / scale_xy)))
        #     soma_mask32 = np.stack(
        #         [binary_dilation(soma_mask32[:, :, z], iterations=gate_dilate_32) for z in range(Z)],
        #         axis=2
        #     )

        self.soma_mask32 = soma_mask32
        self.scale_xy = int(scale_xy)

        # Precompute coords that intersect soma (per z)
        self.coords = []
        for z in range(Z):
            gate_xy32 = self.soma_mask32[:, :, z]  # (X32,Y32)
            for y in range(-self.margin, Y8, self.inner):
                for x in range(-self.margin, X8, self.inner):
                    x0, x1 = x, x + self.tile
                    y0, y1 = y, y + self.tile

                    # Clamp EM read range
                    rx0, rx1 = max(0, x0), min(X8, x1)
                    ry0, ry1 = max(0, y0), min(Y8, y1)
                    if rx0 >= rx1 or ry0 >= ry1:
                        continue #

                    # Map EM coords (8nm) -> mask coords (32nm)
                    mx0 = rx0 // self.scale_xy
                    mx1 = ceil_div(rx1, self.scale_xy)
                    my0 = ry0 // self.scale_xy
                    my1 = ceil_div(ry1, self.scale_xy)

                    # Clamp to mask bounds
                    mx0, mx1 = max(0, mx0), min(X32, mx1)
                    my0, my1 = max(0, my0), min(Y32, my1)
                    if mx0 >= mx1 or my0 >= my1:
                        continue

                    patch32 = gate_xy32[mx0:mx1, my0:my1]

                    if not patch32.any():
                        continue

                    self.coords.append((z, x, y))

    def __len__(self):
        return len(self.coords)

    def __getitem__(self, idx):
        z, x, y = self.coords[idx]

        C, X, Y, Z = self.vol.shape

        x0, y0 = x, y
        x1, y1 = x + self.tile, y + self.tile

        # clamp read
        rx0, rx1 = max(0, x0), min(X, x1)
        ry0, ry1 = max(0, y0), min(Y, y1)

        tile = self.vol[:, rx0:rx1, ry0:ry1, z]

        # pad to tile size
        out = np.zeros((C, self.tile, self.tile), dtype=self.vol.dtype)
        px0 = rx0 - x0  # how much left padding
        py0 = ry0 - y0
        out[:, px0:px0+tile.shape[1], py0:py0+tile.shape[2]] = tile

        out = torch.from_numpy(out / 255.0).float()
        return out, z, x, y


# class SliceTileDatasetFromZarr(torch.utils.data.Dataset):
#     def __init__(self, container, bbox4, tile8=256, margin8=64):
#         """
#         container: zarr array shaped (X4, Y4, Z) at 4nm XY
#         bbox4: (xmin4, xmax4, ymin4, ymax4, zmin, zmax) in 4nm voxels (half-open)
#         tile8/margin8: in 8nm voxels (model grid)
#         """
#         self.c4 = container
#         self.tile8 = tile8
#         self.margin8 = margin8
#         self.inner8 = tile8 - 2 * margin8

#         xmin4, xmax4, ymin4, ymax4, zmin, zmax = bbox4
#         self.zmin = zmin
#         self.zmax = zmax

#         # bbox in 8nm
#         self.xmin8 = xmin4 // 2
#         self.xmax8 = (xmax4 + 1) // 2
#         self.ymin8 = ymin4 // 2
#         self.ymax8 = (ymax4 + 1) // 2

#         # start tiling at bbox minus halo so first center lands on bbox edge
#         x0 = self.xmin8 - self.margin8
#         y0 = self.ymin8 - self.margin8
#         x1 = self.xmax8
#         y1 = self.ymax8

#         self.coords = []
#         for z in range(self.zmin, self.zmax):
#             for y8 in range(y0, y1, self.inner8):
#                 for x8 in range(x0, x1, self.inner8):
#                     self.coords.append((z, x8, y8))  # tile start in 8nm grid

#     def __len__(self):
#         return len(self.coords)

#     def __getitem__(self, idx):
#         z, x8, y8 = self.coords[idx]

#         # convert 8nm tile window to 4nm read window (2x)
#         x4 = x8 * 2
#         y4 = y8 * 2
#         w4 = self.tile8 * 2

#         # clamp reads to container bounds; pad in 4nm then downsample
#         X4, Y4, Z = self.c4.shape
#         x4_0, x4_1 = max(0, x4), min(X4, x4 + w4)
#         y4_0, y4_1 = max(0, y4), min(Y4, y4 + w4)

#         tile4 = self.c4[x4_0:x4_1, y4_0:y4_1, z]  # (x4, y4)

#         # pad tile4 to (w4, w4) in 4nm grid
#         pad_x0 = (0 - x4) if x4 < 0 else 0
#         pad_y0 = (0 - y4) if y4 < 0 else 0
#         out4 = np.zeros((w4, w4), dtype=tile4.dtype)

#         out4[pad_x0:pad_x0 + tile4.shape[0], pad_y0:pad_y0 + tile4.shape[1]] = tile4

#         # downsample to 8nm: (tile8, tile8)
#         tile8_arr = out4[::2, ::2]

#         # add channel dim: (1, X, Y)
#         tile8_arr = tile8_arr[np.newaxis]

#         tile = torch.from_numpy(tile8_arr.astype(np.float32) / 255.0)
#         return tile, z, x8, y8

class SliceTileDatasetFromZarr(torch.utils.data.Dataset):
    def __init__(
        self,
        container4,                 # zarr array shaped (X4,Y4,Z) at 4nm XY
        bbox4,                      # (xmin4,xmax4,ymin4,ymax4,zmin,zmax) half-open in 4nm
        soma_mask32,           # optional: (X32,Y32,Z) or (1,X32,Y32,Z)
        tile8=256,
        margin8=64,
        gate_dilate_8nm=32,         # safety margin in 8nm pixels
    ):
        self.c4 = container4
        self.tile8 = int(tile8)
        self.margin8 = int(margin8)
        self.inner8 = self.tile8 - 2 * self.margin8

        xmin4, xmax4, ymin4, ymax4, zmin, zmax = bbox4
        self.zmin = int(zmin)
        self.zmax = int(zmax)

        # bbox in 8nm (note: xmax4/ymax4 are half-open, so ceil-div by 2)
        self.xmin8 = xmin4 // 2
        self.xmax8 = ceil_div(xmax4, 2)
        self.ymin8 = ymin4 // 2
        self.ymax8 = ceil_div(ymax4, 2)

        # tile start range in 8nm, with halo so first center lands on bbox edge
        x0 = self.xmin8 - self.margin8
        y0 = self.ymin8 - self.margin8
        x1 = self.xmax8
        y1 = self.ymax8

        self.coords = []

        # soma gating setup ---
        soma_mask32 = soma_mask32.astype(bool, copy=False)

        # # Dilate in 32nm space (cheap)
        # if gate_dilate_8nm > 0:
        #     gate_dilate_32 = max(1, int(round(gate_dilate_8nm / 4)))  # 8nm->32nm
        #     Zm = soma_mask32.shape[2]
        #     soma_mask32 = np.stack(
        #         [binary_dilation(soma_mask32[:, :, z], iterations=gate_dilate_32) for z in range(Zm)],
        #         axis=2
        #     )

        mask_x0_32 = xmin4 // 8   # 4nm -> 32nm
        mask_y0_32 = ymin4 // 8
        mask_z0    = zmin

        # --- Build coords, optionally gated ---
        for z in range(self.zmin, self.zmax):
            lz  = z - mask_z0
            soma_mask32_slice = soma_mask32[:,:,lz]
            for y8 in range(y0, y1, self.inner8):
                for x8 in range(x0, x1, self.inner8):

                    # tile bounds in global 8nm
                    x8_0, x8_1 = x8, x8 + self.tile8
                    y8_0, y8_1 = y8, y8 + self.tile8

                    # convert to global 32nm bounds (use ceil on upper)
                    gx0_32 = x8_0 // 4
                    gx1_32 = ceil_div(x8_1, 4)
                    gy0_32 = y8_0 // 4
                    gy1_32 = ceil_div(y8_1, 4)

                    # map to local cutout coords by subtracting cutout origin
                    lx0 = gx0_32 - mask_x0_32
                    lx1 = gx1_32 - mask_x0_32
                    ly0 = gy0_32 - mask_y0_32
                    ly1 = gy1_32 - mask_y0_32
                    
                    # clamp to mask array bounds
                    X32c, Y32c = soma_mask32_slice.shape

                    lx0, lx1 = max(0, lx0), min(X32c, lx1)
                    ly0, ly1 = max(0, ly0), min(Y32c, ly1)

                    if lx0 >= lx1 or ly0 >= ly1:
                        continue

                    patch = soma_mask32_slice[lx0:lx1, ly0:ly1]
                    if not patch.any():
                        continue

                    self.coords.append((z, x8, y8))

    def __len__(self):
        return len(self.coords)

    def __getitem__(self, idx):
        z, x8, y8 = self.coords[idx]

        # convert 8nm tile window to 4nm read window (2x)
        x4 = x8 * 2
        y4 = y8 * 2
        w4 = self.tile8 * 2

        # clamp reads to container bounds; pad in 4nm then downsample
        X4, Y4, Z = self.c4.shape
        x4_0, x4_1 = max(0, x4), min(X4, x4 + w4)
        y4_0, y4_1 = max(0, y4), min(Y4, y4 + w4)

        tile4 = self.c4[x4_0:x4_1, y4_0:y4_1, z]  # (x4, y4)

        # pad tile4 to (w4, w4) in 4nm grid
        pad_x0 = (0 - x4) if x4 < 0 else 0
        pad_y0 = (0 - y4) if y4 < 0 else 0
        out4 = np.zeros((w4, w4), dtype=tile4.dtype)

        out4[pad_x0:pad_x0 + tile4.shape[0], pad_y0:pad_y0 + tile4.shape[1]] = tile4

        # downsample to 8nm: (tile8, tile8)
        tile8_arr = out4[::2, ::2]

        # add channel dim: (1, X, Y)
        tile8_arr = tile8_arr[np.newaxis]

        tile = torch.from_numpy(tile8_arr.astype(np.float32) / 255.0)
        return tile, z, x8, y8
