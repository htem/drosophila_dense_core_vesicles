import argparse
import os
import cloudvolume
from datetime import datetime
import numpy as np
from meshparty import trimesh_io
from tqdm import tqdm
import json
import sys
import random
import pandas as pd
import tifffile
import yaml
import concurrent.futures
import time # For basic timing
import pickle
import multiprocessing
random.seed(42)

"""
Download soma meshes from a Segmentation layer (using CloudVolume and MeshParty).

- Reads a nucleus dataframe table containing pt_root_id (segment/root id) and id (nucleus/soma id).
- Skips meshes that already exist in target_dir.
- Chunks remaining seg IDs and downloads meshes in parallel using a small multiprocessing pool.
- Writes meshes as HDF5 (.h5) files named: {pt_root_id}_{id}.h5

NOTE: Be conservative with parallelism when querying the segmentation layer (keep cpus low) to avoid timeouts/rate limits.
"""


def download_meshes(seg_ids_with_nuc_key, target_dir, download_nucleus=False, verbose=False):
    """Download + write meshes for one chunk. Returns the number successfully written."""
    seg_ids = list(seg_ids_with_nuc_key.keys())
    n_success = 0

    try:
        seg_vol = cloudvolume.CloudVolume(SEG_VOL_PATH, progress=False, fill_missing=True, agglomerate=True)

        if 'precomputed://' in SEG_VOL_PATH:
            seg_mesh_exists = seg_vol.mesh.exists(seg_ids)
            try:
                seg_ids_filtered = [seg_id for seg_id, mesh_manifest in seg_mesh_exists.items() if mesh_manifest != None]
            except:
                try:
                    seg_ids_filtered = [seg_id for seg_id, mesh_manifest in zip(seg_ids, seg_mesh_exists) if mesh_manifest != None]
                except Exception as e:
                    raise e

            try:
                cv_meshes = seg_vol.mesh.get(seg_ids_filtered, fuse=False)
            except:
                cv_meshes = seg_vol.mesh.get(seg_ids_filtered)
        else:
            seg_ids_filtered = seg_ids
            cv_meshes = seg_vol.mesh.get(seg_ids_filtered)
    except Exception as e:
        # Whole-chunk fetch failure: don't kill the pool, just report 0 for this chunk.
        print(f"[WARN] chunk fetch failed for {len(seg_ids)} ids: {e}")
        return 0

    for segid, cv_mesh in cv_meshes.items():
        try:
            mesh = trimesh_io.Mesh(
                vertices=cv_mesh.vertices,
                faces=cv_mesh.faces,
                process=False,
            )
        except Exception as e:
            print(f"[WARN] failed to build mesh {segid}: {e}")
            continue

        # One fetched mesh may back several nuclei that share this root id -> write each.
        if download_nucleus:
            targets = [os.path.join(target_dir, f"{segid}.h5")]
        else:
            targets = [os.path.join(target_dir, f"{segid}_{nid}.h5")
                       for nid in seg_ids_with_nuc_key[int(segid)]]

        for output_path in targets:
            try:
                if verbose:
                    print(f"Downloading {output_path}")
                trimesh_io.write_mesh_h5(
                    output_path,
                    mesh.vertices,
                    mesh.faces.flatten(),
                    link_edges=mesh.link_edges,
                    draco=False,
                    overwrite=True,
                )
                n_success += 1
            except Exception as e:
                print(f"[WARN] failed to write {output_path}: {e}")

    return n_success

def download_meshes_wrapper(args):
    return download_meshes(*args)

def chunked_dict(d, n):
    items = list(d.items())
    for i in range(0, len(items), n):
        yield dict(items[i:i+n])

def load_config():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, default="configs/fafb.yaml", help="Path to YAML config")
    parser.add_argument("--download_nucleus", action="store_true", help="Download nucleus meshes from segmentation.")
    args = parser.parse_args()
    
    with open(args.config, "r") as f:
        cfg = yaml.safe_load(f)
    return cfg, args

if __name__ == "__main__":

    cfg, args = load_config()

    if args.download_nucleus:
        target_dir = cfg["meshes"]["nucleus_meshes_path"]
    else:
        target_dir = cfg["meshes"]["path"]

    # Read cloudvolume
    if args.download_nucleus:
        SEG_VOL_PATH = cfg["nucleus_segmentation"]["path"]
    else:
        SEG_VOL_PATH = cfg["segmentation"]["path"]

    # Nucleus table dataframe path
    SOMA_TABLE_PATH = cfg["soma_table_path"]
    nucleus_id_col_name = cfg["soma_table_nucleusid_colname"]
    root_id_col_name = cfg["soma_table_rootid_colname"]

    N = cfg["meshes"]["chunk_size"]
    cpus = cfg["meshes"]["cpus"]

    os.makedirs(target_dir, exist_ok=True)

    print("="*65)
    print("      MESH DOWNLOADER: Segmentation -> Mesh HDF5")
    print("="*65)
    print(f"[CONFIG] Target Dir:   {target_dir}")
    print(f"[CONFIG] Source Table: {os.path.basename(SOMA_TABLE_PATH)}")
    print(f"[CONFIG] Parallelism:  {cpus} workers, Chunk Size {N}")
    print(f"[CONFIG] Download Source: {SEG_VOL_PATH}")
    print("-" * 65)

    print(f"[INFO] Loading soma table...")
    soma_v1a_with_cell_info = pd.read_parquet(SOMA_TABLE_PATH)
    print(f"[INFO] Found {len(soma_v1a_with_cell_info)} potential nuclei.")

    print(f"[INFO] Checking for existing meshes in target directory...")
    seg_ids_with_nuc_key = {}

    # Pre-scan the directory ONCE into a set for O(1) lookups
    existing_files = set(os.listdir(target_dir))

    # Vectorize file path key creation or use efficient zip iteration
    rids = soma_v1a_with_cell_info[root_id_col_name].values
    nids = soma_v1a_with_cell_info[nucleus_id_col_name].values

    # Process logic efficiently based on args.download_nucleus
    # seg_ids_with_nuc_key: seg/root id -> list of nucleus ids that still need a file
    # (a root id can back multiple nuclei -> fetch its mesh once, write one file per nucleus).
    if args.download_nucleus:
        for nid in tqdm(nids, desc="Filtering"):
            filename = f"{nid}.h5"
            if filename not in existing_files:
                seg_ids_with_nuc_key.setdefault(nid, []).append(nid)
    else:
        for rid, nid in tqdm(zip(rids, nids), total=len(rids), desc="Filtering"):
            filename = f"{rid}_{nid}.h5"
            if filename not in existing_files:
                seg_ids_with_nuc_key.setdefault(rid, []).append(nid)

    n_fetch = len(seg_ids_with_nuc_key)                                     # unique segments to fetch
    total_to_download = sum(len(v) for v in seg_ids_with_nuc_key.values())  # files to write
    print(f"[INFO] Meshes to download: {total_to_download} files from {n_fetch} unique segments")
    
    if total_to_download == 0:
        print("[DONE] All meshes already exist. Exiting.")
        sys.exit(0)

    # Split dictionary in chunks of size N
    par_args_list = [[chunk_dict, target_dir, args.download_nucleus] for chunk_dict in chunked_dict(seg_ids_with_nuc_key, N)]
    print(f"[INFO] Created {len(par_args_list)} work chunks of size {N}.")
    print("-" * 65)

    print(f"[RUN] Starting download pool...")
    with multiprocessing.Pool(processes=cpus) as pool:
        results = list(tqdm(
            pool.imap_unordered(download_meshes_wrapper, par_args_list),
            total=len(par_args_list),
            desc="Downloading Chunks"
        ))

    # Success count reported by the workers (meshes actually written this run)
    n_downloaded = sum(r for r in results if isinstance(r, int))

    # Authoritative check: how many of the intended files now exist on disk
    files_after = set(os.listdir(target_dir))
    if args.download_nucleus:
        verified = sum(1 for nid in seg_ids_with_nuc_key if f"{nid}.h5" in files_after)
    else:
        verified = sum(1 for rid, nids in seg_ids_with_nuc_key.items()
                       for nid in nids if f"{rid}_{nid}.h5" in files_after)
    missing = total_to_download - verified

    print("="*65)
    print(f"[DONE] Attempted (to download):   {total_to_download}")
    print(f"[DONE] Downloaded (workers):      {n_downloaded}")
    print(f"[DONE] Verified on disk:          {verified}  ({verified/total_to_download*100:.1f}%)")
    print(f"[DONE] Missing (failed/no mesh):  {missing}")
    print("="*65)
