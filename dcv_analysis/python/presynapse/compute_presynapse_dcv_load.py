#!/usr/bin/env python3
"""Per-presynapse DCV load for FAFB neurons of DCV-rich cell types.

For every output synapse of every neuron in the figure-6 segregation set
(data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv), compute a continuous
"DCV load":

    load_lambda(synapse i) = sum over the neuron's OWN vesicles j of
                             exp(-d_ij / lambda)

with d_ij the 3D euclidean distance in nm, for lambda in
{100, 250, 500, 1000, 2000} nm. This replaces the binary "own DCV within
200 nm" call with a graded quantity: a synapse buried in a vesicle cloud
scores high, a synapse with one vesicle 190 nm away scores low but non-zero.

The neighbour search is truncated at 10,000 nm: negligible for lambda <= 1000 nm
(everything quoted), but load_2000 is a LOWER BOUND (many distant vesicles can still
sum to a real share) and should not carry a claim on its own.

Inputs (FAFB v783, FlyWire frame, nm; synapses and vesicles share the frame):
  data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv  -- the neuron ids (DCV-rich types)
  data/fafb/fafb_783_synapses.parquet             -- output synapses
  cell-DCV detections via python/common/cell_dcv_source.py (v2 parquet by default, v1 feather)
  data/fafb/fafb_783_meta.feather                 -- partner cell types

Outputs:
  data/fafb/fafb_783_presyn_dcv_load.parquet            per-synapse cache
                                                        (gitignored, regenerable)
  data/fafb/fafb_783_presyn_load_by_compartment.csv     per (pre, pre_label)
  data/fafb/fafb_783_presyn_load_by_connection.parquet  per (pre, partner type,
                                                        axon/dendrite)
  data/fafb/fafb_783_presyn_load_by_neuropil.csv        per (pre, neuropil,
                                                        axon/dendrite)
  data/fafb/fafb_783_dcv_presyn_distance_calibration.csv  d_nn histogram
  data/fafb/fafb_783_dcv_presyn_load_summary.json         run + sanity summary

Run from the repo root:
  python3 python/presynapse/compute_presynapse_dcv_load.py [--force]

If the per-synapse parquet already exists the expensive geometry pass is
skipped and only the aggregates are rebuilt; pass --force to recompute.

POPULATION MODE (--population --scratch-dir DIR): every FAFB neuron with >= 20 axon- AND
>= 20 dendrite-labelled output synapses and >= 5 own DCV detections. The DCV floor matters: a
neuron with almost no vesicles would otherwise look like it has a "DCV-free dendrite". Only d_nn
and load_250 are computed (truncation 3,000 nm; truncated mass < 6e-6 per vesicle). The vesicle
table is streamed ONCE into 64 on-disk buckets (neuron index % 64), then processed bucket by
bucket with resumable checkpoints; no per-synapse table is kept. Outputs:
  data/fafb/fafb_783_presyn_load_by_compartment_all.csv
  data/fafb/fafb_783_presyn_load_by_neuropil_all.csv
  data/derived/presynapse/fafb_783_dcv_presyn_load_summary_all.json

IO: the synapse parquet supports predicate pushdown, so filtered reads are cheap; the v1 vesicle
feather does not, so every filtered read is a full scan -- hence one streaming pass, keeping only
rows for the wanted ids.
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import argparse
import json
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as pads
import pyarrow.ipc as ipc
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

# ---------------------------------------------------------------- parameters

SEGREGATION_CSV = "data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv"
SYNAPSE_PARQUET = "data/fafb/fafb_783_synapses.parquet"
# Cell-DCV table resolved by python/common/cell_dcv_source.py (v2 parquet only), despite the name DCV_FEATHER.
import time as _time
from common import cell_dcv_source as _cds
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check
DCV_FEATHER = _cds.path()
DCV_IS_V2 = _cds.version() == "v2"
META_FEATHER = "data/fafb/fafb_783_meta.feather"

OUT_PER_SYNAPSE = "data/fafb/fafb_783_presyn_dcv_load.parquet"
OUT_BY_COMPARTMENT = "data/fafb/fafb_783_presyn_load_by_compartment.csv"
OUT_BY_CONNECTION = "data/fafb/fafb_783_presyn_load_by_connection.parquet"
OUT_BY_NEUROPIL = "data/fafb/fafb_783_presyn_load_by_neuropil.csv"
OUT_CALIBRATION = "data/fafb/fafb_783_dcv_presyn_distance_calibration.csv"
OUT_SUMMARY_JSON = "data/fafb/fafb_783_dcv_presyn_load_summary.json"

LAMBDAS_NM = [100, 250, 500, 1000, 2000]
# Neighbour-search truncation; negligible for lambda <= 1000, load_2000 is a lower bound.
TRUNCATION_RADIUS_NM = 10_000.0
BINARY_CALL_RADIUS_NM = 200.0  # the binary "own DCV within 200 nm" call
MIN_DCV_PER_NEURON = 5         # below this a KD-tree load is meaningless: skip
NEURON_CHUNK_SIZE = 500        # per-chunk compute + progress reporting
SYNAPSE_BLOCK_SIZE = 4096      # bounds the flat (synapse, vesicle) pair arrays
SPEARMAN_SAMPLE_N = 200_000
RNG_SEED = 20260821

# ---- population mode ("--population") parameters ---------------------------
POP_OUT_BY_COMPARTMENT = "data/fafb/fafb_783_presyn_load_by_compartment_all.csv"
POP_OUT_BY_NEUROPIL = "data/fafb/fafb_783_presyn_load_by_neuropil_all.csv"
POP_OUT_SUMMARY_JSON = "data/derived/presynapse/fafb_783_dcv_presyn_load_summary_all.json"
POP_MIN_SYN_PER_COMPARTMENT = 20   # >= 20 axon AND >= 20 dendrite outputs
POP_N_BUCKETS = 64
POP_LAMBDAS_NM = [250]             # d_nn + load_250 only; see module docstring
# 3,000 nm cutoff for load_250: truncated mass < exp(-12) ~ 6e-6 per vesicle
POP_TRUNCATION_RADIUS_NM = 3_000.0
POP_BUCKET_FLUSH_ROWS = 500_000    # per-bucket write buffer during the scan
DCV_FLOOR_STATEMENT = (
    f"Neurons with < {MIN_DCV_PER_NEURON} own DCV detections are EXCLUDED. "
    "This floor is load-bearing: a neuron with almost no vesicles anywhere "
    "would otherwise manufacture a false 'DCV-free dendrite'.")


def log(message):
    """Timestamped progress line, flushed so a background run is watchable."""
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


# ------------------------------------------------- step 1: the neuron set

def load_neuron_set():
    """The 3,928 DCV-rich-type neurons, ids read AS STRINGS.

    18-digit root ids lose precision as floats and every join then misses.
    """
    seg = pd.read_csv(SEGREGATION_CSV, dtype={"id": str})
    ids = seg["id"]
    assert ids.is_unique, "segregation csv ids are expected to be unique"
    log(f"neuron set: {len(ids)} ids from {SEGREGATION_CSV}")
    return ids.tolist(), seg


# ------------------------------------------------- step 2: output synapses

def load_output_synapses(neuron_ids):
    """All output synapses of the neuron set, via parquet predicate pushdown.

    One filtered read of the whole set (~2.95M of 55.6M rows) -- the parquet
    reader skips row groups, so this never loads the full file. Each row is
    one (pre, post) synaptic contact; connector_id in this export is unused
    (all zero), so no deduplication is needed.
    """
    dataset = pads.dataset(pinned_input(SYNAPSE_PARQUET))
    table = dataset.to_table(
        filter=pc.field("pre").isin(neuron_ids),
        columns=["pre", "post", "x", "y", "z", "pre_label", "neuropil"],
    )
    synapses = table.to_pandas()
    log(f"output synapses pulled: {len(synapses):,} rows")
    return synapses


# ------------------------------------------------- step 3: own-DCV coordinates

def stream_dcv_coordinates(neuron_ids):
    """One streaming pass over the cell-DCV table -> {root_id (str): (n, 3) float32 nm array}.

    Each batch (v1 record batch / v2 row group) is filtered with index_in against the id set,
    so only kept vesicles are held in memory. x/y/z are cast to float (v1 stores strings).
    """
    # The reader follows the model: v1 is Arrow IPC, v2 is parquet. The id value set must use the
    # table's string type (v1 large_string, v2 string): index_in against the wrong type matches
    # NOTHING, silently.
    _is_v2 = DCV_IS_V2
    kept_idx_parts, kept_xyz_parts = [], []
    t0 = time.time()
    if _is_v2:
        import pyarrow.parquet as _pq
        _pf = _pq.ParquetFile(DCV_FEATHER)
        n_batches = _pf.metadata.num_row_groups
        id_array = pa.array(neuron_ids, type=pa.string())
        _get = lambda i: _pf.read_row_group(i, columns=["root_783", "x", "y", "z"])
    else:
        _source = pa.memory_map(DCV_FEATHER)
        _reader = ipc.open_file(_source)
        n_batches = _reader.num_record_batches
        id_array = pa.array(neuron_ids, type=pa.large_string())
        _get = _reader.get_batch
    if True:
        for batch_i in range(n_batches):
            batch = _get(batch_i)
            # index into the neuron-id list, null where the vesicle belongs to
            # a neuron outside our set -- the batch-level filter
            root_index = pc.index_in(batch.column("root_783"), value_set=id_array)
            keep_mask = pc.is_valid(root_index)
            if pc.sum(keep_mask).as_py() == 0:
                continue
            kept = batch.filter(keep_mask)
            kept_idx_parts.append(
                pc.index_in(kept.column("root_783"), value_set=id_array)
                .cast(pa.int32()).to_numpy(zero_copy_only=False))
            xyz = np.column_stack([
                kept.column(axis).cast(pa.float64()).to_numpy(zero_copy_only=False)
                for axis in ("x", "y", "z")]).astype(np.float32)
            kept_xyz_parts.append(xyz)
            if (batch_i + 1) % 200 == 0:
                kept_so_far = sum(len(p) for p in kept_idx_parts)
                log(f"  dcv scan: batch {batch_i + 1}/{n_batches}, "
                    f"kept {kept_so_far:,} vesicles, {time.time() - t0:.0f}s")
    if not _is_v2:
        _source.close()
    if not kept_idx_parts:
        raise SystemExit(
            "dcv scan kept ZERO vesicles. With a correct model and id set this cannot happen, so "
            "suspect the id TYPE: `index_in` against the wrong arrow string type matches nothing "
            "and returns quietly. v1 stores root_783 as large_string, v2 as string.")

    root_index = np.concatenate(kept_idx_parts)
    xyz = np.concatenate(kept_xyz_parts)
    log(f"dcv scan done: {len(root_index):,} vesicles kept for "
        f"{len(np.unique(root_index)):,} neurons in {time.time() - t0:.0f}s")

    # group vesicles by neuron: one stable sort, then slice by boundaries
    order = np.argsort(root_index, kind="stable")
    root_index, xyz = root_index[order], xyz[order]
    boundaries = np.searchsorted(root_index, np.arange(len(neuron_ids) + 1))
    dcv_by_neuron = {}
    for i, neuron_id in enumerate(neuron_ids):
        lo, hi = boundaries[i], boundaries[i + 1]
        if hi > lo:
            dcv_by_neuron[neuron_id] = xyz[lo:hi]
    return dcv_by_neuron


# ------------------------------------------------- step 4: per-neuron geometry

def compute_loads_for_neuron(synapse_xyz, dcv_xyz,
                             lambdas=LAMBDAS_NM,
                             truncation_radius_nm=TRUNCATION_RADIUS_NM):
    """d_nn and the exponential loads for one neuron's output synapses.

    Synapses are processed in blocks so the flat (synapse, vesicle) pair
    arrays stay bounded even for neurons with dense vesicle clouds.
    `lambdas` / `truncation_radius_nm` default to the rich-set values; the
    population mode passes [250] and 3,000 nm (see module docstring).
    d_nn itself is an untruncated exact nearest-neighbour distance either way.
    """
    tree = cKDTree(dcv_xyz)
    n_syn = len(synapse_xyz)
    d_nn = np.empty(n_syn, dtype=np.float32)
    loads = np.zeros((n_syn, len(lambdas)), dtype=np.float32)

    for block_start in range(0, n_syn, SYNAPSE_BLOCK_SIZE):
        block = synapse_xyz[block_start:block_start + SYNAPSE_BLOCK_SIZE]
        block_slice = slice(block_start, block_start + len(block))
        d_nn[block_slice] = tree.query(block, k=1, workers=-1)[0]

        neighbour_lists = tree.query_ball_point(
            block, r=truncation_radius_nm, workers=-1)
        lengths = np.fromiter((len(l) for l in neighbour_lists),
                              dtype=np.int64, count=len(block))
        if lengths.sum() == 0:
            continue  # loads stay 0: no vesicle within the truncation radius
        flat_index = np.concatenate(
            [np.asarray(l, dtype=np.int64) for l in neighbour_lists if l])
        pair_distances = np.linalg.norm(
            dcv_xyz[flat_index].astype(np.float64)
            - np.repeat(block, lengths, axis=0), axis=1)

        # segment-sum exp(-d/lambda) back onto synapses. reduceat over the
        # starts of NON-EMPTY segments is exact: empty segments occupy no
        # elements, so consecutive non-empty starts still bound each segment.
        starts = np.concatenate([[0], np.cumsum(lengths)[:-1]])
        non_empty = lengths > 0
        for lam_i, lam in enumerate(lambdas):
            kernel = np.exp(-pair_distances / lam)
            block_loads = np.zeros(len(block), dtype=np.float32)
            block_loads[non_empty] = np.add.reduceat(kernel, starts[non_empty])
            loads[block_slice, lam_i] = block_loads

    return d_nn, loads


def run_geometry_pass(neuron_ids, synapses, dcv_by_neuron):
    """Chunked per-neuron loop; returns the per-synapse frame + skip counts."""
    synapse_groups = dict(iter(synapses.groupby("pre", sort=False)))

    skipped_few_dcv, skipped_no_synapses, n_no_dcv_at_all = [], [], 0
    result_parts = []
    t0 = time.time()
    for chunk_start in range(0, len(neuron_ids), NEURON_CHUNK_SIZE):
        chunk_ids = neuron_ids[chunk_start:chunk_start + NEURON_CHUNK_SIZE]
        for neuron_id in chunk_ids:
            dcv_xyz = dcv_by_neuron.get(neuron_id)
            if dcv_xyz is None:
                n_no_dcv_at_all += 1
            if dcv_xyz is None or len(dcv_xyz) < MIN_DCV_PER_NEURON:
                skipped_few_dcv.append(neuron_id)
                continue
            neuron_synapses = synapse_groups.get(neuron_id)
            if neuron_synapses is None or len(neuron_synapses) == 0:
                skipped_no_synapses.append(neuron_id)
                continue
            synapse_xyz = neuron_synapses[["x", "y", "z"]].to_numpy(np.float64)
            d_nn, loads = compute_loads_for_neuron(synapse_xyz, dcv_xyz)
            part = neuron_synapses.copy()
            part["d_nn"] = d_nn
            for lam_i, lam in enumerate(LAMBDAS_NM):
                part[f"load_{lam}"] = loads[:, lam_i]
            part["n_dcv"] = np.int32(len(dcv_xyz))
            result_parts.append(part)
        log(f"  geometry: {min(chunk_start + NEURON_CHUNK_SIZE, len(neuron_ids))}"
            f"/{len(neuron_ids)} neurons, {time.time() - t0:.0f}s")

    # loud accounting: a silently absent neuron looks like a processed one downstream
    if skipped_few_dcv:
        print(f"\n*** WARNING: SKIPPED {len(skipped_few_dcv)} of "
              f"{len(neuron_ids)} neurons with < {MIN_DCV_PER_NEURON} own DCV "
              f"detections ({n_no_dcv_at_all} of them had ZERO detections in "
              f"{DCV_FEATHER}). Their synapses carry NO load values and are "
              f"ABSENT from every output of this script. ***\n", flush=True)
    if skipped_no_synapses:
        print(f"*** WARNING: {len(skipped_no_synapses)} neurons had enough "
              f"DCVs but ZERO output synapses in {SYNAPSE_PARQUET}; they too "
              f"are absent from the outputs. ***\n", flush=True)

    per_synapse = pd.concat(result_parts, ignore_index=True)
    return per_synapse, skipped_few_dcv, skipped_no_synapses


# ------------------------------------------------- step 5: aggregates

def build_aggregates(per_synapse, segregation, neuron_ids,
                     skipped_few_dcv, skipped_no_synapses):
    """The committed aggregate tables, calibration histogram and summary JSON."""
    rng = np.random.default_rng(RNG_SEED)
    binary_call = (per_synapse["d_nn"] <= BINARY_CALL_RADIUS_NM)

    # ---- B: per (pre, pre_label) ------------------------------------------
    load_cols = [f"load_{lam}" for lam in LAMBDAS_NM]
    by_compartment = (
        per_synapse
        .assign(within_200nm=binary_call)
        .groupby(["pre", "pre_label"], observed=True)
        .agg(n_syn=("d_nn", "size"),
             n_dcv=("n_dcv", "first"),
             median_d_nn=("d_nn", "median"),
             frac_within_200nm=("within_200nm", "mean"),
             **{f"median_{c}": (c, "median") for c in load_cols})
        .reset_index())
    by_compartment.to_csv(OUT_BY_COMPARTMENT, index=False)
    log(f"wrote {OUT_BY_COMPARTMENT}: {len(by_compartment):,} rows")

    # ---- axon/dendrite subset used by C, D and the calibration ------------
    # C, D and the calibration keep only axon and dendrite synapses (dropping primary neurite
    # etc.); dropped synapses and any neurons lost entirely are reported.
    is_ax_de = per_synapse["pre_label"].isin(["axon", "dendrite"])
    dropped = per_synapse.loc[~is_ax_de, "pre_label"].value_counts()
    print(f"compartment subset for the by-connection / by-neuropil / "
          f"calibration outputs keeps axon+dendrite only; dropped "
          f"{int((~is_ax_de).sum()):,} synapses by pre_label: "
          f"{dropped.to_dict()}", flush=True)
    neurons_lost = (set(per_synapse["pre"].unique())
                    - set(per_synapse.loc[is_ax_de, "pre"].unique()))
    if neurons_lost:
        print(f"*** WARNING: {len(neurons_lost)} neuron(s) have NO axon- or "
              f"dendrite-labeled output synapse at all and are therefore "
              f"ABSENT from {OUT_BY_CONNECTION}, {OUT_BY_NEUROPIL} and the "
              f"calibration histogram (they remain in the per-synapse cache "
              f"and in {OUT_BY_COMPARTMENT}): {sorted(neurons_lost)} ***\n",
              flush=True)
    ax_de = per_synapse[is_ax_de].copy()
    ax_de["pos200"] = ax_de["d_nn"] <= BINARY_CALL_RADIUS_NM

    # ---- C: per (pre, partner cell type, compartment) ---------------------
    with pa.memory_map(META_FEATHER) as source:
        meta = ipc.open_file(source).read_all().select(
            ["fafb_783_id", "cell_type"]).to_pandas()
    meta["fafb_783_id"] = meta["fafb_783_id"].astype(str)  # ids as strings, always
    type_of = meta.set_index("fafb_783_id")["cell_type"]

    ax_de["partner_cell_type"] = ax_de["post"].map(type_of)
    untyped = ax_de["partner_cell_type"].isna() | (ax_de["partner_cell_type"] == "")
    print(f"partner typing: {int(untyped.sum()):,} of {len(ax_de):,} "
          f"axon/dendrite synapses go to untyped partners and are dropped "
          f"from the by-connection aggregate (kept everywhere else).",
          flush=True)
    typed = ax_de[~untyped]
    pre_type_of = segregation.set_index("id")["cell_type"]
    by_connection = (
        typed
        .groupby(["pre", "partner_cell_type", "pre_label"], observed=True)
        .agg(n=("d_nn", "size"),
             n_pos200=("pos200", "sum"),
             median_load_250=("load_250", "median"),
             median_load_500=("load_500", "median"),
             median_load_1000=("load_1000", "median"),
             # mean = "total load per connection / synapse count", used by
             # the figure-3 partner-load analysis; medians also kept.
             mean_load_250=("load_250", "mean"),
             mean_load_500=("load_500", "mean"),
             mean_load_1000=("load_1000", "mean"))
        .reset_index()
        .rename(columns={"pre_label": "compartment"}))
    by_connection.insert(1, "pre_cell_type",
                         by_connection["pre"].map(pre_type_of))
    pq.write_table(pa.Table.from_pandas(by_connection, preserve_index=False),
                   OUT_BY_CONNECTION)
    log(f"wrote {OUT_BY_CONNECTION}: {len(by_connection):,} rows")

    # ---- D: per (pre, neuropil, compartment) ------------------------------
    by_neuropil = (
        ax_de
        .groupby(["pre", "neuropil", "pre_label"], observed=True)
        .agg(n=("d_nn", "size"),
             n_pos200=("pos200", "sum"),
             median_load_250=("load_250", "median"),
             median_load_500=("load_500", "median"),
             median_load_1000=("load_1000", "median"))
        .reset_index()
        .rename(columns={"pre_label": "compartment"}))
    by_neuropil.to_csv(OUT_BY_NEUROPIL, index=False)
    log(f"wrote {OUT_BY_NEUROPIL}: {len(by_neuropil):,} rows")

    # ---- E: d_nn calibration histogram ------------------------------------
    # log-spaced bins from 10 nm to 100 um; d_nn below/above the range is
    # clipped into the end bins so every synapse is counted exactly once
    bin_edges = np.logspace(1, 5, 81)
    calibration_rows = []
    for compartment, group in ax_de.groupby("pre_label", observed=True):
        clipped = np.clip(group["d_nn"].to_numpy(),
                          bin_edges[0], np.nextafter(bin_edges[-1], 0))
        counts, _ = np.histogram(clipped, bins=bin_edges)
        calibration_rows.append(pd.DataFrame({
            "compartment": compartment,
            "bin_lo": bin_edges[:-1], "bin_hi": bin_edges[1:],
            "count": counts}))
    pd.concat(calibration_rows, ignore_index=True).to_csv(
        OUT_CALIBRATION, index=False)
    log(f"wrote {OUT_CALIBRATION}")

    # ---- sanity 1: frac_within_200nm vs the cached f_dcv -------------------
    # The cached f_dcv used typed strong partners only, so exact equality is not expected, but
    # rho <= 0.9 means something is wrong: stop.
    per_neuron_frac = (
        per_synapse.assign(within=binary_call)
        .groupby("pre")["within"].mean())
    joined = (segregation.set_index("id")["f_dcv"]
              .to_frame().join(per_neuron_frac.rename("frac_new"), how="inner")
              .dropna())
    frac_rho = float(spearmanr(joined["f_dcv"], joined["frac_new"]).statistic)
    frac_mad = float((joined["f_dcv"] - joined["frac_new"]).abs().median())
    print(f"SANITY frac_within_200nm vs cached f_dcv: n = {len(joined):,}, "
          f"Spearman rho = {frac_rho:.4f}, median |diff| = {frac_mad:.4f}",
          flush=True)
    if frac_rho <= 0.9:
        # First suspect a model mismatch: if the segregation cache was built on the other
        # cell-DCV model (v2 finds more vesicles, so f_dcv shifts), disagreement is expected.
        import os as _os
        _cache = SEGREGATION_CSV
        _age = ("absent" if not _os.path.exists(_cache) else
                _time.strftime("%Y-%m-%d %H:%M", _time.localtime(_os.path.getmtime(_cache))))
        raise RuntimeError(
            f"frac_within_200nm disagrees with the cached f_dcv "
            f"(rho = {frac_rho:.3f} <= 0.9).\n"
            f"FIRST: this script ran on cell DCV {_cds.version()}, and the cached f_dcv comes from "
            f"{_cache}\n(last written {_age}). If that cache predates the v1->v2 swap, the "
            f"disagreement is EXPECTED and neither pipeline is wrong -- rebuild the segregation "
            f"cache on the same model and re-run.\n"
            f"ONLY IF BOTH ARE ON THE SAME MODEL is one of the two pipelines wrong; investigate "
            f"before using any output of this script.")

    # ---- sanity 2: load vs binary call, per lambda -------------------------
    sample_index = rng.choice(len(per_synapse),
                              size=min(SPEARMAN_SAMPLE_N, len(per_synapse)),
                              replace=False)
    binary_sample = binary_call.to_numpy()[sample_index].astype(np.float64)
    load_vs_binary = {}
    for lam in LAMBDAS_NM:
        rho = float(spearmanr(
            per_synapse[f"load_{lam}"].to_numpy()[sample_index],
            binary_sample).statistic)
        load_vs_binary[f"load_{lam}"] = round(rho, 4)
        print(f"SANITY Spearman load_{lam} vs binary(d_nn<=200): {rho:.4f}",
              flush=True)
    if all(rho >= 0.95 for rho in load_vs_binary.values()):
        print("NOTE: every lambda correlates >= 0.95 with the binary call -- "
              "the continuous load may add little information.", flush=True)

    # ---- summary JSON ------------------------------------------------------
    quartiles = {}
    median_load_by_compartment = {}
    for compartment, group in ax_de.groupby("pre_label", observed=True):
        quartiles[compartment] = [round(float(q), 1) for q in
                                  np.percentile(group["d_nn"], [25, 50, 75])]
        median_load_by_compartment[compartment] = {
            f"load_{lam}": float(group[f"load_{lam}"].median())
            for lam in LAMBDAS_NM}
    summary = {
        "n_neurons_in_set": len(neuron_ids),
        "n_neurons_processed": int(per_synapse["pre"].nunique()),
        "n_neurons_skipped_few_dcv": len(skipped_few_dcv),
        "min_dcv_per_neuron": MIN_DCV_PER_NEURON,
        "n_neurons_skipped_no_output_synapses": len(skipped_no_synapses),
        "n_synapses": int(len(per_synapse)),
        "lambdas_nm": LAMBDAS_NM,
        "truncation_radius_nm": TRUNCATION_RADIUS_NM,
        "spearman_load_vs_binary_200k_sample": load_vs_binary,
        "frac_synapses_load_below_0p01": {
            f"load_{lam}": round(float((per_synapse[f"load_{lam}"] < 0.01).mean()), 4)
            for lam in LAMBDAS_NM},
        "median_load_by_compartment": median_load_by_compartment,
        "d_nn_quartiles_nm_by_compartment": quartiles,
        "n_synapses_axon_or_dendrite": int(len(ax_de)),
        "n_neurons_absent_from_compartment_outputs": len(neurons_lost),
        "sanity_frac200_vs_cached_f_dcv": {
            "n_neurons": len(joined),
            "spearman_rho": round(frac_rho, 4),
            "median_abs_diff": round(frac_mad, 4)},
    }
    with open(OUT_SUMMARY_JSON, "w") as handle:
        json.dump(summary, handle, indent=2)
    log(f"wrote {OUT_SUMMARY_JSON}")
    return summary


# ------------------------------------------------- population mode

def load_population_neuron_set():
    """Every neuron with >= 20 axon AND >= 20 dendrite output synapses.

    One column-pruned scan of the synapse parquet (pre, pre_label only),
    counted with an arrow group_by. Ids stay STRINGS throughout (hard repo
    rule: 18-digit root ids corrupt silently as floats). Returns a sorted
    list for a deterministic neuron -> bucket assignment across resumes.
    """
    table = pads.dataset(pinned_input(SYNAPSE_PARQUET)).to_table(columns=["pre", "pre_label"])
    counts = (table.group_by(["pre", "pre_label"])
              .aggregate([([], "count_all")]).to_pandas())
    del table
    wide = (counts[counts["pre_label"].isin(["axon", "dendrite"])]
            .pivot_table(index="pre", columns="pre_label",
                         values="count_all", fill_value=0, aggfunc="sum"))
    paired = wide[(wide.get("axon", 0) >= POP_MIN_SYN_PER_COMPARTMENT)
                  & (wide.get("dendrite", 0) >= POP_MIN_SYN_PER_COMPARTMENT)]
    neuron_ids = sorted(paired.index.astype(str))
    log(f"population set: {len(neuron_ids):,} neurons with >= "
        f"{POP_MIN_SYN_PER_COMPARTMENT} axon AND >= "
        f"{POP_MIN_SYN_PER_COMPARTMENT} dendrite output synapses")
    return neuron_ids


def bucket_population_vesicles(neuron_ids, bucket_dir):
    """ONE streaming pass over the cell-DCV table into POP_N_BUCKETS parquet buckets.

    Kept vesicles go to bucket neuron_index % POP_N_BUCKETS (neuron_ids is sorted, so this is
    deterministic across resumes), stored as int32 index + float32 xyz. A done-marker records a
    digest of the id list, so resuming against a different set fails loudly.
    """
    import hashlib
    import os
    os.makedirs(bucket_dir, exist_ok=True)
    id_digest = hashlib.md5("\n".join(neuron_ids).encode()).hexdigest()
    done_marker = os.path.join(bucket_dir, "_BUCKETS_DONE.json")
    if os.path.exists(done_marker):
        with open(done_marker) as handle:
            done = json.load(handle)
        if done["id_digest"] == id_digest:
            log(f"vesicle buckets already built ({done['n_vesicles_kept']:,} "
                f"vesicles); skipping the feather scan")
            return
        raise RuntimeError(
            f"{done_marker} exists but was built for a DIFFERENT neuron set "
            f"(digest {done['id_digest']} != {id_digest}). Delete "
            f"{bucket_dir} and rerun.")
    # a marker-less directory with bucket files means a scan died mid-write:
    # the writers were mid-stream, so start the whole scan over
    stale = [f for f in os.listdir(bucket_dir) if f.startswith("bucket_")]
    if stale:
        print(f"*** WARNING: {len(stale)} bucket files without a done-marker "
              f"(previous scan crashed mid-write); rebuilding all buckets "
              f"from scratch ***", flush=True)
        for name in stale:
            os.remove(os.path.join(bucket_dir, name))

    # id string type must match the table (v1 large_string, v2 string), or nothing matches
    id_array = pa.array(neuron_ids, type=pa.string() if DCV_IS_V2 else pa.large_string())
    schema = pa.schema([("neuron_index", pa.int32()),
                        ("x", pa.float32()), ("y", pa.float32()),
                        ("z", pa.float32())])
    writers = [pq.ParquetWriter(
        os.path.join(bucket_dir, f"bucket_{b:02d}.parquet"), schema)
        for b in range(POP_N_BUCKETS)]
    buffers = [[] for _ in range(POP_N_BUCKETS)]  # lists of (idx, xyz) parts
    buffered_rows = [0] * POP_N_BUCKETS
    kept_total = 0

    def flush(bucket):
        """Write one bucket's buffered rows and clear its buffer."""
        idx = np.concatenate([p[0] for p in buffers[bucket]])
        xyz = np.concatenate([p[1] for p in buffers[bucket]])
        writers[bucket].write_table(pa.table(
            {"neuron_index": idx, "x": xyz[:, 0], "y": xyz[:, 1],
             "z": xyz[:, 2]}, schema=schema))
        buffers[bucket].clear()
        buffered_rows[bucket] = 0

    t0 = time.time()
    # same model-following reader as stream_dcv_coordinates
    if DCV_IS_V2:
        import pyarrow.parquet as _pq2
        _pf2 = _pq2.ParquetFile(DCV_FEATHER)
        n_batches = _pf2.metadata.num_row_groups
        _get2 = lambda i: _pf2.read_row_group(i, columns=["root_783", "x", "y", "z"])
        _src2 = None
    else:
        _src2 = pa.memory_map(DCV_FEATHER)
        _rd2 = ipc.open_file(_src2)
        n_batches = _rd2.num_record_batches
        _get2 = _rd2.get_batch
    if True:
        for batch_i in range(n_batches):
            batch = _get2(batch_i)
            root_index = pc.index_in(batch.column("root_783"),
                                     value_set=id_array)
            keep_mask = pc.is_valid(root_index)
            if pc.sum(keep_mask).as_py() == 0:
                continue
            kept = batch.filter(keep_mask)
            idx = (pc.index_in(kept.column("root_783"), value_set=id_array)
                   .cast(pa.int32()).to_numpy(zero_copy_only=False))
            xyz = np.column_stack([
                kept.column(axis).cast(pa.float64())
                .to_numpy(zero_copy_only=False)
                for axis in ("x", "y", "z")]).astype(np.float32)
            kept_total += len(idx)
            bucket_of = idx % POP_N_BUCKETS
            for bucket in np.unique(bucket_of):
                in_bucket = bucket_of == bucket
                buffers[bucket].append((idx[in_bucket], xyz[in_bucket]))
                buffered_rows[bucket] += int(in_bucket.sum())
                if buffered_rows[bucket] >= POP_BUCKET_FLUSH_ROWS:
                    flush(bucket)
            if (batch_i + 1) % 200 == 0:
                log(f"  bucket scan: batch {batch_i + 1}/{n_batches}, kept "
                    f"{kept_total:,} vesicles, {time.time() - t0:.0f}s")
    for bucket in range(POP_N_BUCKETS):
        if buffered_rows[bucket]:
            flush(bucket)
        writers[bucket].close()
    with open(done_marker, "w") as handle:
        json.dump({"id_digest": id_digest, "n_neurons": len(neuron_ids),
                   "n_buckets": POP_N_BUCKETS,
                   "n_vesicles_kept": kept_total,
                   "scan_seconds": round(time.time() - t0, 1)}, handle)
    log(f"bucket scan done: {kept_total:,} vesicles kept into "
        f"{POP_N_BUCKETS} buckets in {time.time() - t0:.0f}s")


def process_population_bucket(bucket, neuron_ids, bucket_dir, ckpt_dir):
    """Geometry + aggregation for one bucket; writes checkpoint files.

    Loads the bucket's vesicles, pulls its neurons' axon/dendrite output
    synapses from the parquet (predicate pushdown makes this an ~seconds
    read, unlike the feather), runs the KD-tree per neuron exactly as the
    rich-set path does, and aggregates STRAIGHT to per-(pre, pre_label) and
    per-(pre, neuropil, pre_label) tables -- no per-synapse rows are kept.
    Checkpoints are written atomically (tmp + rename), so a bucket either
    exists completely or not at all.
    """
    import os
    ckpt_comp = os.path.join(ckpt_dir, f"bucket_{bucket:02d}_compartment.parquet")
    ckpt_neuro = os.path.join(ckpt_dir, f"bucket_{bucket:02d}_neuropil.parquet")
    ckpt_meta = os.path.join(ckpt_dir, f"bucket_{bucket:02d}_meta.json")
    if all(os.path.exists(p) for p in (ckpt_comp, ckpt_neuro, ckpt_meta)):
        with open(ckpt_meta) as handle:
            return json.load(handle)

    t0 = time.time()
    roster_index = np.arange(bucket, len(neuron_ids), POP_N_BUCKETS)
    roster_ids = [neuron_ids[i] for i in roster_index]

    # vesicles: sort by neuron index once, slice per neuron by searchsorted
    vesicles = pq.read_table(
        os.path.join(bucket_dir, f"bucket_{bucket:02d}.parquet"))
    v_idx = vesicles.column("neuron_index").to_numpy()
    v_xyz = np.column_stack([vesicles.column(a).to_numpy()
                             for a in ("x", "y", "z")])
    order = np.argsort(v_idx, kind="stable")
    v_idx, v_xyz = v_idx[order], v_xyz[order]

    synapses = pads.dataset(pinned_input(SYNAPSE_PARQUET)).to_table(
        filter=(pc.field("pre").isin(roster_ids)
                & pc.field("pre_label").isin(["axon", "dendrite"])),
        columns=["pre", "x", "y", "z", "pre_label", "neuropil"]).to_pandas()
    synapse_groups = dict(iter(synapses.groupby("pre", sort=False)))

    parts = []
    skipped_few_dcv = 0
    n_zero_dcv = 0
    for i, neuron_id in zip(roster_index, roster_ids):
        lo = np.searchsorted(v_idx, i, side="left")
        hi = np.searchsorted(v_idx, i, side="right")
        n_dcv = hi - lo
        if n_dcv == 0:
            n_zero_dcv += 1
        if n_dcv < MIN_DCV_PER_NEURON:
            skipped_few_dcv += 1
            continue
        neuron_synapses = synapse_groups.get(neuron_id)
        if neuron_synapses is None or len(neuron_synapses) == 0:
            continue  # impossible by construction (>= 20 + >= 20), but guard
        synapse_xyz = neuron_synapses[["x", "y", "z"]].to_numpy(np.float64)
        d_nn, loads = compute_loads_for_neuron(
            synapse_xyz, v_xyz[lo:hi], lambdas=POP_LAMBDAS_NM,
            truncation_radius_nm=POP_TRUNCATION_RADIUS_NM)
        part = neuron_synapses[["pre", "pre_label", "neuropil"]].copy()
        part["d_nn"] = d_nn
        part["load_250"] = loads[:, 0]
        part["n_dcv"] = np.int32(n_dcv)
        parts.append(part)

    if parts:
        per_synapse = pd.concat(parts, ignore_index=True)
        per_synapse["within_200nm"] = (
            per_synapse["d_nn"] <= BINARY_CALL_RADIUS_NM)
        # medians in float64: averaging the two middle float32 values in float32 can be off by
        # 1 ulp (see population_sanity_check)
        per_synapse["d_nn"] = per_synapse["d_nn"].astype("float64")
        per_synapse["load_250"] = per_synapse["load_250"].astype("float64")
        by_compartment = (
            per_synapse
            .groupby(["pre", "pre_label"], observed=True)
            .agg(n_syn=("d_nn", "size"),
                 n_dcv=("n_dcv", "first"),
                 median_d_nn=("d_nn", "median"),
                 frac_within_200nm=("within_200nm", "mean"),
                 median_load_250=("load_250", "median"))
            .reset_index())
        by_neuropil = (
            per_synapse
            .groupby(["pre", "neuropil", "pre_label"], observed=True)
            .agg(n=("d_nn", "size"),
                 n_pos200=("within_200nm", "sum"),
                 median_load_250=("load_250", "median"))
            .reset_index()
            .rename(columns={"pre_label": "compartment"}))
        pooled = {
            comp: {"n": int(g["n_syn"].sum()),
                   "n_pos200": int(round((g["frac_within_200nm"]
                                          * g["n_syn"]).sum()))}
            for comp, g in by_compartment.groupby("pre_label")}
        n_synapses = int(len(per_synapse))
        n_processed = int(per_synapse["pre"].nunique())
    else:  # a bucket whose every neuron fell under the DCV floor
        by_compartment = pd.DataFrame(columns=[
            "pre", "pre_label", "n_syn", "n_dcv", "median_d_nn",
            "frac_within_200nm", "median_load_250"])
        by_neuropil = pd.DataFrame(columns=[
            "pre", "neuropil", "compartment", "n", "n_pos200",
            "median_load_250"])
        pooled, n_synapses, n_processed = {}, 0, 0

    for frame, path in ((by_compartment, ckpt_comp), (by_neuropil, ckpt_neuro)):
        pq.write_table(pa.Table.from_pandas(frame, preserve_index=False),
                       path + ".tmp")
        os.replace(path + ".tmp", path)
    meta = {"bucket": bucket, "n_neurons_in_bucket": len(roster_ids),
            "n_neurons_processed": n_processed,
            "n_skipped_few_dcv": skipped_few_dcv,
            "n_zero_dcv": n_zero_dcv, "n_synapses": n_synapses,
            "pooled_by_compartment": pooled,
            "seconds": round(time.time() - t0, 1)}
    with open(ckpt_meta + ".tmp", "w") as handle:
        json.dump(meta, handle)
    os.replace(ckpt_meta + ".tmp", ckpt_meta)
    return meta


def population_sanity_check(by_compartment):
    """The population run must agree with the rich-set run on shared neurons.

    Same coordinates and KD-tree, so values must match: frac_within_200nm (ratio of integer
    counts) to 1e-6 absolute; median_d_nn to 1 float32 ulp relative, because the rich-set run
    averages the two middle float32 values in float32 and this run in float64. That is the
    tightest bound float32 storage allows, not a widened tolerance. Outside it: raise.
    """
    existing = pd.read_csv(OUT_BY_COMPARTMENT, dtype={"pre": str})
    existing = existing[existing["pre_label"].isin(["axon", "dendrite"])]
    joined = by_compartment.merge(
        existing, on=["pre", "pre_label"], suffixes=("_new", "_old"),
        how="inner")
    if len(joined) == 0:
        raise RuntimeError("sanity join against the rich-set by-compartment "
                           "csv matched ZERO rows -- id dtype mismatch?")
    frac_abs = float((joined["frac_within_200nm_new"]
                      - joined["frac_within_200nm_old"]).abs().max())
    d_nn_abs = float((joined["median_d_nn_new"]
                      - joined["median_d_nn_old"]).abs().max())
    d_nn_rel = float(((joined["median_d_nn_new"] - joined["median_d_nn_old"])
                      .abs() / joined["median_d_nn_old"]).max())
    n_d_nn_exact = int((joined["median_d_nn_new"].astype(np.float32)
                        == joined["median_d_nn_old"].astype(np.float32)).sum())
    float32_ulp_rel = float(np.finfo(np.float32).eps)  # 1.19e-7
    print(f"SANITY vs rich-set run: {len(joined):,} shared (pre, pre_label) "
          f"rows; max |diff| frac_within_200nm = {frac_abs:.3g} (tol 1e-6); "
          f"median_d_nn max |diff| = {d_nn_abs:.3g} nm, max relative = "
          f"{d_nn_rel:.3g} (tol {float32_ulp_rel:.3g} = 1 float32 ulp), "
          f"bit-identical at float32 on {n_d_nn_exact:,}/{len(joined):,} rows",
          flush=True)
    if frac_abs > 1e-6 or d_nn_rel > float32_ulp_rel:
        raise RuntimeError(
            f"population run DISAGREES with the rich-set run on shared "
            f"neurons (frac_within_200nm max abs {frac_abs:.3g}; median_d_nn "
            f"max rel {d_nn_rel:.3g}). Same coordinates, same tree -- these "
            f"are deterministic beyond float32 storage. INVESTIGATE before "
            f"using any output of this run.")
    return {"n_shared_rows": int(len(joined)),
            "frac_within_200nm_max_abs_diff": frac_abs,
            "median_d_nn_max_abs_diff_nm": d_nn_abs,
            "median_d_nn_max_rel_diff": d_nn_rel,
            "median_d_nn_float32_bit_identical_rows": n_d_nn_exact,
            "median_d_nn_tolerance_rel": float32_ulp_rel,
            "tolerance_note": (
                "median_d_nn is limited by the float32 storage of d_nn shared "
                "by both pipelines; the per-synapse d_nn multisets were "
                "verified bit-identical against the rich-set cache")}


def run_population_mode(scratch_dir):
    """The full paired-population pipeline; resumable at bucket granularity."""
    import os
    t_start = time.time()
    print(DCV_FLOOR_STATEMENT, flush=True)
    bucket_dir = os.path.join(scratch_dir, "dcv_pop_buckets")
    ckpt_dir = os.path.join(scratch_dir, "dcv_pop_checkpoints")
    os.makedirs(ckpt_dir, exist_ok=True)

    neuron_ids = load_population_neuron_set()
    bucket_population_vesicles(neuron_ids, bucket_dir)

    metas = []
    for bucket in range(POP_N_BUCKETS):
        meta = process_population_bucket(bucket, neuron_ids,
                                         bucket_dir, ckpt_dir)
        metas.append(meta)
        log(f"bucket {bucket + 1}/{POP_N_BUCKETS}: "
            f"{meta['n_neurons_processed']}/{meta['n_neurons_in_bucket']} "
            f"neurons, {meta['n_synapses']:,} synapses, "
            f"{meta['seconds']:.0f}s")

    by_compartment = pd.concat(
        [pq.read_table(os.path.join(
            ckpt_dir, f"bucket_{b:02d}_compartment.parquet")).to_pandas()
         for b in range(POP_N_BUCKETS)], ignore_index=True).sort_values(
        ["pre", "pre_label"], ignore_index=True)
    by_neuropil = pd.concat(
        [pq.read_table(os.path.join(
            ckpt_dir, f"bucket_{b:02d}_neuropil.parquet")).to_pandas()
         for b in range(POP_N_BUCKETS)], ignore_index=True).sort_values(
        ["pre", "neuropil", "compartment"], ignore_index=True)

    # %.9g round-trips the float32 inputs without printing float64 noise
    by_compartment.to_csv(POP_OUT_BY_COMPARTMENT, index=False,
                          float_format="%.9g")
    log(f"wrote {POP_OUT_BY_COMPARTMENT}: {len(by_compartment):,} rows, "
        f"{os.path.getsize(POP_OUT_BY_COMPARTMENT) / 1e6:.1f} MB")
    by_neuropil.to_csv(POP_OUT_BY_NEUROPIL, index=False,
                       float_format="%.9g")
    neuropil_mb = os.path.getsize(POP_OUT_BY_NEUROPIL) / 1e6
    log(f"wrote {POP_OUT_BY_NEUROPIL}: {len(by_neuropil):,} rows, "
        f"{neuropil_mb:.1f} MB")
    if neuropil_mb > 40:
        print(f"*** WARNING: {POP_OUT_BY_NEUROPIL} is {neuropil_mb:.1f} MB, "
              f"approaching the 50 MB repo hard limit ***", flush=True)

    # NULL-neuropil synapses drop out of the neuropil table (for a few neurons, all of them);
    # report the loss
    n_syn_compartment = int(by_compartment["n_syn"].sum())
    n_syn_neuropil = int(by_neuropil["n"].sum())
    neurons_lost_to_null_neuropil = sorted(
        set(by_compartment["pre"]) - set(by_neuropil["pre"]))
    null_neuropil = {
        "n_synapses_dropped": n_syn_compartment - n_syn_neuropil,
        "frac_synapses_dropped": round(
            (n_syn_compartment - n_syn_neuropil) / n_syn_compartment, 5),
        "n_neurons_absent_from_neuropil_table":
            len(neurons_lost_to_null_neuropil)}
    print(f"*** WARNING: {null_neuropil['n_synapses_dropped']:,} of "
          f"{n_syn_compartment:,} synapses "
          f"({100 * null_neuropil['frac_synapses_dropped']:.2f}%) have a NULL "
          f"neuropil and are ABSENT from {POP_OUT_BY_NEUROPIL} (they are "
          f"present in {POP_OUT_BY_COMPARTMENT}). For "
          f"{len(neurons_lost_to_null_neuropil)} neurons that is EVERY "
          f"axon/dendrite synapse, so those neurons have no row in the "
          f"neuropil table at all. ***\n", flush=True)

    sanity = population_sanity_check(by_compartment)

    # pooled fraction is exact (from per-bucket counts); the pooled median of
    # load_250 is NOT recoverable from aggregates, so the per-compartment
    # summary reports the median ACROSS NEURONS of each neuron's median
    pooled = {}
    for meta in metas:
        for comp, d in meta["pooled_by_compartment"].items():
            entry = pooled.setdefault(comp, {"n": 0, "n_pos200": 0})
            entry["n"] += d["n"]
            entry["n_pos200"] += d["n_pos200"]
    summary_by_compartment = {}
    for comp, group in by_compartment.groupby("pre_label"):
        summary_by_compartment[comp] = {
            "n_neuron_rows": int(len(group)),
            "n_synapses": pooled[comp]["n"],
            "pooled_frac_within_200nm": round(
                pooled[comp]["n_pos200"] / pooled[comp]["n"], 5),
            "median_across_neurons_of_frac_within_200nm": round(
                float(group["frac_within_200nm"].median()), 5),
            "median_across_neurons_of_median_d_nn_nm": round(
                float(group["median_d_nn"].median()), 1),
            "median_across_neurons_of_median_load_250": round(
                float(group["median_load_250"].median()), 5)}

    n_processed = int(by_compartment["pre"].nunique())
    n_skipped = sum(m["n_skipped_few_dcv"] for m in metas)
    n_zero = sum(m["n_zero_dcv"] for m in metas)
    summary = {
        "mode": "population",
        "population_rule": (
            f">= {POP_MIN_SYN_PER_COMPARTMENT} axon-labelled AND >= "
            f"{POP_MIN_SYN_PER_COMPARTMENT} dendrite-labelled output "
            f"synapses in {SYNAPSE_PARQUET}"),
        "dcv_floor": {"min_dcv_per_neuron": MIN_DCV_PER_NEURON,
                      "statement": DCV_FLOOR_STATEMENT},
        "n_neurons_in_set": len(neuron_ids),
        "n_neurons_processed": n_processed,
        "n_neurons_skipped_few_dcv": n_skipped,
        "n_neurons_with_zero_dcv": n_zero,
        "n_synapses": int(sum(m["n_synapses"] for m in metas)),
        "lambdas_nm": POP_LAMBDAS_NM,
        "lambdas_note": ("load_250 only; scale-robustness across lambdas "
                         "was established on the DCV-rich set "
                         "(fafb_783_dcv_presyn_load_summary.json)"),
        "truncation_radius_nm": POP_TRUNCATION_RADIUS_NM,
        "truncation_note": ("truncated mass < exp(-12) ~ 6e-6 per vesicle "
                            "at lambda = 250: negligible"),
        "by_compartment": summary_by_compartment,
        "null_neuropil_accounting": null_neuropil,
        "sanity_vs_rich_set_run": sanity,
        # this invocation's wall-clock is small on a resume; true cost is the per-bucket sum
        "runtime_seconds_this_invocation": round(time.time() - t_start, 1),
        "geometry_seconds_all_buckets": round(
            sum(m["seconds"] for m in metas), 1),
        "resumed_from_checkpoints": bool(
            (time.time() - t_start) < sum(m["seconds"] for m in metas)),
    }
    with open(POP_OUT_SUMMARY_JSON, "w") as handle:
        json.dump(summary, handle, indent=2)
    log(f"wrote {POP_OUT_SUMMARY_JSON}")
    print(f"SKIP ACCOUNTING: {n_skipped} of {len(neuron_ids)} paired neurons "
          f"excluded by the >= {MIN_DCV_PER_NEURON} own-DCV floor "
          f"({n_zero} of them had ZERO detections). {DCV_FLOOR_STATEMENT}",
          flush=True)
    return summary


# ------------------------------------------------- main

def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--force", action="store_true",
                        help="recompute geometry even if the per-synapse "
                             "parquet already exists (rich-set mode only)")
    parser.add_argument("--population", action="store_true",
                        help="run over the FULL paired population (>= 20 "
                             "axon and >= 20 dendrite output synapses) "
                             "instead of the DCV-rich segregation set")
    parser.add_argument("--scratch-dir",
                        help="directory for on-disk vesicle buckets and "
                             "per-bucket checkpoints (required with "
                             "--population; safe to delete after a run)")
    args = parser.parse_args()

    if args.population:
        if not args.scratch_dir:
            parser.error("--population requires --scratch-dir")
        run_population_mode(args.scratch_dir)
        log("done")
        return

    neuron_ids, segregation = load_neuron_set()

    import os
    if os.path.exists(OUT_PER_SYNAPSE) and not args.force:
        # resumability: the geometry pass is the only expensive step, and the
        # per-synapse parquet is its complete product -- rebuild aggregates only
        log(f"{OUT_PER_SYNAPSE} exists; skipping geometry (use --force to redo)")
        per_synapse = pq.read_table(OUT_PER_SYNAPSE).to_pandas()
        # the skip lists are re-derived from who is absent from the parquet
        processed = set(per_synapse["pre"].unique())
        skipped = [i for i in neuron_ids if i not in processed]
        print(f"*** {len(skipped)} neurons absent from cached parquet "
              f"(skipped in the original run) ***", flush=True)
        skipped_few_dcv, skipped_no_synapses = skipped, []
    else:
        synapses = load_output_synapses(neuron_ids)
        dcv_by_neuron = stream_dcv_coordinates(neuron_ids)
        per_synapse, skipped_few_dcv, skipped_no_synapses = run_geometry_pass(
            neuron_ids, synapses, dcv_by_neuron)
        column_order = (["pre", "post", "pre_label", "neuropil",
                         "x", "y", "z", "d_nn"]
                        + [f"load_{lam}" for lam in LAMBDAS_NM] + ["n_dcv"])
        per_synapse = per_synapse[column_order]
        pq.write_table(pa.Table.from_pandas(per_synapse, preserve_index=False),
                       OUT_PER_SYNAPSE)
        size_mb = os.path.getsize(OUT_PER_SYNAPSE) / 1e6
        log(f"wrote {OUT_PER_SYNAPSE}: {len(per_synapse):,} rows, "
            f"{size_mb:.1f} MB (gitignored, regenerable)")

    build_aggregates(per_synapse, segregation, neuron_ids,
                     skipped_few_dcv, skipped_no_synapses)
    log("done")


if __name__ == "__main__":
    main()
