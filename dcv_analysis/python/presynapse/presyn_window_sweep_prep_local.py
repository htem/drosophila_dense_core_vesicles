#!/usr/bin/env python3
"""presyn_window_sweep_prep_local.py -- laptop stand-in for `Rscript R/process/presyn_pools_measure.R prep fafb`.

WHY THIS EXISTS. The R prep stage streams zstd parquet, and the laptop's R arrow build has no zstd codec
("Support for codec 'zstd' not built"), so the stage cannot run here. This script writes the same two tables
(<work>/fafb_det.parquet: root, x, y, z of the cohort's NP-DCVs; <work>/fafb_pre.parquet: root, x, y, z of the cohort's
presynapse rows; nm, snappy) with the same rule: detections of cohort roots whose group_id is flagged is_np on a cohort
root, and every synapse row with the cohort neuron as `pre`.

WHAT IT IS NOT. On O2 the prep reads the NP-DCV call of settings/np_dcv_source.csv (the triage call,
fig2_step1/flags/detection_np_flag_triage_fafb.parquet). The default here is another call the laptop may hold
(data/fafb/detection_np_flag_fafbcellv2_current.parquet). Anything measured from this script's output is PROVISIONAL and must be labelled with
PWS_NP_CALL (R/process/presyn_window_sweep_measure.R writes it to the `np_call` column); it is for testing the sweep code
and for a first look only. BANC cannot be prepared on the laptop at all (no whole-cell NP-DCV table here).

TO RUN FAFB ON THE NP-DCV CALL HERE: fetch the triage call from the deposit (2.6 GB) and pass it as the second argument,
    python3 python/fetch/fetch_data.py detection_np_flag_triage_fafb.parquet
then label the measurement PWS_NP_CALL=final; R/analysis/presyn_window_sweep.R accepts that label only if the 1,000 nm rows
equal the committed table. data/fafb/swc_cache held 4,702 of the 8,120 measured FAFB neurons on 2026-11-30, so a laptop run
covers a subset unless the missing skeletons are fetched too.

    python3 python/presynapse/presyn_window_sweep_prep_local.py <work_dir> [<np flags parquet>]
"""
import sys
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

COHORT = "data/derived/presynapse/presyn_pools_cohort.csv"
DET = "data/fafb/fafb_783_cell_dcv_v2_detections_all.parquet"
FLAGS = "data/fafb/detection_np_flag_fafbcellv2_current.parquet"
SYN = "data/fafb/fafb_783_synapses.parquet"


def stream(path, cols, id_col, ids, keep=None):
    """Row-group streaming; ids compared as text so an 18-digit id never passes through a double."""
    f = pq.ParquetFile(path)
    out = []
    for i in range(f.metadata.num_row_groups):
        t = f.read_row_group(i, columns=cols)
        t = t.set_column(t.schema.get_field_index(id_col), id_col, pc.cast(t[id_col], pa.string()))
        m = pc.is_in(t[id_col], value_set=ids)
        if keep is not None:
            m = pc.and_(m, keep(t))
        out.append(t.filter(m))
    return pa.concat_tables(out)


def main(work, flags=FLAGS):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    co = pd.read_csv(COHORT, dtype=str)
    ids = pa.array(sorted(co.loc[co.dataset == "fafb", "id"].unique()), type=pa.string())
    print(f"prep fafb (local): {len(ids)} cohort neurons; NP flags {flags}")
    fl = stream(flags, ["root_id", "group_id", "is_np"], "root_id", ids, keep=lambda t: pc.fill_null(t["is_np"], False))
    np_groups = pc.unique(fl["group_id"])
    det = stream(DET, ["group_id", "root_783", "x", "y", "z"], "root_783", ids)
    n_all = det.num_rows
    det = det.filter(pc.is_in(det["group_id"], value_set=np_groups))
    print(f"  FAFB: {n_all:,} detections of cohort roots, {det.num_rows:,} NP on this call "
          f"({100 * det.num_rows / n_all:.1f}%)")
    f64 = lambda c: pc.cast(c, pa.float64())
    det = pa.table({"root": det["root_783"], "x": f64(det["x"]), "y": f64(det["y"]), "z": f64(det["z"])})
    pre = stream(pinned_input(SYN), ["pre", "x", "y", "z"], "pre", ids)
    pre = pa.table({"root": pre["pre"], "x": f64(pre["x"]), "y": f64(pre["y"]), "z": f64(pre["z"])})
    det = det.sort_by("root")
    pre = pre.sort_by("root")
    pq.write_table(det, work / "fafb_det.parquet", compression="snappy")
    pq.write_table(pre, work / "fafb_pre.parquet", compression="snappy")
    print(f"prep fafb: {det.num_rows:,} NP-DCVs on {len(pc.unique(det['root']))} neurons; "
          f"{pre.num_rows:,} presynapse rows on {len(pc.unique(pre['root']))} neurons -> {work}")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
