"""Figure 1(d)'s FAFB soma map bins, from the export on GCS, so the map can be redrawn off O2.

Figure 1(c-e) must share one look and (d, e) one window (ASB 2026-11-04). (d) was drawn on O2 from
data/fafb/fafb_783_soma_dcv_map_v2.parquet (O2 script build_soma_map_tables_v2.py), 507 MB and gitignored, and the
asset clipped its bins to the neuropil surface's frame, which cut the optic lobes' soma rind. This applies that
script's rule to the same file (data/sources/data_sources.csv carries the pin's md5, db624339...): KMD's
(nucleus_id, z, label) dedup, then the largest-area section of each (nucleus_id, group_id) gives the vesicle's position.
It stops if the vesicle total differs from data/derived/dcv_appearance/soma_dcv_map.json. Bins are the map's own, 2 um columns
through the brain, nothing clipped; only the 2D table is kept (the export is 6.4 GB).

Writes data/derived/maps/fafb_soma_map_front_bins.csv.

    python3 python/process/import_fafb_soma_map_bins.py
"""
import concurrent.futures as cf, json
import gcsfs, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq

SRC = "gs://brain-and-nerve-cord_exports/dcv/fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet"
COLS = ["nucleus_id", "group_id", "z", "label", "area", "global_x_nm", "global_y_nm"]
BIN_NM = 2000.0
OUT = "data/derived/maps/fafb_soma_map_front_bins.csv"

fs = gcsfs.GCSFileSystem(token="google_default")
n_groups = pq.ParquetFile(fs.open(SRC)).metadata.num_row_groups


def read_group(i):
    # one handle per worker: a gcsfs file object keeps a read position
    with fs.open(SRC) as f:
        return pq.ParquetFile(f).read_row_group(i, columns=COLS)


parts = []
with cf.ThreadPoolExecutor(8) as ex:
    for k, t in enumerate(ex.map(read_group, range(n_groups))):
        parts.append(t)
        if k % 50 == 0:
            print(f"row group {k} of {n_groups}", flush=True)
d = pa.concat_tables(parts).to_pandas()
del parts
print("rows, 2D sections:", len(d), flush=True)
d = d.drop_duplicates(["nucleus_id", "z", "label"])
print("after section dedup:", len(d), flush=True)
d = d.sort_values("area", ascending=False, kind="stable").drop_duplicates(["nucleus_id", "group_id"])
want = json.load(open("data/derived/dcv_appearance/soma_dcv_map.json"))["fafb"]["rows_vesicles"]
if len(d) != want:
    raise SystemExit(f"{len(d)} vesicles, the pin's table has {want}: not the same rule or not the same file")
bx = np.floor(d.global_x_nm.to_numpy() / BIN_NM).astype(int)
by = np.floor(d.global_y_nm.to_numpy() / BIN_NM).astype(int)
b = pd.DataFrame({"bx": bx, "by": by}).value_counts().rename("n").reset_index()
# bin centres in um in the export's own axes (y runs ventrally), the same convention as cell_dcv_map_bins.csv
out = pd.DataFrame({"x_um": (b.bx + 0.5) * BIN_NM / 1000, "y_um": (b.by + 0.5) * BIN_NM / 1000, "n": b.n})
assert out.n.sum() == want
out.sort_values(["x_um", "y_um"]).to_csv(OUT, index=False)
print(f"wrote {OUT}: {len(out)} occupied bins, {int(out.n.sum())} vesicles", flush=True)
