"""Bring KMD's whole-cell map bins off origin/kmd into a table R can read.

Figure 1's two whole-cell maps (cell_dcv_vesicle_map_{fafb,banc}) draw these bins. They come from one
streaming pass over each dataset's v2 whole-cell export on O2 (figures/from_authors/from_kmd/scripts/
cell_stream_fafb.py on origin/kmd): every vesicle once, at its widest section (`is_rep`), in a 3D histogram
of isotropic bins, then the MAXIMUM over the slabs along the viewing axis. The export is 19-20 GB per dataset,
so the laptop cannot re-bin it; the 2D result is 70-80 KB.

Writes data/derived/maps/cell_dcv_map_bins.csv (one row per occupied bin) and cell_dcv_map_totals.csv.
NB cnt.sum() is the sum of per-column MAXIMA, not a detection count (KMD's sidecars printed it as "vesicles",
15,752,499 for FAFB); the real count is the per-root table's n_vesicles, 211,439,033 for FAFB.

    python3 python/process/import_kmd_cell_map_bins.py
"""
import io, subprocess
import numpy as np, pandas as pd

COMMIT = "4ba534000"   # the origin/kmd commit of KMD's figure-1 rebuild; these files last changed before it
DIR = "figures/from_authors/from_kmd/data"


def git_blob(name):
    return io.BytesIO(subprocess.run(["git", "show", f"{COMMIT}:{DIR}/{name}"], check=True,
                                     capture_output=True).stdout)


bins, totals = [], []
for ds in ("fafb", "banc"):
    npz = np.load(git_blob(f"cell_stream_{ds}.npz"))
    cnt, xe, ye = npz["cnt"], npz["xe"], npz["ye"]
    ix, iy = np.nonzero(cnt)
    # bin centres in um, in the export's own axes (y runs ventrally, as in the volume)
    bins.append(pd.DataFrame({"dataset": ds, "x_um": np.round((xe[ix] + xe[ix + 1]) / 2, 3),
                              "y_um": np.round((ye[iy] + ye[iy + 1]) / 2, 3), "n": cnt[ix, iy]}))
    per_root = pd.read_parquet(git_blob(f"cell_stream_{ds}.parquet"))
    totals.append({"dataset": ds, "bin_um": round(float(xe[1] - xe[0]), 4), "n_bins_occupied": len(ix),
                   "n_detections": int(per_root.n_vesicles.sum()), "source_commit": COMMIT})
    print(totals[-1])
pd.concat(bins).to_csv("data/derived/maps/cell_dcv_map_bins.csv", index=False)
pd.DataFrame(totals).to_csv("data/derived/maps/cell_dcv_map_totals.csv", index=False)
