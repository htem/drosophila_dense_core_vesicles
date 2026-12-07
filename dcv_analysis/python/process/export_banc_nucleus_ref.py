#!/usr/bin/env python3
"""Export BANC nucleus reference points + radii for O2's nucleus normaliser.

Writes data/derived/dcv_appearance/banc_nucleus_ref_export.csv (nucleus_id, root_id, pt_x_nm, pt_y_nm, pt_z_nm, rad_est_nm)
for the union of the bilateral neurons (data/derived/dcv_appearance/bilateral_neuron_labels.csv) and every neuron in
the v4 aggregate (data/derived/dcv_appearance/banc_rootid_dcv_metrics_8nm_v4_07292026_v2.feather).
  * Positions: CAVE `somas_v1a` with `somas_v1b` overrides (datastack brain_and_nerve_cord). Stored in
    voxels at 4 x 4 x 45 nm; requested at desired_resolution=[1,1,1] so caveclient returns nm, and the
    native resolution is asserted.
  * root_id is taken from the INPUT files (v4 preferred), NOT CAVE's pt_root_id: O2 joins on the inputs'
    ids and no materialization reproduces them exactly, so CAVE ids would silently lose neurons at the
    join. CAVE is pinned to materialization 888 and every disagreement is reported.
  * No CAVE table carries a nucleus radius, so rad_est_nm is the equivalent-sphere radius (3V / 4 pi)^(1/3)
    of the public nucleus segmentation mesh (gs://lee-lab_brain-and-nerve-cord-fly-connectome/nuclei/seg_v1,
    trimesh volume; approximate for non-watertight meshes, adequate for a ~0.5 x rad_est sampling sphere).
    Nuclei without a mesh get NA, with a loud warning.

Run from the repo root:  python3 python/process/export_banc_nucleus_ref.py
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.feather as ft

REPO = Path(__file__).resolve().parent.parent.parent
BILATERAL_CSV = REPO / "data/derived/dcv_appearance/bilateral_neuron_labels.csv"
V4_FEATHER = REPO / "data/derived/dcv_appearance/banc_rootid_dcv_metrics_8nm_v4_07292026_v2.feather"
OUT_CSV = REPO / "data/derived/dcv_appearance/banc_nucleus_ref_export.csv"

DATASTACK = "brain_and_nerve_cord"
MATERIALIZATION = 888  # BANC v888 -- the version the input files' root ids belong to
NUCLEUS_SEG = (
    "precomputed://gs://lee-lab_brain-and-nerve-cord-fly-connectome/nuclei/seg_v1"
)
EXPECTED_VOXEL_RES = [4.0, 4.0, 45.0]
# BANC volume extent in nm: seg grid 16384 x 18432 x 7010 at 64 x 64 x 45 nm.
BOUNDS_NM = {"x": 16384 * 64, "y": 18432 * 64, "z": 7010 * 45}
MESH_BATCH = 200


def load_requested_set():
    """Union of the two requested neuron lists, keyed on nucleus_id (character)."""
    bilateral = pd.read_csv(BILATERAL_CSV, dtype=str)
    v4 = ft.read_table(V4_FEATHER, columns=["nucleus_id", "root_id"]).to_pandas()
    # Root ids are 18-digit integers -- ALWAYS character, or joins miss.
    for col in ("nucleus_id", "root_id"):
        v4[col] = v4[col].astype("int64").astype(str)
    v4 = v4.drop_duplicates()  # v4 carries 3 exact duplicate rows

    # v4 first, so where the inputs disagree on a nucleus's root id the v4 id (the key of the metrics
    # table, the main downstream join) is exported
    requested = pd.concat(
        [
            v4.assign(source="v4"),
            bilateral[["nucleus_id", "root_id"]].assign(source="bilateral"),
        ]
    )
    # one row per nucleus, keeping every root id the inputs carried so disagreements can be reported
    requested = (
        requested.groupby("nucleus_id", as_index=False)
        .agg(
            root_id=("root_id", "first"),  # v4's id wins on disagreement
            input_root_ids=("root_id", lambda s: ";".join(sorted(set(s)))),
            sources=("source", lambda s: "+".join(sorted(set(s)))),
        )
    )
    n_input_conflicts = (requested["input_root_ids"].str.contains(";")).sum()
    if n_input_conflicts:
        warnings.warn(
            f"{n_input_conflicts} nuclei have DIFFERENT root ids in the two "
            "input files; exporting the v4 id (KMD's metrics key)"
        )
    print(
        f"Requested: {len(bilateral)} bilateral + {v4['nucleus_id'].nunique()} v4 "
        f"= {len(requested)} unique nuclei"
    )
    return requested


def query_nucleus_tables(nucleus_ids):
    """CAVE somas_v1a with somas_v1b overrides, positions returned in nm."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from common.cave import cave_client

    client = cave_client(DATASTACK)
    if MATERIALIZATION not in client.materialize.get_versions():
        sys.exit(
            f"FATAL: materialization {MATERIALIZATION} no longer available -- "
            "root ids at another version will not match the v888-era inputs."
        )
    ids_int = [int(i) for i in nucleus_ids]

    def query_one(table):
        md = client.materialize.get_table_metadata(table)
        res = md["voxel_resolution"]
        if list(res) != EXPECTED_VOXEL_RES:
            sys.exit(
                f"FATAL: {table} voxel resolution is {res}, expected "
                f"{EXPECTED_VOXEL_RES} -- the nm conversion below would be wrong."
            )
        df = client.materialize.query_table(
            table,
            filter_in_dict={"id": ids_int},
            select_columns=["id", "pt_root_id", "pt_position"],
            split_positions=True,
            desired_resolution=[1, 1, 1],  # caveclient converts voxels -> nm
            materialization_version=MATERIALIZATION,
        )
        df = df.rename(
            columns={
                "id": "nucleus_id",
                "pt_root_id": "cave_root_id",
                "pt_position_x": "pt_x_nm",
                "pt_position_y": "pt_y_nm",
                "pt_position_z": "pt_z_nm",
            }
        )
        for col in ("nucleus_id", "cave_root_id"):
            df[col] = df[col].astype("int64").astype(str)
        return df[["nucleus_id", "cave_root_id", "pt_x_nm", "pt_y_nm", "pt_z_nm"]]

    v1a = query_one("somas_v1a")
    v1b = query_one("somas_v1b")
    print(
        f"CAVE (materialization {MATERIALIZATION}): "
        f"{len(v1a)} rows from somas_v1a, {len(v1b)} corrected in somas_v1b"
    )
    # somas_v1b holds corrected points for nuclei whose v1a centroid fell
    # outside the nucleus/cell segmentation -- prefer it where present.
    corrected = set(v1b["nucleus_id"])
    combined = pd.concat([v1b, v1a[~v1a["nucleus_id"].isin(corrected)]])
    return combined


def estimate_radii(nucleus_ids):
    """Equivalent-sphere radius (nm) from each nucleus segmentation mesh."""
    import trimesh
    from cloudvolume import CloudVolume

    cv = CloudVolume(NUCLEUS_SEG, use_https=False, progress=False, parallel=8)
    radii = {}
    ids = [int(i) for i in nucleus_ids]
    for start in range(0, len(ids), MESH_BATCH):
        batch = ids[start : start + MESH_BATCH]
        try:
            meshes = cv.mesh.get(batch)
        except Exception as exc:  # fetch each singly so one bad id can't sink a batch
            warnings.warn(f"batch mesh fetch failed ({exc}); retrying singly")
            meshes = {}
            for nid in batch:
                try:
                    meshes.update(cv.mesh.get(nid))
                except Exception as exc:   # this nucleus gets a NaN radius below; say which one
                    warnings.warn(f"mesh fetch failed for nucleus {nid} ({exc}); its radius will be NaN")
        for nid in batch:
            mesh = meshes.get(nid)
            if mesh is None or len(mesh.vertices) == 0:
                radii[str(nid)] = np.nan
                continue
            volume = abs(
                trimesh.Trimesh(
                    vertices=mesh.vertices, faces=mesh.faces, process=False
                ).volume
            )  # nm^3; divergence theorem, sign depends on winding
            radii[str(nid)] = (3.0 * volume / (4.0 * np.pi)) ** (1.0 / 3.0)
        done = min(start + MESH_BATCH, len(ids))
        print(f"  radii: {done}/{len(ids)} nuclei", flush=True)
    return radii


def main():
    requested = load_requested_set()

    found = query_nucleus_tables(requested["nucleus_id"])

    # --- Coverage: report, never silently drop -------------------------------
    missing = requested[~requested["nucleus_id"].isin(found["nucleus_id"])]
    print(
        f"Coverage: {len(found)}/{len(requested)} requested nuclei have a CAVE "
        f"nucleus row; {len(missing)} MISSING"
    )
    if len(missing):
        print("Missing nucleus ids (input root ids in brackets):")
        for _, row in missing.iterrows():
            print(f"  {row.nucleus_id} [{row.input_root_ids}] from {row.sources}")

    dup = found[found.duplicated("nucleus_id", keep=False)]
    if len(dup):
        warnings.warn(f"{dup.nucleus_id.nunique()} nucleus ids appear more than once:")
        print(dup.sort_values("nucleus_id"))

    # --- Attach the exported root id (from the inputs) and report where the
    # CAVE id at the pinned materialization disagrees ---------------------------
    found = found.merge(requested, on="nucleus_id")
    disagree = found[
        ~found.apply(lambda r: r.cave_root_id in r.input_root_ids.split(";"), axis=1)
    ]
    print(
        f"Root ids: CAVE (m{MATERIALIZATION}) agrees with the inputs for "
        f"{len(found) - len(disagree)}/{len(found)} nuclei; {len(disagree)} differ "
        "(exported root_id is the INPUT id, so downstream joins cannot miss)"
    )
    if len(disagree):
        print(
            disagree[
                ["nucleus_id", "cave_root_id", "input_root_ids", "sources"]
            ].to_string(index=False)
        )

    # --- Position sanity: inside the BANC volume -----------------------------
    for axis, limit in BOUNDS_NM.items():
        col = f"pt_{axis}_nm"
        bad = found[(found[col] < 0) | (found[col] > limit)]
        if len(bad):
            sys.exit(f"FATAL: {len(bad)} positions outside BANC {axis} in [0, {limit}] nm")
    print(
        "Position bounds OK: "
        + "; ".join(
            f"{a} in [{found[f'pt_{a}_nm'].min():.0f}, {found[f'pt_{a}_nm'].max():.0f}] "
            f"of [0, {lim}] nm"
            for a, lim in BOUNDS_NM.items()
        )
    )

    # --- Radii from nucleus meshes -------------------------------------------
    # radii depend only on nucleus_id, so a complete previous export is reused (printed loudly; delete
    # the CSV to force a recompute)
    radii = None
    if OUT_CSV.exists():
        prev = pd.read_csv(OUT_CSV, dtype={"nucleus_id": str})
        if "rad_est_nm" in prev and set(found["nucleus_id"]) <= set(
            prev.loc[prev["rad_est_nm"].notna(), "nucleus_id"]
        ):
            print(
                f"NOTE: reusing rad_est_nm for all {len(found)} nuclei from the "
                f"existing {OUT_CSV.name} (mesh-derived radii are materialization-"
                "independent). Delete the file to force a mesh recompute."
            )
            radii = dict(zip(prev["nucleus_id"], prev["rad_est_nm"]))
    if radii is None:
        print(f"Estimating radii from nucleus meshes ({len(found)} nuclei)...")
        radii = estimate_radii(found["nucleus_id"])
    found["rad_est_nm"] = found["nucleus_id"].map(radii).round(1)
    n_na = found["rad_est_nm"].isna().sum()
    if n_na:
        warnings.warn(
            f"{n_na} nuclei have NO mesh -- rad_est_nm is NA for them, "
            "falling back from mesh-derived radius to nothing (O2 must handle NA)"
        )
    ok = found["rad_est_nm"].dropna()
    print(
        f"rad_est_nm: n={len(ok)}, median {ok.median():.0f} nm, "
        f"range [{ok.min():.0f}, {ok.max():.0f}] nm"
    )

    found = found.sort_values("nucleus_id")
    for c in ("pt_x_nm", "pt_y_nm", "pt_z_nm"):
        found[c] = found[c].round(1)
    found[["nucleus_id", "root_id", "pt_x_nm", "pt_y_nm", "pt_z_nm", "rad_est_nm"]].to_csv(
        OUT_CSV, index=False
    )
    print(f"Wrote {len(found)} rows to {OUT_CSV}")


if __name__ == "__main__":
    main()
