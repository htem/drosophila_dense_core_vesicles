#!/usr/bin/env python3
"""Rich x bottom-decile BANC cell-type pairs matched on acquisition AND crowding (negative tier N1
for encoder training). Writes data/derived/dcv_appearance/ssl_matched_type_pairs.parquet.

    python3 python/process/build_matched_type_pairs.py
    python3 python/process/build_matched_type_pairs.py --manifest-glob '<scratch>/crops/banc/manifest_*.parquet'

Why match on crowding: DCV-rich vs bottom-decile types differ in density by construction, and at
the pixel level density is local crowding (detections per crop field), which alone separates
them almost perfectly. Unmatched, N1 would teach the encoder to count discs, and crowding is
biology so it would also survive the cross-dataset readout.
Match rule: same `region` (optic lobe excluded: unbalanced and annotation-gapped), same dominant
`side`, |dz| <= dz_max, |d crowding| <= dcrowd_max. Crowding = log10 detections/neuron by default,
or the measured mean `n_neighbours` from crop manifests with --manifest-glob (preferred once crops
exist). The density gap cannot be closed (it defines the classes); residual gaps are printed.
"""

from __future__ import annotations

import argparse
import glob
import sys

import numpy as np
import pandas as pd

LABELS = "data/derived/dcv_appearance/ssl_labels_banc.parquet"
OUT = "data/derived/dcv_appearance/ssl_matched_type_pairs.parquet"
EXCLUDE_REGION_SUBSTR = ("optic",)


def type_table(labels: pd.DataFrame, crowd_by_neuron: pd.Series | None) -> pd.DataFrame:
    """Per-cell-type summary (region, side, z, density, crowding, rich/poor flags)."""
    lab = labels.copy()
    if crowd_by_neuron is not None:
        lab["crowding"] = lab["nucleus_id"].map(crowd_by_neuron)
        n_missing = int(lab["crowding"].isna().sum())
        if n_missing:
            print(f"[matched] {n_missing:,} of {len(lab):,} neurons have no measured "
                  "n_neighbours (not extracted); they fall back to log10_detections for "
                  "those rows only.", file=sys.stderr)
            lab["crowding"] = lab["crowding"].fillna(lab["log10_detections"])
        crowd_label = "log10 mean n_neighbours (MEASURED)"
        lab["crowding"] = np.log10(np.maximum(lab["crowding"].to_numpy(float), 0.1) + 1.0)
    else:
        lab["crowding"] = lab["log10_detections"]
        crowd_label = "log10 detections/neuron (proxy)"

    dens = "banc_soma_dcv_density"
    agg = lab.groupby("cell_type").agg(
        n_neurons=("nucleus_id", "size"),
        region=("region", lambda s: s.mode().iat[0] if len(s.mode()) else "NA"),
        side=("side", lambda s: s.mode().iat[0] if len(s.mode()) else "NA"),
        soma_z_nm=("soma_z_nm", "median"),
        density=(dens, "median"),
        crowding=("crowding", "median"),
        is_rich=("is_rich", "max"),
        is_bottom_decile=("is_bottom_decile", "max"),
    ).reset_index()
    agg["log_density"] = np.log10(np.maximum(agg["density"].to_numpy(float), 1e-12))
    agg.attrs["crowd_label"] = crowd_label
    return agg


def build(labels_path: str, out_path: str, dz_max_um: float, dcrowd_max: float,
          min_neurons: int, manifest_glob: str | None, seed: int) -> pd.DataFrame:
    """Greedy-match rich to poor types, print matched vs unmatched gaps, write the pairs."""
    labels = pd.read_parquet(labels_path)

    crowd = None
    if manifest_glob:
        files = sorted(glob.glob(manifest_glob))
        if not files:
            raise SystemExit(
                f"--manifest-glob {manifest_glob!r} matched nothing. Omit the flag to match "
                "on the log10 detections-per-neuron proxy instead -- do NOT fall through to "
                "an unmatched table, which is what makes N1 a crowding contrast."
            )
        mf = pd.concat([pd.read_parquet(f, columns=["nucleus_id", "n_neighbours"])
                        for f in files], ignore_index=True)
        crowd = mf.groupby("nucleus_id")["n_neighbours"].mean()
        print(f"[matched] measured crowding from {len(files)} manifests, "
              f"{len(crowd):,} neurons")

    t = type_table(labels, crowd)
    t = t[t["n_neurons"] >= min_neurons]
    keep = ~t["region"].astype(str).str.lower().str.contains("|".join(EXCLUDE_REGION_SUBSTR))
    print(f"[matched] excluding {int((~keep).sum())} optic-lobe types "
          "(17 rich vs 56 poor plus a known left-annotation gap: the stratum that drives "
          "the region confound)")
    t = t[keep]

    rich = t[t["is_rich"]].reset_index(drop=True)
    poor = t[t["is_bottom_decile"] & ~t["is_rich"]].reset_index(drop=True)
    print(f"[matched] {len(rich)} rich x {len(poor)} bottom-decile candidate types "
          f"(matching on {t.attrs['crowd_label']})")
    if not len(rich) or not len(poor):
        raise SystemExit("no rich or no bottom-decile types survive the filters")

    # -- the unmatched contrast, so the reader can see what matching bought -----------------
    raw_dz = float(np.median(np.abs(
        rich["soma_z_nm"].to_numpy()[:, None] - poor["soma_z_nm"].to_numpy()[None, :]
    )) / 1000.0)
    raw_dc = float(np.median(np.abs(
        rich["crowding"].to_numpy()[:, None] - poor["crowding"].to_numpy()[None, :]
    )))
    raw_dd = float(np.median(np.abs(
        rich["log_density"].to_numpy()[:, None] - poor["log_density"].to_numpy()[None, :]
    )))

    rng = np.random.default_rng(seed)
    used_poor: dict[str, int] = {}
    rows = []
    order = rng.permutation(len(rich))
    for i in order:
        r = rich.iloc[int(i)]
        cand = poor[(poor["region"] == r["region"]) & (poor["side"] == r["side"])]
        if not len(cand):
            continue
        dz = np.abs(cand["soma_z_nm"].to_numpy() - r["soma_z_nm"]) / 1000.0
        dc = np.abs(cand["crowding"].to_numpy() - r["crowding"])
        ok = (dz <= dz_max_um) & (dc <= dcrowd_max)
        if not ok.any():
            continue
        # Greedy nearest neighbour in the crowding-then-depth metric, preferring poor types
        # not yet spent so one convenient partner cannot serve fifty rich types.
        cost = (dc / max(dcrowd_max, 1e-9)) ** 2 + (dz / max(dz_max_um, 1e-9)) ** 2
        reuse = np.array([used_poor.get(ct, 0) for ct in cand["cell_type"]], float)
        cost = np.where(ok, cost + 0.5 * reuse, np.inf)
        j = int(np.argmin(cost))
        p = cand.iloc[j]
        used_poor[p["cell_type"]] = used_poor.get(p["cell_type"], 0) + 1
        rows.append(dict(
            type_rich=r["cell_type"], type_poor=p["cell_type"],
            region=r["region"], side=r["side"],
            dz_um=float((r["soma_z_nm"] - p["soma_z_nm"]) / 1000.0),
            dlog_density=float(r["log_density"] - p["log_density"]),
            dcrowding=float(r["crowding"] - p["crowding"]),
            n_neurons_rich=int(r["n_neurons"]), n_neurons_poor=int(p["n_neurons"]),
        ))

    if not rows:
        raise SystemExit(
            f"no rich x poor pair satisfies |dz| <= {dz_max_um} um AND |dcrowding| <= "
            f"{dcrowd_max}. Tier N1 would be EMPTY, and it is 24 of 64 blocks in every "
            "batch. Loosen --dcrowd-max and say so on the figure -- do not leave the "
            "tolerance unsatisfiable and let the tier silently never fire."
        )
    out = pd.DataFrame(rows)
    out = out.astype({"dz_um": "float32", "dlog_density": "float32",
                      "dcrowding": "float32", "n_neurons_rich": "int32",
                      "n_neurons_poor": "int32"})
    out.to_parquet(out_path, index=False)

    print("")
    print("================= N1 MATCHING REPORT =================")
    print(f"  pairs written            : {len(out):,}  "
          f"({out['type_rich'].nunique()} rich, {out['type_poor'].nunique()} poor types)")
    print(f"  |dz|        unmatched     : {raw_dz:6.2f} um   matched: "
          f"{out['dz_um'].abs().median():6.2f} um")
    print(f"  |dcrowding| unmatched     : {raw_dc:6.3f} log10  matched: "
          f"{out['dcrowding'].abs().median():6.3f} log10  "
          f"({10 ** float(out['dcrowding'].abs().median()):.2f}x)")
    print(f"  |dlog density| unmatched  : {raw_dd:6.3f} log10  matched: "
          f"{out['dlog_density'].abs().median():6.3f} log10  "
          f"({10 ** float(out['dlog_density'].abs().median()):.2f}x)")
    print("")
    print("  PUT THE MATCHED CROWDING GAP ON THE FIGURE. It is the residual the model can")
    print("  still exploit, and readout (a) is only a peptide result to the extent it is")
    print("  small. The density gap cannot be closed -- rich and poor are 3.63x apart by")
    print("  definition -- which is exactly why the matching is on crowding.")
    print("======================================================")
    print(f"[matched] wrote {out_path}")
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--labels", default=LABELS)
    p.add_argument("--out", default=OUT)
    p.add_argument("--dz-max-um", type=float, default=15.0)
    p.add_argument("--dcrowd-max", type=float, default=0.30,
                   help="max |d log10 crowding|; 0.30 == a 2x crowding contrast")
    p.add_argument("--min-neurons", type=int, default=2)
    p.add_argument("--manifest-glob", default=None,
                   help="use MEASURED n_neighbours from the crop manifests instead of the "
                        "detections-per-neuron proxy; rebuild the table after extraction")
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args(argv)
    build(args.labels, args.out, args.dz_max_um, args.dcrowd_max, args.min_neurons,
          args.manifest_glob, args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
