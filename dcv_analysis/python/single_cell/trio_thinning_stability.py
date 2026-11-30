#!/usr/bin/env python3
"""How much the regional trio-rule result moves between binomial thinning draws.

What it computes: for the nerve cord, central brain and optic lobe, each population's share of cells
that pass a rule after thinning to one common depth, and the Spearman correlation of those shares with
the population's connectome DCV-rich fraction. Repeated over independent thinning seeds, it reports the
median, minimum and maximum rho and the median share of cells called. Rules: at least two of amon, Pal2
and 7B2 detected ("trio >=2"), all three ("trio all3"), and amon alone ("amon").

Python because cells, populations and thinning are shared with python/single_cell/three_region_rule_calibration.py,
which this script imports, so the two cannot define a population differently.

Inputs : data/single_cell/percell_machinery_brain_optic.csv.gz
         data/single_cell/cord_percell_scored_genes.csv.gz
         data/derived/single_cell/population_dcv_rich_fraction.csv
         <singlecell_root>/cachero_2026_et_al/VNC.neurons.loom (cord nUMI, if the cord cache has none)
Output : data/derived/single_cell/trio_thinning_stability.csv, only with --write
Run    : python3 python/single_cell/trio_thinning_stability.py [--write] [--percell P] [--cord-cache P] [--targets P]
         Without --write it prints the difference from the committed table and writes nothing. The
         three path options point at other versions of the inputs.
"""
import argparse
import csv
import os

import numpy as np

import three_region_rule_calibration as calibration

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUTPUT = os.path.join(REPO, "data", "derived", "single_cell", "trio_thinning_stability.csv")
N_SEEDS = 30
DEPTH_UMI = 2817      # the paper's common depth
REGIONS = ("nerve cord", "central brain", "optic lobe")
TRIO = ("amon", "Pal2", "7B2")
RULES = {"trio >=2": lambda detected: np.sum([detected[g] for g in TRIO], axis=0) >= 2,
         "trio all3": lambda detected: np.all([detected[g] for g in TRIO], axis=0),
         "amon": lambda detected: detected["amon"]}


def load_region_cells():
    """Return {region: (population_index, observed_rates, {gene: counts}, numi)} for joined cells."""
    targets = calibration.load_targets()
    labels_of, genes_of, numi_of = {}, {}, {}

    labels_of["nerve cord"], genes_of["nerve cord"] = calibration.cord_cells(TRIO)
    numi_of["nerve cord"] = calibration.cord_numi()
    brain_labels, brain_values, _, brain_numi = calibration.brain_optic_cells(TRIO)
    for region in ("central brain", "optic lobe"):
        labels_of[region] = np.array(brain_labels[region])
        genes_of[region] = {g: np.asarray(v, float) for g, v in brain_values[region].items()}
        numi_of[region] = np.asarray(brain_numi[region], float)

    regions = {}
    for region in REGIONS:
        labels = labels_of[region]
        unit_of, unit_target = calibration.resolve(labels, targets.get(region, {}))
        joined = np.array([label in unit_of for label in labels])
        unit_names = sorted(unit_target)
        unit_index = {u: i for i, u in enumerate(unit_names)}
        block = np.array([unit_index[unit_of[label]] for label in labels[joined]])

        # A population needs enough cells for its share to mean anything.
        big_enough = np.bincount(block, minlength=len(unit_names)) >= calibration.MIN_CELLS
        kept = big_enough[block]
        renumber = np.cumsum(big_enough) - 1
        numi = numi_of[region][joined][kept]

        # The caches hold cp10k. Multiplying by nUMI recovers the integer counts that thinning needs.
        counts = {}
        for gene in TRIO:
            raw = genes_of[region][gene][joined][kept] * numi / 1e4
            assert np.max(np.abs(raw - np.rint(raw))) < 1e-3, f"{region}/{gene}: counts are not integers"
            counts[gene] = np.rint(raw).astype(np.int64)
        observed = np.array([unit_target[u][0] for u, big in zip(unit_names, big_enough) if big])
        regions[region] = (renumber[block[kept]], observed, counts, numi)
        print(f"{region}: {int(kept.sum()):,} cells in {int(big_enough.sum())} populations; "
              f"{int((numi >= DEPTH_UMI).sum()):,} clear {DEPTH_UMI} UMI")
    return regions


def stability_rows(regions):
    """Run every thinning seed and summarise each region and rule across the seeds."""
    rhos = {(r, name): [] for r in REGIONS for name in RULES}
    levels = {(r, name): [] for r in REGIONS for name in RULES}
    for seed in range(N_SEEDS):
        rng = np.random.default_rng(seed)
        for region in REGIONS:
            block, observed, counts, numi = regions[region]
            # Thin each gene independently; cells too shallow are excluded, never counted as negative.
            detected, deep_enough = {}, None
            for gene in TRIO:
                thinned, deep_enough = calibration.thin(counts[gene], numi, DEPTH_UMI, rng)
                detected[gene] = thinned > 0
            kept_block = block[deep_enough]
            cell_counts = np.bincount(kept_block, minlength=len(observed)).astype(float)
            has_cells = cell_counts > 0
            for name, rule in RULES.items():
                called = rule(detected)[deep_enough].astype(float)
                share = (np.bincount(kept_block, weights=called, minlength=len(observed))[has_cells]
                         / cell_counts[has_cells])
                rhos[region, name].append(calibration.spearman(share, observed[has_cells]))
                levels[region, name].append(float(called.mean()))
    rows = []
    for region in REGIONS:
        for name in RULES:
            rho_values = np.array(rhos[region, name])
            rows.append({"region": region, "rule": name, "n_seeds": N_SEEDS,
                         "rho_median": round(float(np.median(rho_values)), 4),
                         "rho_min": round(float(rho_values.min()), 4),
                         "rho_max": round(float(rho_values.max()), 4),
                         "level_median": round(float(np.median(levels[region, name])), 5)})
    return rows


def compare_to_committed(rows):
    """Print each row beside the committed one. Thinning seeds differ, so small gaps are draw noise."""
    if not os.path.exists(OUTPUT):
        print("no committed table to compare against")
        return
    committed = {(r["region"], r["rule"]): r for r in csv.DictReader(open(OUTPUT))}
    print("region / rule: committed -> this run (rho median [min, max]; median share called)")
    for row in rows:
        old = committed.get((row["region"], row["rule"]))
        if old is None:
            print(f"  {row['region']} / {row['rule']}: not in the committed table")
            continue
        print(f"  {row['region']:<14s} {row['rule']:<10s} {float(old['rho_median']):+.4f} "
              f"[{float(old['rho_min']):+.4f}, {float(old['rho_max']):+.4f}] {float(old['level_median']):.5f}"
              f" -> {row['rho_median']:+.4f} [{row['rho_min']:+.4f}, {row['rho_max']:+.4f}] "
              f"{row['level_median']:.5f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="replace the committed table")
    parser.add_argument("--percell", default=calibration.PERCELL)
    parser.add_argument("--cord-cache", default=calibration.CORD_CACHE)
    parser.add_argument("--targets", default=calibration.TARGETS)
    args = parser.parse_args()
    calibration.PERCELL = args.percell
    calibration.CORD_CACHE = args.cord_cache
    calibration.TARGETS = args.targets

    rows = stability_rows(load_region_cells())
    compare_to_committed(rows)
    if args.write:
        with open(OUTPUT, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"wrote {OUTPUT}")
    else:
        print("compare only; pass --write to replace the committed table")


if __name__ == "__main__":
    main()
