# Figure 7 and Figure S22: producers, tables, panels

One entry point draws everything: `Rscript R/figures/build_neuromodulation_panels.R`. It builds the 10 main panels
and 7 supplement panels with R/ggplot2 builders and assembles `figures/figure_7/figure_7.{png,pdf}`
and `figures/figure_7/figure_S22.{png,pdf}`. Python is used only upstream, for influence solves.
Convention: `settings/influence_convention.csv` (other sensory channels silenced; pin 0.852; unsigned
operator at gain x1.3416 and tau x3, except where a panel compares against it — see the driver header).

Consolidated 2026-10-13: 861 superseded files (retired signed/unsigned variants, unused panels and
scripts, stale caches; 962 MB) were first moved into an in-repo quarantine folder. With them gone, both
pages rebuilt; the producers re-ran to byte-identical tables once `python/influence/al_neuromod_tables_sil.py`'s schema check
was repointed off a retired table (its first re-run failed on that). The quarantine folder, with its
MANIFEST.txt, was then moved to the system Trash with ASB's approval.

## Run order (python, `environment=dcv`), with what each writes

The `handoff/*.npz` solve caches are intermediate and not committed; every table they feed is.

| step | script | writes | feeds |
|---|---|---|---|
| 1 | `al_neuromod_recompute62.py` (not in this repository (historical; its output is committed)) | `handoff/f6_channels62.npz` | sensory channel map |
| 2 | `python/influence/al_neuromod_sweeps_sil.py` | `handoff/f6_setup22_sil.npz`, `f6_sweeps22_{sil,unsigned_sil}.npz` | AL subnetwork, 22 modulators, gain x tau fields |
| 3 | `python/influence/al_neuromod_sil_unsigned_ladder2.py` | patches the unsigned ladder into `f6_sweeps22_unsigned_sil.npz` | x1.3416 rung |
| 4 | `python/influence/al_neuromod_pin_check.py` | `data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv` | pin 0.852 decision |
| 5 | `python/influence/al_neuromod_signed_gain134_sil.py` | `handoff/f6_sweeps22_signed_gain134_sil.npz` | signed facets of (g) |
| 6 | `python/influence/al_neuromod_tables_sil.py unsigned` | `data/derived/al_neuromod_*_unsigned_sil*.csv` (matrices, odour profiles, ...) | (e), S22 a-c |
| 7 | `python/influence/al_neuromod_rerank_unsigned_sil.py` | `data/derived/influence/al_neuromod_rerank_unsigned_sil.csv` | channel metadata for step 8 |
| 8 | `python/influence/al_neuromod_example_gain.py` | `data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv`, `_category.csv` | (d) |
| 9 | `python/influence/al_neuromod_within_neuron_sil.py` | `data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv` | (f), (g) |
| 10 | `al_neuromod_connectivity.py` (not in this repository (historical; its output is committed)) | `data/derived/influence/al_neuromod_connectivity_segmented.csv` | (c) |
| 11 | `fig7_modulator_class.py` (not in this repository (historical; its output is committed)) | `data/reference/al_modulator_classes.csv` | class colours throughout |
| 12 | `python/influence/neuromod_screen_sil.py` (imports `python/influence/neuromod_screen_unsigned.py`) | `data/derived/influence/neuromod_screen_celltypes_sil.csv` + `handoff/screen_*_sil` | step 13 |
| 13 | `python/influence/neuromod_screen_final_sil.py` | `data/derived/influence/neuromod_screen_final_unsigned_sil.csv`, `..._rejections_unsigned_sil.csv` | FAFB screen: S22 d, `f7sd_distribution_fafb` (unplaced) |
| 13b | `R/analysis/celltype_rich_current.R banc`, then `python/influence/neuromod_screen_banc_sil.py` (imports `neuromod_function_shifts_banc`, `neuromod_cluster_sensory_effector_flow`) | `data/derived/dcv_appearance/banc_celltype_rich_current.csv`, `data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv` | (h), BANC since 2026-10-21 |
| 14 | `python/influence/neuromod_screen_known_peptides.py fafb\|banc` | `data/derived/neuromod_screen_known_peptide_types{,_banc}.csv` | (h) call-outs |
| 15 | `python/influence/neuromod_cluster_flow_unsigned_sil.py` (imports `neuromod_cluster_sensory_effector_flow`, `neuromod_arms`, `neuromod_function_shifts_banc`, `neuromod_function_shifts`) | `data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv` | (i), (j), S22 e-f |
| 16 | `python/influence/neuromod_offpath.py al|banc|screen|summary|examples` (reads steps 7, 13, 15; re-solves the screen per channel) | `data/derived/neuromod_offpath_*.csv` | S22 h |

Shared solver and silencing rule: `python/influence/influence_common.py`.

**Gain axis (ASB decision D1, 2026-10-15).** Every gain in the figure is a ROW rescaling,
a gain on the modulated partners' INPUTS (`D_g @ W` with `W[post, pre]`): the AL arm (step 2, `axis ==
"row"`) always was; the screen (steps 12-13, `influence_common.scale_rows` via `chan_gained`; also
`neuromod_screen_unsigned.gained`) and the BANC cluster arm (step 15, `neuromod_arms.scale_rows`) scaled
COLUMNS (outputs) until 2026-10-15 and were re-run. `scale_cols` survives for the receptor-side `_rcp`
forms and the retired record tables. `D W` and `W D` are similar matrices, so no spectral radius,
critical gain or rejection changes with the axis (checked numerically on lLN2X03, m_NSC_DILP and CSD to
1e-8); only the solved states move, and for a stimulus outside the gained set the row-gain state is the
column-gain state with the gained neurons' own entries multiplied by g. The screen's and cluster arm's
`--rho`/gate records were therefore not re-derived by a new argument, only re-run.

## Panels → builders

| page | panel | asset | builder (file in `R/figures/`) |
|---|---|---|---|
| 6 | a | `f7al_schematic` | `build_f7al_schematic` (`panels_al_neuromodulation.R`) |
| 6 | b | `f7al_equations` | `build_f7al_equations` (`panels_al_neuromodulation.R`) |
| 6 | c | `f7al_connect` | `build_f7al_connectivity` (`panels_al_neuromodulation.R`) |
| 6 | d | `f7al_example` | `build_f7al_example` (`panels_al_modulator_example.R`) |
| 6 | e | `f7al_flavour` | `build_f7al_flavour(knob = "tau")` (`panels_al_modulator_flavour.R`) |
| 6 | f | `f7al_knobs` | `build_f7al_knobs` (`panels_al_neuromodulation.R`) |
| 6 | g | `f7al_departures` | `build_f7al_departure_grid` (`panels_al_neuromodulation.R`) |
| 6 | h | `f7sd_distribution` | `build_f7sd_distribution` (`panels_neuromod_screen_distribution.R`) |
| 6 | i | `f7ce_realloc` | `build_f7ce_realloc` (`panels_neuromod_cluster_effector.R`) |
| 6 | j | `f7st_margin` | `build_f7st_margin` (`panels_neuromod_streams.R`) |
| S22 | a | `f7al_flavour_gain` | `build_f7al_flavour(knob = "gain")` |
| S22 | b | `f7al_matrices` | `build_f7al_mat_tau` (`panels_al_neuromodulation.R`) |
| S22 | c | `f7al_matgain` | `build_f7al_mat_gain` (`panels_al_neuromodulation.R`) |
| S22 | d | `f7sd_rejections` | `build_f7sd_rejections` (`panels_neuromod_screen_distribution.R`) |
| S22 | e | `f7ce_effector` | `build_f7ce_effector` (`panels_neuromod_cluster_effector.R`) |
| S22 | f | `f7al_example_snpf` | `build_f7al_example(arm = "sNPF_orns")` (`panels_al_modulator_example.R`) |
| S22 | g | `f7st_streams` | `build_f7st_streams` (`panels_neuromod_streams.R`) |
| S22 | h | `f7op_offpath` | `build_f7op_offpath` (`panels_neuromod_offpath.R`) |

(Table re-derived 2026-10-16 from the `panel()` calls in `figure_7()` / `figure_7_supplement()` in
`R/figures/assemble_manuscript.R`. `f7sb_screen_ranks` (the signed screen, once S22 d) is no longer drawn, and its
builder `panels_f7_supp_basis.R` was deleted 2026-10-16. Every S22 panel is saved to `figures/figure_7/links/`,
beside the page; the separate `figures/figure_7_supplement/` folder was retired the same day.)

## Numbers quoted in the text

`R/text/numbers_neuromodulation.R` (sourced by `R/text/numbers.R`) computes the 12 `fig6_*` rows of
`manuscript/preprint/numbers.csv` from the same tables the panels draw; S22 (d)'s correlation calls the
panel's own join. The Doc cites them as `var/` links.

The older three-model comparison (LIF / linear / traversal) that the previous `R/text/numbers.R` block
described was retired 2026-10-13: its block was replaced, its 17 rows removed from `manuscript/preprint/numbers.csv`, and its
42 files moved to the Trash. No page drew it and no Doc sentence linked it. Git history keeps them.

## 2026-10-13 evening

- (d) is the two peptide examples with gain lowered and raised on all partners, at both readouts:
  `python/influence/al_neuromod_example_gain.py` -> `data/derived/al_neuromod_example_gain_unsigned_sil{,_category}.csv` ->
  `build_f7al_example` (`panels_al_modulator_example.R`). The receptor-map producer and tables went to the Trash;
  `R/figures/panels_f7al_rerank.R` went to the Trash; the (d) stub is now `f7al_example`.
- (i, j, S22 e, f; letters as of 2026-10-16): BANC effector pools are split by efferent kind (`super_class` motor vs
  visceral_circulatory), in `python/influence/neuromod_cluster_flow_unsigned_sil.py`; 12 motor + 8 visceral pools.
- (h) labels known-peptide types ranked within 300 (`F6SD_KNOWN_RANK`).
- (i) column bar: `python/influence/neuromod_cluster_superclass.py` -> `data/derived/influence/neuromod_cluster_superclass.csv` (most common super_class per cluster, with share and runner-up), read by `build_f7ce_realloc`.

## 2026-11-03: the FAFB screen needs the laptop's meta

Steps 12-13, the sensitivity screen and the off-path screen start from `neuromod_screen_unsigned.build()`, which reads `fafb_id, cell_class,
super_class, cell_type, FAFB_top_nt, neurotransmitter_verified`. O2's `data/fafb/fafb_783_meta_np.csv` is a different, older table without them,
and the GCS annotation has none of AN_4_None, TPMN or the two pharyngeal channels, so neither reproduces the 13 channels. `build()` prefers
the extract `data/fafb/fafb_783_meta_np_screen.csv.gz` when it exists. `fig7_restrict_to_current_list.py` and the `_list1936` tables are gone:
the list is not a subset of the old one, so the screen is re-solved in full.
