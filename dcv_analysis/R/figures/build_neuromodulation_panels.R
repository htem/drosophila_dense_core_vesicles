# ==== The modeled neuromodulation: the single production script ================================
#
# Builds every model panel of the neuromodulation figure (Figure 6) and its supplement from the tracked tables in
# data/derived/, then assembles both pages (figure_6() and the "6_supplement" page). The panels are stored in
# figures/figure_7/links. Every panel is drawn by an R / ggplot2 builder;
# python is used only upstream, for the influence solves listed below.
#
#   Rscript R/figures/build_neuromodulation_panels.R
#
# Convention (settings/influence_convention.csv): when a sensory channel is seeded, every other sensory channel is
# silenced; operator pinned at 0.852; unsigned operator at gain x1.3416 and tau x3, except where a panel probes the
# operator at x1.8 to show the stability gate. Every gain is a row rescaling (a gain on the modulated partners' inputs,
# D_g @ W with W[post, pre]); D W and W D are similar matrices, so spectral radii, critical gains and rejections do
# not depend on the axis. Shared solver and silencing rule: python/influence/influence_common.py.
#
# Upstream run order (python; not build stages: they read gitignored handoff/*.npz solve caches and run for hours).
# Every table they feed is tracked.
#   1  (not in this repository; its output handoff/f6_channels62.npz is deposited)        the 62 sensory channels
#   2  python/influence/al_neuromod_sweeps_sil.py             handoff/f6_setup22_sil.npz, f6_sweeps22_{sil,unsigned_sil}.npz
#   3  python/influence/al_neuromod_sil_unsigned_ladder2.py   the x1.3416 rung of f6_sweeps22_unsigned_sil.npz
#   4  python/influence/al_neuromod_pin_check.py              data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv (the pin)
#   5  python/influence/al_neuromod_signed_gain134_sil.py     handoff/f6_sweeps22_signed_gain134_sil.npz
#   6  python/influence/al_neuromod_tables_sil.py unsigned    data/derived/al_neuromod_*_unsigned_sil*.csv
#   7  python/influence/al_neuromod_rerank_unsigned_sil.py    data/derived/influence/al_neuromod_rerank_unsigned_sil.csv
#   8  python/influence/al_neuromod_example_gain.py           data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv
#   9  python/influence/al_neuromod_within_neuron_sil.py      data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv
#   10 (not in this repository; output tracked)               data/reference/al_modulator_classes.csv
#   11 python/influence/neuromod_screen_sil.py                data/derived/influence/neuromod_screen_celltypes_sil.csv + handoff/screen_*_sil
#   12 python/influence/neuromod_screen_final_sil.py          data/derived/influence/neuromod_screen_final_unsigned_sil.csv, _rejections_
#      (11-12 need data/fafb/fafb_783_meta_np_screen.csv.gz, which carries FAFB_top_nt and neurotransmitter_verified)
#   13 Rscript R/analysis/celltype_rich_current.R banc, then python/influence/neuromod_screen_banc_sil.py
#                                                             data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv
#   14 python/influence/neuromod_screen_known_peptides.py fafb|banc   data/derived/neuromod_screen_known_peptide_types{,_banc}.csv
#   15 python/influence/neuromod_cluster_flow_unsigned_sil.py data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv
#   16 python/influence/neuromod_cluster_superclass.py        data/derived/influence/neuromod_cluster_superclass.csv
#   17 python/influence/neuromod_offpath.py al|banc|screen|summary|examples   data/derived/neuromod_offpath_*.csv
# The numbers the text quotes are computed by R/text/numbers_neuromodulation.R from the same tables.

# Run from the repo root (as build_paper.sh does), or set DCV_REPO; there is no hardcoded default, so a
# worktree build cannot write into another checkout.
if (nzchar(Sys.getenv("DCV_REPO"))) setwd(Sys.getenv("DCV_REPO"))  # nolint: undesirable_function_linter. Explicit opt-in.
if (!file.exists("R/startup/load_light.R")) stop("build_neuromodulation_panels.R: run from the repo root or set DCV_REPO")
suppressMessages(suppressWarnings(source("R/startup/load_light.R")))
suppressMessages(suppressWarnings(source("R/figures/assemble_manuscript.R")))
for (f in c("panels_al_neuromodulation", "panels_al_modulator_flavour", "panels_neuromod_screen_distribution",
            "panels_neuromod_cluster_effector", "panels_neuromod_streams", "panels_neuromod_offpath", "panels_neuromod_sensitivity",
            "panels_neuromod_realloc"))
  source(file.path("R", "figures", paste0(f, ".R")))

P <- PAGE_W; K <- 0.625
GUT <- 8 / 72   # save width: (slot - 8 pt tag gutter) / 0.625, so no panel is shrunk at placement
M <- "figure_7"   # every panel of the two pages lives in figures/figure_7/links

# House type ladder: every builder draws through theme_house() / house_text() -- 7 pt titles and strips, 6 pt ticks,
# keys and annotations, 5 pt only for dense name lists -- and nothing prints below 5 pt. Panels are saved at
# slot / 0.625 as below.
# ---- main figure: the model -----------------------------------------------------------------------------
# Row 1 holds the two measured rank panels (R/figures/panels_efferent_rank_dcv.R build_rank_dcv_twins(), 3.5/12 each)
# and the toy network, its two states stacked in the remaining 5/12 at the rank panels' height.
save_panel(build_f7_schematic(), "f7_schematic", (P*5/12 - GUT)/K, 7.6, fig = M, h_main = 7.3); f7_schematic_sidecar()
# Row 2: the BANC screen, groups x readouts, share margin. The reallocation panel carries both keys below the plot, so
# the row is tall; 3.36, 3.26 and 3.28 put the three x axes on one line.
save_panel(build_f7sd_distribution(),   "f7sd_distribution", (P*3/12 - GUT)/K, 4.4, fig = M, h_main = 3.36/K); f7sd_sidecar()
# the FAFB screen as a variant asset (no page draws it): BANC in main, FAFB beside it as its twin
local({ Sys.setenv(F6_SCREEN_DATASET = "fafb"); on.exit(Sys.unsetenv("F6_SCREEN_DATASET"))
  save_panel(build_f7sd_distribution(), "f7sd_distribution_fafb", (P*3/12 - GUT)/K, 4.4, fig = M, h_main = 3.55/K); f7sd_sidecar() })
save_panel(build_f7ce_realloc(),        "f7ce_realloc",   (P*4.5/12 - GUT)/K, 4.4, fig = M, h_main = 3.26/K); f7ce_realloc_sidecar()
save_panel(build_f7st_margin(),         "f7st_margin",    (P*4.5/12 - GUT)/K, 4.4, fig = M, h_main = 3.28/K); f7st_margin_sidecar()

# ---- supplement: one page ---------------------------------------------------------------------------------------
# Row 1: the stability gate at x1.8 (5/7 of the page) beside the olfactory schematic (cell_dcv_al_schematic, saved by
# panels_al_dcv_questions.R at 2/7). Row 2: the FAFB olfactory modulators (glomerulus heatmap + drive reallocated +
# rank departure, one asset, full width), the MIP row and glomeruli marked on it. Row 3: the time constant (7/12) and
# the on-path shares (5/12). Row 4: the other settings (8/12) and the input specificity of the BANC groups (4/12).
save_panel(build_f7sd_rejections(),     "f7sd_rejections", (P*5/7 - GUT)/K, 3.2, fig = M, h_main = 1.5/K)
# 3.3/K: the heatmap's keys sit just under it (F7RA_KEY_LIFT_PT), so the asset is 0.2 in shorter on the page at the same plot height
save_panel(build_f7al_realloc_pair(),   "f7al_realloc",    (P - GUT)/K, 6.0, fig = M, h_main = 3.3/K); f7al_realloc_sidecar()
# the class side bar takes its key from the heatmap above it (bar_bottom: no class key, a short colour bar)
save_panel(build_f7al_flavour(knob = "tau", bar_bottom = TRUE), "f7al_flavour", (P*7/12 - GUT)/K, 3.3, fig = M, h_main = 1.95/K)
save_panel(build_f7op_offpath(),        "f7op_offpath",    (P*5/12 - GUT)/K, 3.4, fig = M, h_main = 1.95/K); f7op_sidecar()
# the sensitivity sweep (python/neuromod_sensitivity_{screen,banc,al_mip}.py)
f7sens_write_tables()
save_panel(build_f7sens_effects(),      "f7sens_effects",  (P*8/12 - GUT)/K, 3.0, fig = M, h_main = 1.6/K); f7sens_sidecar()
source(file.path("R", "figures", "panels_scg_alignment.R"))   # builds f7scg_alignment on source, at f7sens_effects' height

# Not saved: f7al_equations (in the Methods), f7al_flavour_gain, f7al_matrices / f7al_matgain (similarity matrices);
# their builders stay in panels_al_neuromodulation.R.

figure_6()
build_one("6_supplement")     # its number is in FIGURE_ARGS, which changes when supplements are renumbered
