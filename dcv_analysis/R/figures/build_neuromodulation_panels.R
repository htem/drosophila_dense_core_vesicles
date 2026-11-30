# ==== Figure 7 and Figure S20: the single production script ====================================
#
# Builds every panel of the neuromodulation figure and its supplement (S20) from the tracked tables in data/derived/,
# then assembles both pages (figures/figure_7/figure_7 and figure_S20). Every panel is drawn by an R / ggplot2 builder;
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
#   10 (not in this repository; output tracked)               data/derived/influence/al_neuromod_connectivity_segmented.csv,
#                                                             data/reference/al_modulator_classes.csv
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
            "panels_neuromod_cluster_effector", "panels_neuromod_streams", "panels_neuromod_offpath", "panels_neuromod_sensitivity"))
  source(file.path("R", "figures", paste0(f, ".R")))

P <- PAGE_W; K <- 0.625
GUT <- 8 / 72   # save width: (slot - 8 pt tag gutter) / 0.625, so no panel is shrunk at placement
M <- "figure_7"; S <- "figure_7"   # S22's panels live in figure_7/links beside the page

# House type ladder: every builder draws through
# theme_house() / house_text() -- 7 pt titles and strips, 6 pt ticks, keys and annotations, 5 pt only for dense
# name lists -- and nothing prints below 5 pt. Panels are saved at slot / 0.625 as below.
# ---- main: Figure 7 ------------------------------------------------------------------------------
# row 1: the model (Figure 7a is the solved toy network, panels_neuromod_realloc.R)
# S20b: as tall as its row-mates (a) and (c).
save_panel(build_f7al_connectivity(),   "f7al_connect",   (P*4/12 - GUT)/K, 5.0, fig = M, h_main = 2.85/K)
# row 2: the MIP example (4/12) and the modulator flavours (8/12); no sNPF example
save_panel(build_f7al_flavour(knob = "tau"), "f7al_flavour", (P*8/12 - GUT)/K, 3.0, fig = M, h_main = 2.15/K)  # (e)
# row 3: the two scatter panels: (f) knob agreement, (g) lateral horn vs Kenyon cells, three facets
# (f) 1.72 and (g) 1.40: row 3 x-axis aligned (f carries its keys below the axis, so at equal heights its
# plot bottom sits 0.27 in above g's); the two meet at one axis line
save_panel(build_f7al_knobs(),          "f7al_knobs",     (P*4/12 - GUT)/K, 2.4, fig = M, h_main = 1.72/K); f7al_knobs_sidecar()  # (f)
# (g) at its slot width: the facets' fixed aspect is freed (panels_al_neuromodulation.R), so width does not
# wait on height.
save_panel(build_f7al_departure_grid(), "f7al_departures", (P*8/12 - GUT)/K, 2.4, fig = M, h_main = 1.40/K); f7al_departure_grid_sidecar()  # (g)
# row 4: brain-wide screen, clusters x readouts, share margin
# (i) carries both keys below the plot, so row 4 is tall; (h) 3.36, (i) 3.26 and (g) 1.40 keep the page under the cap
save_panel(build_f7sd_distribution(),   "f7sd_distribution", (P*3/12 - GUT)/K, 4.4, fig = M, h_main = 3.36/K); f7sd_sidecar()  # (h), BANC
# the FAFB screen as a variant asset (no page draws it): BANC in main, FAFB beside it as its supplement twin
local({ Sys.setenv(F6_SCREEN_DATASET = "fafb"); on.exit(Sys.unsetenv("F6_SCREEN_DATASET"))
  save_panel(build_f7sd_distribution(), "f7sd_distribution_fafb", (P*3/12 - GUT)/K, 4.4, fig = M, h_main = 3.55/K); f7sd_sidecar() })
# (j) 3.28: row 4 x-axis aligned at no page cost, (j)'s axis level with (h)'s; (i) joins the alignment (its number
# rows' bottom meets (h)/(j)'s axis), the height stretching its tiles instead of padding white above it
save_panel(build_f7ce_realloc(),        "f7ce_realloc",   (P*4.5/12 - GUT)/K, 4.4, fig = M, h_main = 3.26/K); f7ce_realloc_sidecar()  # (i)
save_panel(build_f7st_margin(),         "f7st_margin",    (P*4.5/12 - GUT)/K, 4.4, fig = M, h_main = 3.28/K); f7st_margin_sidecar()  # (j)

# ---- main, reallocation version ------------------------------------------------------------------------------
# a toy schematic, b the olfactory system (reused from S12, cell_dcv_al_schematic, saved by panels_al_dcv_questions.R),
# c 21 modulators (glomerulus heatmap + drive reallocated + rank departure, one asset); MIP example and the other panels in S20.
source(file.path("R", "figures", "panels_neuromod_realloc.R"))
save_panel(build_f7_schematic(), "f7_schematic", (P*20/28 - GUT)/K, 3.0, fig = M, h_main = 1.75/K); f7_schematic_sidecar()
save_panel(build_f7al_mip_realloc(), "f7al_mip_realloc", (P*4/12 - GUT)/K, 4.4, fig = M, h_main = 3.0/K); f7al_mip_realloc_sidecar()
save_panel(build_f7al_realloc_pair(), "f7al_realloc", (P - GUT)/K, 6.0, fig = M, h_main = 3.72/K); f7al_realloc_sidecar()   # full width, glomerulus level

# Not saved (one supplement): f7al_equations (in the Methods), f7al_example (MIP rank; f7al_mip_realloc covers it),
# f7al_flavour_gain (7c covers it), f7al_matrices / f7al_matgain (similarity matrices), f7al_example_snpf (sNPF rank
# example). The builders of the others stay in panels_al_neuromodulation.R; the two examples have none.

# ---- supplement: Figure S22 ----------------------------------------------------------------------
# row 1: (a) the gain-knob version of main (e); (b) modulator similarity, tau, both readouts
# (b), (c) lateral horn only, to make room for the sensitivity sweep: the Kenyon-cell
# halves are proportional to the lateral horn (Figure 7g), and the legend says so. 4/12 each, so (a)-(c) share row 1.
# row 2: (c) modulator similarity, gain, both readouts; (d) types rejected by the stability gate at x1.8
save_panel(build_f7sd_rejections(),     "f7sd_rejections", (P*4/12 - GUT)/K, 3.2, fig = S, h_main = 2.5/K)
# row 3: (e) main (i) as z within row, spanning; right half: (f) the sNPF example above (g) the flow streams behind
# main (j), the two saved to share (e)'s height
# (f) is saved at main (d)'s width, 4/12, so the two examples are drawn at one size
# h_main 2.45: its row-mates draw 2.41-2.44 in, so the row's plots align
# (h): are the large effects on the shortest sensory -> readout path? Sits in the 2/12
# beside (f), which is saved at 4/12 and drawn there, so the page does not grow. python/influence/neuromod_offpath.py.
# (f) at 4/12 and as tall as (d)
save_panel(build_f7op_offpath(),        "f7op_offpath",   (P*4/12 - GUT)/K, 3.4, fig = S, h_main = 1.9/K); f7op_sidecar()   # 1.9: S20 fits one page

# (g) the sensitivity sweep (python/neuromod_sensitivity_{screen,banc,al_mip}.py).
f7sens_write_tables()
# S20h at 8/12 so S20i sits beside it, last on the page.
save_panel(build_f7sens_effects(), "f7sens_effects", (P*8/12 - GUT)/K, 3.0, fig = S, h_main = 1.95/K)
f7sens_sidecar()

figure_7()
build_one("7_supplement")     # its number is in FIGURE_ARGS, which changes when supplements are renumbered
