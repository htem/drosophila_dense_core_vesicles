# ==== FIGURE 7 AND FIGURE S22: the single production script ====================================
#
# Builds every panel of the neuromodulation figure (main, 10 panels a-j) and its supplement (S22,
# 7 panels a-g) from the tables in data/derived/, then assembles both pages. Every panel is drawn by an R /
# ggplot2 builder; python is used only upstream, for the influence solves (python/influence/fig7_*.py, listed in
# R/figures/NEUROMODULATION_PRODUCERS.md with the tables each writes).
#
#   Rscript R/figures/build_neuromodulation_panels.R
#
# Convention (settings/influence_convention.csv): other sensory channels silenced and
# pin 0.852 everywhere; unsigned operator at gain x1.3416 and tau x3 for every panel EXCEPT three that
# compare against it on purpose -- S22 (d) probes the unsigned operator at x1.8 to show the stability gate.
# Signed influence was removed from the figure 2026-10-13 (ASB). History of the old exception: (signed screen
# at x1.35 in S22 d), and S22 (e) probes the unsigned operator at x1.8 to show the stability gate.

# Run from the repo root (as build_paper.sh does), or set DCV_REPO. A hardcoded default sent a
# worktree build into another checkout (2026-10-24).
if (nzchar(Sys.getenv("DCV_REPO"))) setwd(Sys.getenv("DCV_REPO"))  # nolint: undesirable_function_linter. Explicit opt-in.
if (!file.exists("R/startup/load_light.R")) stop("build_neuromodulation_panels.R: run from the repo root or set DCV_REPO")
suppressMessages(suppressWarnings(source("R/startup/load_light.R")))
suppressMessages(suppressWarnings(source("R/figures/assemble_manuscript.R")))
for (f in c("panels_al_neuromodulation", "panels_al_modulator_example", "panels_al_modulator_flavour", "panels_neuromod_screen_distribution",
            "panels_neuromod_cluster_effector", "panels_neuromod_streams", "panels_neuromod_offpath", "panels_neuromod_sensitivity"))
  source(file.path("R", "figures", paste0(f, ".R")))

P <- PAGE_W; K <- 0.625
GUT <- 8 / 72   # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so no panel is shrunk at placement
M <- "figure_7"; S <- "figure_7"   # S22's panels live in figure_7/links beside the page

# HOUSE TYPE LADDER: every builder draws through
# theme_house() / house_text() -- 7 pt titles and strips, 6 pt ticks, keys and annotations, 5 pt only for dense
# name lists -- and nothing prints below 5 pt. Panels are saved at slot / 0.625 as below.
# ---- main: Figure 7 ------------------------------------------------------------------------------
# row 1: the model
# (old b) f7al_schematic REMOVED 2026-11-12: Figure 7a is now the solved toy network (panels_neuromod_realloc.R)
# S20b: as tall as its row-mates (a) and (c) since S20i moved to the end of the page (Wei comment B5Fw6wC4, 2026-11-29);
# it was 1.55 when (i) sat in the cell under it.
save_panel(build_f7al_connectivity(),   "f7al_connect",   (P*4/12 - GUT)/K, 5.0, fig = M, h_main = 2.85/K)
# row 2: the MIP example (4/12) and the modulator flavours (8/12); no sNPF example (ASB)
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

# ---- main, reallocation version (Ramin Khajeh's comments, ASB 2026-11-12) ---------------------------------------
# a toy schematic, b the olfactory system (reused from S12, cell_dcv_al_schematic, saved by panels_al_dcv_questions.R),
# c 21 modulators (glomerulus heatmap + drive reallocated + rank departure, one asset); MIP example and the old a, c-g in S20.
source(file.path("R", "figures", "panels_neuromod_realloc.R"))
save_panel(build_f7_schematic(), "f7_schematic", (P*20/28 - GUT)/K, 3.0, fig = M, h_main = 1.75/K); f7_schematic_sidecar()
save_panel(build_f7al_mip_realloc(), "f7al_mip_realloc", (P*4/12 - GUT)/K, 4.4, fig = M, h_main = 3.0/K); f7al_mip_realloc_sidecar()
save_panel(build_f7al_realloc_pair(), "f7al_realloc", (P - GUT)/K, 6.0, fig = M, h_main = 3.72/K); f7al_realloc_sidecar()   # full width, glomerulus level (2026-11-12)

# Not saved (ASB: one supplement): f7al_equations (in the Methods), f7al_example (MIP rank; f7al_mip_realloc covers it),
# f7al_flavour_gain (7c covers it), f7al_matrices / f7al_matgain (similarity matrices), f7al_example_snpf (sNPF rank
# example). Their builders stay in panels_al_neuromodulation.R / panels_al_modulator_example.R.

# ---- supplement: Figure S22 ----------------------------------------------------------------------
# row 1: (a) the gain-knob version of main (e); (b) modulator similarity, tau, both readouts
# (b), (c) LATERAL HORN ONLY (ASB chose this to make room for the sensitivity sweep): the Kenyon-cell
# halves are proportional to the lateral horn (Figure 7g), and the legend says so. 4/12 each, so (a)-(c) share row 1.
# row 2: (c) modulator similarity, gain, both readouts; (d) types rejected by the stability gate at x1.8
save_panel(build_f7sd_rejections(),     "f7sd_rejections", (P*4/12 - GUT)/K, 3.2, fig = S, h_main = 2.5/K)
# row 3: (e) main (i) as z within row, spanning; right half: (f) the sNPF example above (g) the flow streams behind
# main (j), the two saved to share (e)'s height
# (f) is saved at main (d)'s width, 4/12, so the two examples are drawn at one size
# h_main 2.45: its row-mates draw 2.41-2.44 in, so the row's plots align
# (h) (ASB): are the large effects on the shortest sensory -> readout path? Sits in the 2/12
# beside (f), which is saved at 4/12 and drawn there, so the page does not grow. python/influence/neuromod_offpath.py.
# (f) at 4/12 and as tall as (d) (ASB: "22f can be re-sized to fit the space better")
save_panel(build_f7op_offpath(),        "f7op_offpath",   (P*4/12 - GUT)/K, 3.4, fig = S, h_main = 1.9/K); f7op_sidecar()   # 1.9: S20 fits one page

# (g) the sensitivity sweep (python/neuromod_sensitivity_{screen,banc,al_mip}.py; ASB 2026-10-19 "a sweep in supplement").
f7sens_write_tables()
# S20h at 8/12 so S20i sits beside it, last on the page (Wei comment B5Fw6wC4, 2026-11-29); was full width.
save_panel(build_f7sens_effects(), "f7sens_effects", (P*8/12 - GUT)/K, 3.0, fig = S, h_main = 1.95/K)
f7sens_sidecar()

figure_7()
build_one("7_supplement")     # its number is in FIGURE_ARGS, which moves at every renumber
