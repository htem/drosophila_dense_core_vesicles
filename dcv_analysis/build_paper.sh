#!/usr/bin/env bash
# build_paper.sh -- rebuild the paper's caches, analyses, panels, assembled figures and numbers.csv.
#   stage 1  checks, then processing caches (thresholds, embedding, influence runs, tables)
#   stage 2  python analyses (geometry, classes, figure-5 tables, sensory influence)
#   stage 3  EM panels (CloudVolume / O2 data)
#   stage 4  R panels (every panels_*.R builder)
#   stage 5  page assembly (R pages; figure 2 and S8-S10 are assembled on the O2 cluster and committed)
#   stage 6  numbers.csv (LAST: rows read panel sidecars)
# Heavy steps cache themselves (file.exists skips). There is no FORCE=1: delete the specific
# cache you distrust, per its script's header. A failed stage is logged and the build continues.
#
# Not rebuilt here (manual or O2-only): the hand-drawn diagram in figure 1a (its composite IS
# scripted, composite_schematic.R), confocal images in figures/figure_3/links/manual/, and
# the per-vesicle exports in data/derived/dcv_appearance/ (O2/SLURM).
#
# Usage:   ./build_paper.sh              # everything
#          ./build_paper.sh 4 5 6       # just stages 4-6
#          ./build_paper.sh rebase 1 2 3 4 5 6   # after a DCV SOURCE change (see `rebase` below)
set -uo pipefail
cd "$(dirname "$0")"
# The house matplotlib style lives in python/matplotlibrc. matplotlib only searches the working directory, so point
# every python step at it explicitly (python entry points that draw also call common.plot_style.use_house_style()).
export MATPLOTLIBRC="$PWD/python/matplotlibrc"
# Locale: every step must run under a UTF-8 locale. Under C/POSIX, Linux R (e.g. an O2 batch shell) writes
# non-ASCII text as escapes ("fill, <U+00B5>m", "<U+2265> 5") into legends, .labs.tsv and *_stats.txt sidecars,
# so the committed text would depend on the caller's shell (R 4.4.2: `LC_ALL=C Rscript -e 'writeLines("µ")'`
# prints <U+00B5>; under en_GB.UTF-8 it prints the character).
if ! locale charmap 2>/dev/null | grep -qi 'utf-\?8'; then
  UTF8_LOCALE=$(locale -a 2>/dev/null | grep -iE '^(en_US|en_GB|C)\.utf-?8$' | head -1)
  if [ -z "$UTF8_LOCALE" ]; then
    echo "build_paper.sh: no UTF-8 locale available (locale -a); legends would carry <U+...> escapes" >&2
    exit 1
  fi
  echo "WARNING build_paper.sh: locale charmap is '$(locale charmap 2>/dev/null)', not UTF-8; exporting LC_ALL=$UTF8_LOCALE" >&2
  export LC_ALL="$UTF8_LOCALE" LANG="$UTF8_LOCALE"
fi
SELF="$PWD/$(basename "$0")"
# Internal entry (s4_flush calls it through xargs): run one stage-4 group's builders in order, in this one
# process, logging to <group>.log and writing "<label> TAB ok|FAILED TAB seconds" lines to <group>.status.
# It returns before LOG=build_paper.log below is truncated.
if [ "${1:-}" = "__s4_group" ]; then
  jobs="$2"; st="${jobs%.jobs}.status"; lg="${jobs%.jobs}.log"
  : > "$st"; : > "$lg"
  while IFS=$'\t' read -r label cmd; do
    echo "== $label" >> "$lg"
    t0=$(date +%s)
    if eval "$cmd" >> "$lg" 2>&1 < /dev/null; then s=ok; else s=FAILED; fi
    printf '%s\t%s\t%s\n' "$label" "$s" "$(( $(date +%s) - t0 ))" >> "$st"
  done < "$jobs"
  exit 0
fi
LOG=build_paper.log
: > "$LOG"
FAILED=()

# Stage 4 runs its builders in parallel groups: while S4_QUEUE_DIR is set, run() files each builder under
# its group (s4_group) instead of running it, and s4_flush runs the groups, DCV_S4_JOBS (3) at a time.
S4_QUEUE_DIR=""
run () {  # run <label> <command...>
  local label="$1"; shift
  if [ -n "$S4_QUEUE_DIR" ]; then
    local g; g=$(s4_group "$label")
    { printf '%s\t' "$label"; printf '%q ' "$@"; printf '\n'; } >> "$S4_QUEUE_DIR/$g.jobs"
    echo "$g" >> "$S4_QUEUE_DIR/order"
    return 0
  fi
  echo "== $label" | tee -a "$LOG"
  if "$@" >> "$LOG" 2>&1; then
    echo "   ok" | tee -a "$LOG"
  else
    echo "   FAILED (see $LOG)" | tee -a "$LOG"
    FAILED+=("$label")
  fi
}

run_parallel () {  # run_parallel <label> <command...> -- <k/n>...: one copy of <command> per shard, all at once
  # Each copy gets two trailing arguments, <k> <n>, and its own log (build_paper.<label>-<k>.log, appended to
  # $LOG when it ends); a failed shard is recorded in FAILED as "<label> <k/n>". DCV_SERIAL=1 callers use run().
  local label="$1"; shift
  local cmd=() specs=() past=0 a
  for a in "$@"; do
    if [ "$past" = 1 ]; then specs+=("$a"); elif [ "$a" = "--" ]; then past=1; else cmd+=("$a"); fi
  done
  echo "== $label (${#specs[@]} shards in parallel)" | tee -a "$LOG"
  local pids=() logs=() s i st lg
  for s in "${specs[@]}"; do
    lg="build_paper.${label// /_}-${s%/*}.log"
    ( "${cmd[@]}" "${s%/*}" "${s#*/}" > "$lg" 2>&1 ) &
    pids+=("$!"); logs+=("$lg")
  done
  for i in "${!pids[@]}"; do
    if wait "${pids[$i]}"; then st=ok; else st=FAILED; FAILED+=("$label ${specs[$i]}"); fi
    { echo "---- $label ${specs[$i]}: $st (${logs[$i]})"; cat "${logs[$i]}"; } >> "$LOG"
    if [ "$st" = ok ]; then echo "   ${specs[$i]} ok"; else echo "   ${specs[$i]} FAILED (see ${logs[$i]})"; fi | tee -a "$LOG"
  done
}

s4_group () {  # s4_group <label>: the stage-4 group a builder runs in; builders that share an output share a group
  case "$1" in
    # From a write audit of every stage-4 builder: files newer than a marker
    # touched before each builder, plus a grep of each output's stem in the other builders' sources.
    # Same output file written by both:
    "4a figure-2 core panels"|"4L manual review") echo g_manual_review ;;        # soma_dcv_manual_review_fafb*
    # One reads what the other writes:
    "4g cachero validation"|"4g gene-DCV rho, three regions"|"4g2 gene coexpression"|"4h gene coexpression")
      echo g_cachero ;;          # banc_hemilineage_soma_dcv.csv -> rho, coexpression; np_gene_coexpression_wide.csv -> 4h
    "4c ground truth"|"4B4 VNC endocrine gallery"|"4B5 MANC motor types above the endocrine cut")
      echo g_endocrine ;;        # 4B5 reads 4B4's stats sidecar; 4B5's load_meta.R rewrites the BANC annotation cache 4c reads
    # Builders from one panels_*.R file share its globals, caches and row-mate sizes, so they keep their order:
    "4l effector tiling"|"4n cluster characterise"|"4z32 influence function heatmaps") echo g_influence ;;
    "4p example neuron mesh"|"4p2 DCV detection scatter") echo g_example_neuron ;;
    "4q spatial density maps"|"4z02 dcv_spatial_density"|"4z13 dcv_spatial_density") echo g_spatial ;;
    "4t metric correlations"|"4z08 dcv_metric_correlations"|"4z10 dcv_metric_correlations") echo g_metric_corr ;;
    "4z2 cross-species rule"|"4z3 pooled PMF") echo g_crossspecies ;;
    "4z04 chosen_cell_types"|"4z20 chosen_cell_types") echo g_chosen ;;
    *) printf '%s' "$1" | tr -c 'A-Za-z0-9' '_' ;;
  esac
}

s4_flush () {  # run every queued stage-4 group, DCV_S4_JOBS at a time; each group's builders in order
  local d="$S4_QUEUE_DIR"; S4_QUEUE_DIR=""
  [ -s "$d/order" ] || { rm -rf "$d"; return 0; }
  local groups g label st sec n_jobs n_st
  # Longest first (measured: 4k ~110 min, 4z05 hours of mesh streaming, 4J2 ~35 min, g_spatial ~35,
  # g_chosen ~18, g_endocrine ~9), so the short builders fill the other slots instead of trailing the long ones.
  groups=$( { for g in 4k_extrasynaptic 4z05_cluster_anatomy_gallery 4J2_motor_DCV_anatomy g_spatial g_chosen \
                       4z32b_cluster_influence_gallery g_endocrine; do grep -qx "$g" "$d/order" && echo "$g"; done
              cat "$d/order"; } | awk '!seen[$0]++')
  echo "== stage 4: $(printf '%s\n' $groups | wc -l | tr -d ' ') builder groups, ${DCV_S4_JOBS:-3} at a time (logs build_paper.4-<group>.log)" | tee -a "$LOG"
  # Warm the meta cache first (R/startup/meta_cache.R), so parallel builders do not each rebuild it
  run "4@ meta cache warm-up"  Rscript -e 'source("R/startup/load_light.R")'
  printf "$d/%s.jobs\n" $groups | xargs -P "${DCV_S4_JOBS:-3}" -n 1 bash "$SELF" __s4_group
  for g in $groups; do
    mv "$d/$g.log" "build_paper.4-$g.log" 2>/dev/null
    { echo "---- stage-4 group $g (build_paper.4-$g.log)"; cat "build_paper.4-$g.log" 2>/dev/null; } >> "$LOG"
    while IFS=$'\t' read -r label st sec; do
      echo "== $label" | tee -a "$LOG"
      if [ "$st" = ok ]; then echo "   ok (${sec} s)" | tee -a "$LOG"
      else echo "   FAILED (see build_paper.4-$g.log)" | tee -a "$LOG"; FAILED+=("$label"); fi
    done < "$d/$g.status"
    n_jobs=$(wc -l < "$d/$g.jobs"); n_st=$(wc -l < "$d/$g.status" 2>/dev/null || echo 0)
    if [ "$n_st" -lt "$n_jobs" ]; then   # the group's process died part-way: name what never reported
      tail -n +"$((n_st + 1))" "$d/$g.jobs" | cut -f1 | while read -r label; do
        echo "== $label" | tee -a "$LOG"; echo "   FAILED (no status: group $g's process died)" | tee -a "$LOG"
      done
      FAILED+=("stage-4 group $g (died after $n_st of $n_jobs)")
    fi
  done
  rm -rf "$d"
}

STAGES=("$@")
NSTAGES=$#
want () { # stage filter: no arguments to the script means run every stage
  [ "$NSTAGES" -eq 0 ] && return 0
  local s
  # ${arr[@]+...} guards the empty-array expansion, which errors under set -u on macOS bash 3.2
  for s in ${STAGES[@]+"${STAGES[@]}"}; do [ "$s" = "$1" ] && return 0; done
  return 1
}

# ---------------------------------------------------------------------------
# stage `rebase` -- delete exactly the caches a change of DCV SOURCE invalidates (the DCV-rich
# call moves, and everything built on it, e.g. the connectivity embedding, goes stale).
# Kept on purpose: the BANC influence eigendecomposition (~55 min, depends only on the
# connectome), the hand-approved data/derived/clusters/cluster_names.csv, and the vesicle-shape caches.
#   ./build_paper.sh rebase 1 2 3 4 5 6
# Runs only when `rebase` is named: with no arguments `want` is true for every stage, so the
# $NSTAGES guard stops an ordinary build deleting caches.
if [ "$NSTAGES" -gt 0 ] && want rebase; then
  echo "== rebase: deleting the caches invalidated by a DCV-source change" | tee -a "$LOG"
  for f in \
    data/thresholds/peptidergic_threshold.rds \
    data/thresholds/cell_dcv_threshold.rds \
    data/banc/banc_dcv_connectivity_umap_joint.rds \
    data/banc/banc_cluster_to_effector_influence.rds \
    data/banc/banc_cluster_to_cluster_influence.rds \
    data/derived/clusters/fafb_joint_cluster_characterisation.csv \
    data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv \
    data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv \
    data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv \
    data/derived/clusters/banc_neuron_clusters.csv \
    data/derived/clusters/fafb_neuron_clusters.csv \
    data/derived/clusters/cluster_membership_summary.csv
  do
    if [ -f "$f" ]; then rm -f "$f"; echo "   removed $f" | tee -a "$LOG"; fi
  done
  # The DCV score exports are re-fetched from GCS by the loaders when absent, so deleting a
  # local copy replaces it.
  for f in data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet \
           data/banc/banc_888_soma_dcv_density_scores_v2.parquet
  do
    if [ -f "$f" ]; then rm -f "$f"; echo "   removed $f (loader will re-fetch from GCS)" | tee -a "$LOG"; fi
  done
fi

if want 1; then
  # 0 -- provenance: every figure input must have a row in data/PROVENANCE.tsv. Fails.
  run "0 provenance check"           python3 python/checks/check_provenance.py
  # 0-producers -- does every asset on an assembled page have a figures/panel_producers.tsv row whose
  # producer script git tracks? Reads the page manifests of the LAST assembly. Fails.
  run "0 panel producers"            python3 python/checks/check_panel_producers.py
  # 0t -- unit tests of the pure functions behind the paper's numbers (ari, dcv_pct, the DCV-rich call,
  # the threshold contract). Fails.
  run "0t unit tests"                Rscript tests/run_tests.R
  # 0a2 -- do figure pointers (README images, stage labels, legend references) resolve? Warns.
  run "0a2 figure pointers"           python3 python/checks/check_figure_links.py
  # every R/ or python/ script a comment cites exists, or says it was removed
  run "0a2b cited script paths"      python3 python/checks/check_cited_paths.py
  # 0a3 -- do "figure N(x)" references drawn in panel titles/subtitles resolve? Reads the committed
  # figure_N.txt files. Warns; a hit is a candidate to read, not an edit.
  run "0a3 drawn cross-refs"          python3 python/checks/check_drawn_crossrefs.py
  # 0a4 -- are the always-loaded instruction files still within budget? Fails.
  run "0a4 instruction file size"     python3 python/checks/check_instruction_file_size.py
  # 0-layout -- does each patchwork design match the plots handed to it? Fails: a surplus plot
  # makes patchwork drop panels silently.
  run "0-layout figure layouts"      python3 python/checks/check_figure_layouts.py
  # 0-scale -- does each panel's ink fit its declared slot (else its text shrinks)? Warns.
  run "0-scale panel scale"          python3 python/checks/check_panel_scale.py
  # 0-width -- was each panel saved at slot_in / PANEL_SCALE (read from the assembler and the
  # _main.pdf)? Warns; --strict fails.
  run "0-width saved width"          python3 python/checks/check_saved_width.py || true
  # 0-comp -- can every page be assembled at all? Runs before the staleness checks, which compare
  # files and cannot tell an unbuildable page from an unrebuilt one.
  # 0-stale -- is any assembled page older than a panel it draws? Warns (mtimes are not content).
  run "0-comp page compositions"     python3 python/checks/check_page_composition.py
  # 0-stale2 -- content-hash page manifests: is any page older than a panel it draws? Prints its
  # coverage; warns.
  run "0-stale2 page manifests"      python3 python/checks/check_page_manifests.py
  # 0-pop -- no reader names a retired NP-DCV population by path.
  run "0-pop population root"        python3 python/checks/check_population_root.py
  # 0-stale5 -- a sidecar header that names a page must name the page that draws it.
  run "0-stale5 sidecar headers"     python3 python/checks/check_sidecar_headers.py
  # 0-stale3 -- is a panel older than the DATA it reads (PROVENANCE.tsv consumers, git dates)?
  # Warns and prints coverage; an input can change without moving a panel's numbers.
  run "0-stale3 panel vs data"        python3 python/checks/check_panel_data_staleness.py
  # 0-term -- house term rule: "neuropeptide"/"neuropeptidergic", not bare "peptide".
  # Warns; hits that are data values or factor levels must not be bulk-edited.
  run "0-term neuropeptide rule"      python3 python/checks/check_neuropeptide_term.py
  # 0-shadow -- an untracked _main.png beats a newer tracked _main.pdf when panels are resolved
  # (.png is tried first), so a page can draw a stale panel. Renders the PDF, compares ink-box
  # scale. Warns; a hit is a panel to open.
  run "0-shadow untracked png"       python3 python/checks/check_shadow_panels.py
  # 0-ph -- does any assembled page carry a red PANEL MISSING placeholder? Fails on those.
  run "0-ph page placeholders"       python3 python/checks/check_page_placeholders.py
  # 0b -- does the build actually RUN each declared producer? Reports only files the build cannot
  # make and git does not carry.
  run "0b build-order check"         python3 python/checks/check_build_order.py --warn-only
  # 0b -- cache freshness against GCS. Reports; skips without GCS credentials.
  run "0b cache freshness"           python3 python/checks/check_cache_freshness.py
  # 0c -- panel clipping: ink touching the canvas edge (a cut label can read as another value).
  # Reports the last build's assets.
  run "0c panel clipping"            python3 python/checks/check_panel_clipping.py --on-page
  # 0c2 -- type size against the 5 pt floor, scaled by PANEL_SCALE (text geoms only). Reports.
  run "0c2 type size"                python3 python/checks/check_type_size.py
  # 0c3 -- stated counts of the curated gene panel (data/reference/np_gene_panel.csv) must agree
  # wherever prose states them. Reports.
  run "0c3 gene panel counts"        python3 python/checks/check_gene_panel_counts.py
  # 0d -- asset freshness: assets older than the builder source that draws them. Reports.
  run "0d asset freshness"           python3 python/checks/check_stale_assets.py --quiet
  # 0d2 -- type size again, warn-only.
  run "0d2 type size"                python3 python/checks/check_type_size.py || true
  # 0d3 -- panels no page draws, measured from the filesystem. Warns.
  run "0d3 orphan panels"            python3 python/checks/check_orphan_panels.py || true
  # 0d4 -- pages not rebuilt since a panel they draw changed (parses the panel->page map).
  # 0d5 -- legend producer signatures. Both advisory.
  run "0d4 reassembly gaps"          python3 python/checks/check_reassembly.py || true
  run "0d5 legend producer"          python3 python/checks/check_legend_producer.py || true
  # 0e -- the Doc's legends against the built figures. Needs a Drive export (gitignored): uses
  # DCV_DOC_EXPORT, else the newest manuscript/preprint/doc_export_*.json; says loudly when skipped.
  DOC_EXPORT="${DCV_DOC_EXPORT:-}"
  if [ -z "$DOC_EXPORT" ]; then
    DOC_EXPORT="$(ls -1 manuscript/preprint/doc_export_*.json 2>/dev/null | sort | tail -1)"
    [ -n "$DOC_EXPORT" ] && echo "   (no DCV_DOC_EXPORT set; using newest on disk: $DOC_EXPORT)" | tee -a "$LOG"
  fi
  if [ -n "$DOC_EXPORT" ] && [ -f "$DOC_EXPORT" ]; then
    run "0e doc vs figures"          python3 python/checks/check_doc_vs_figures.py "$DOC_EXPORT"
    # 0e2 -- main-figure panels called out in order in the Doc. Warns.
    run "0e2 call-out order"         python3 python/checks/check_callout_order.py "$DOC_EXPORT" || true
    # 0e3 -- plain-text numbers in the Doc (not var/ links, so never refreshed). Warns. Must sit
    # here, where $DOC_EXPORT is defined.
    run "0e3 unlinked numbers"       python3 python/checks/check_unlinked_numbers.py "$DOC_EXPORT" || true
    # 0e4 -- can the pending drafts in doc_insert_drafts.md still find their anchors in the Doc?
    # Warns.
    run "0e4 draft anchors"          python3 python/checks/check_draft_anchors.py "$DOC_EXPORT" || true
  else
    echo "== 0e doc vs figures" | tee -a "$LOG"
    echo "   SKIPPED -- no Doc export. This check did NOT run and did NOT pass." | tee -a "$LOG"
    echo "   Set DCV_DOC_EXPORT to a Drive read_file_content JSON to enable it." | tee -a "$LOG"
  fi
  # 1@0 -- keep NP vesicle kinds only in the per-vesicle tables: rewrites
  # banc_dcv_vesicle_features.parquet and fafb_783_cell_dcv_v2_detections.parquet, keeping
  # originals as *_all; idempotent. Must run before anything reads detections.
  run "1@ np ground-truth labels"      Rscript R/process/build_np_labels.R
  run "1a threshold (soma)"            Rscript R/process/compute_threshold.R
  run "1b threshold (cell/sensory)"    Rscript R/process/cell_dcv_threshold.R
  # 1b2 -- the connectivity embedding (data/banc/banc_dcv_connectivity_umap_joint.rds), read by
  # 1c, 1d, 1g and 1i. Depends on the DCV-rich call, so rebuild it whenever the threshold moves.
  run "1b2 connectivity embedding"     Rscript -e 'source("R/startup/load_light.R"); source("R/figures/panels_dcv_connectivity_umap.R"); invisible(dcv_connectivity_umap())'
  # 1b3 -- relate the connectivity clusters to the reference fit by member overlap (R/process/cluster_match_refit.R).
  # Skipped once its output exists; delete cluster_refit_match.csv to re-run it.
  if [ -f data/derived/clusters/cluster_refit_match.csv ]; then
    echo "== 1b3 cluster match across refit: skipped (data/derived/clusters/cluster_refit_match.csv exists; one-shot record)" | tee -a "$LOG"
  else
    run "1b3 cluster match across refit"  Rscript R/process/cluster_match_refit.R
  fi
  run "1c influence: cluster->effector" Rscript R/process/cluster_effector_influence.R
  run "1g FAFB joint-cluster char"      Rscript R/process/fafb_joint_cluster_characterisation.R
  run "1h Supplemental Data 1 (census)" Rscript R/process/discovery_table.R
  run "1i Supplemental Data 2 (clusters)" Rscript R/process/cluster_membership_table.R
  run "1i2 Supplemental Data 3 (receptors)" Rscript R/process/peptide_receptor_table.R
  # 1k -- per-neuron cluster names. Stops if any cluster lacks an approved name in
  # data/derived/clusters/cluster_names.csv (a human decision), which is reported as a failed stage.
  run "1k cluster names -> per-neuron"  Rscript R/process/cluster_names.R
  # 1l -- run via -e: the script only DEFINES build_banc_intrinsic_dcv_brackets(), so
  # `Rscript <file>` would do nothing.
  run "1l BANC intrinsic DCV brackets"  Rscript -e 'source("R/startup/load_light.R"); source("R/process/banc_intrinsic_dcv_brackets.R"); build_banc_intrinsic_dcv_brackets()' 
fi

if want 2; then
  run "2c geometry groups (FAFB)"      python3 python/dcv_appearance/dcv_geometry_celltype_groups.py fafb
  run "2d geometry groups (BANC)"      python3 python/dcv_appearance/dcv_geometry_celltype_groups.py banc
  run "2e group concordance"           python3 python/dcv_appearance/geometry_group_concordance.py
  # Figure 5's tables.
  run "2i endocrine candidates"        python3 python/influence/endocrine_candidate_stats.py
  run "2j efferent CNS output"         python3 python/influence/efferent_cns_output.py
  run "2k NSC/AN connectivity"         python3 python/connectivity/nsc_andn_connectivity.py
  # Sensory influence: two runs, and the env vars matter. The default (cell_class, MIN_SEED_N=5)
  # writes efferent_sensory_influence.csv for panels_efferent_neuroendocrine.R. The cell_sub_class
  # run feeds figure 5(e) and needs MIN_SEED_N=2: at 5 it drops both interoceptive classes.
  run "2m sensory influence (default)" python3 python/influence/efferent_sensory_influence.py
  run "2n sensory influence (subclass)" env SENSORY_AXIS=cell_sub_class MIN_SEED_N=2 python3 python/influence/efferent_sensory_influence.py
fi

if want 3; then
  # 3a0 -- the detection tables for every EM panel are written on O2 (v6 exports and 16 nm instance zarrs) by an
  # O2 cluster script that is not in this release; the committed EM detection tables stand.
  echo "NOTE 3a0: EM detection tables are built on O2 (not in this release); using the committed tables." | tee -a "$LOG"
  run "3a EM exemplars (FAFB fig 1f)"  python3 python/em_panels/build_soma_em_panel.py
  # 3a2 -- figure 1(g), presynaptic EM exemplars
  run "3a2 EM exemplars presyn (fig 1g)"  python3 python/em_panels/build_presyn_em_panel.py
  # build_banc_em_panel.py is not called (its panel is on no page); other files cite it as the
  # reference for the EM crop geometry.
  run "3c exemplar EM insets"          python3 python/em_panels/build_exemplar_em_insets.py
  run "3e EM overview"                 python3 python/em_panels/build_overview_em_panel.py
fi

if want 4; then
  # Every panel builder, one R session each so a crash cannot take the rest down. The builders before 4R
  # are queued and run DCV_S4_JOBS (3) at a time by s4_flush; builders sharing an output run in one serial
  # group (s4_group). DCV_SERIAL=1 runs them one after another, as listed.
  [ "${DCV_SERIAL:-0}" = "1" ] || S4_QUEUE_DIR=$(mktemp -d "${TMPDIR:-/tmp}/build_paper_s4.XXXXXX")
  run "4a figure-2 core panels"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_soma_dcv_validation.R"); build_figure_2_panels()'
  run "4b peptidergic classes"   Rscript -e 'suppressMessages({library(patchwork);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_peptidergic_classes.R"); build_peptidergic_class_panels()'
  run "4c ground truth"          Rscript -e 'suppressMessages({library(patchwork);library(arrow)}); source("R/startup/load_light.R"); source("R/figures/panels_ground_truth.R"); build_ground_truth_panels()'
  run "4e machinery landscape"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_np_machinery_landscape.R"); build_np_machinery_panels()'
  run "4g cachero validation"    Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_cachero_validation.R"); build_cachero_validation()'
  run "4g gene-DCV rho, three regions" Rscript R/analysis/gene_dcv_rho_three_datasets.R
  run "4g2 gene coexpression"     Rscript R/analysis/np_gene_coexpression_wide.R
  run "4h gene coexpression"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_np_gene_coexpression.R"); build_np_gene_coexpression()'
  # 4j -- writes data/derived/presynapse/fafb_783_load_structure_ratios.csv, which numbers.R reads.
  run "4j load structure test"  python3 python/presynapse/dcv_load_structure_test.py
  # 4j2 -- figure 4(h), the per-type axon-vs-dendrite DCV+ fraction.
  run "4j1 cluster exemplars"   Rscript -e 'source("R/startup/load_light.R"); source("R/figures/panels_cluster_exemplar_mesh.R"); build_cluster_exemplar_mesh_panels()'   # figure 3(d, e); meshes cached
  run "4k extrasynaptic"         Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_dcv_extrasynaptic_clusters.R"); build_extrasynaptic_clusters()'
  # panels_influence_function_heatmap.R first: it defines CEI_CACHE, which the tiling panel reads.
  run "4l effector tiling"       Rscript -e 'suppressMessages({library(patchwork);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_influence_function_heatmap.R"); source("R/figures/panels_sensory_cluster_influence.R"); build_effector_tiling_panel()'
  run "4n cluster characterise"  Rscript -e 'suppressMessages({library(patchwork);library(tidyr);library(arrow)}); source("R/startup/load_light.R"); source("R/figures/panels_cluster_characterisation.R"); build_cluster_characterisation_panel()'
  run "4p example neuron mesh"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_example_neuron_mesh.R"); build_example_neuron_mesh_panel()'
  # 4p2 -- figure 3(b), built separately from its row-mates (a) and (c).
  run "4p2 DCV detection scatter" Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_example_neuron_mesh.R"); build_dcv_detection_scatter_panel()'
  # Every panel an assembled figure draws must be built by some stage below.
  run "4q spatial density maps"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_dcv_spatial_density.R"); build_dcv_spatial_density_panels()'
  run "4t metric correlations"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_dcv_metric_correlations.R"); build_dcv_metric_heatmap()'
  run "4u connectivity umap"     Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_dcv_connectivity_umap.R"); build_dcv_connectivity_umap_panels()'
  # 4w -- partner replication by hemisphere (python analysis).
  run "4x primary vs secondary"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_primary_vs_secondary.R"); build_primary_vs_secondary()'
  run "4z hemilineage + traj"    Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_hemilineage_readable.R"); main(); source("R/figures/panels_np_rich_trajectory.R"); build_np_rich_trajectory()'
  # 4z2, 4z3 -- S4's cross-species rule and pooled-PMF panels.
  run "4z2 cross-species rule"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_crossspecies_rule.R"); build_crossspecies_rule_panel(slot_in = PAGE_W / 2)'
  run "4z3 pooled PMF"            Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_pooled_pmf.R"); build_pooled_pmf_panel()'
  run "4A sifa vignette"         Rscript R/figures/panels_sifa.R
  # 4B -- panels_vignette_circuits.R is a top-level script (figure 6's circuit panels and key).
  run "4B vignette circuits"     Rscript R/figures/panels_vignette_circuits.R
  # Figure 5's panels: they read the tables from stages 2i-2n and stop if one is missing.
  run "4B3 efferent CNS output"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_efferent_cns_output.R"); build_efferent_cns_output_panels()'
  run "4B4 VNC endocrine gallery" Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_vnc_endocrine_gallery.R"); build_vnc_endocrine_gallery()'
  run "4B5 MANC motor types above the endocrine cut" Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/startup/load_meta.R"); source("R/figures/panels_efferent_motor_candidates.R"); build_efferent_motor_candidates()'
  run "4B sifar vnc receptor"    Rscript -e 'suppressMessages(library(patchwork)); source("R/figures/panels_sifar_vnc.R")' # its own guard runs build_sifar_vnc()
  run "4B vnc endocrine + org"   Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_vnc_functional_organisation.R"); build_vnc_functional_organisation(); source("R/figures/panels_vnc_endocrine.R"); build_vnc_endocrine()'
  run "4D central complex"       Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_central_complex_dcv.R"); build_central_complex_panels()'

  # ---- further builders whose assets are drawn on live pages -------------------------------

  run "4z02 dcv_spatial_density"  Rscript -e 'suppressMessages({library(arrow);library(cowplot);library(patchwork);library(scales)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_spatial_density.R"); build_banc_vesicle_maps()'
  run "4z03 cachero_metric_comparison"  Rscript -e 'suppressMessages({library(forcats);library(ggrepel);library(patchwork);library(readr);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_cachero_metric_comparison.R"); build_cachero_metric_comparison()'
  run "4z04 chosen_cell_types"  Rscript -e 'suppressMessages({library(arrow);library(bit64);library(nat.ggplot);library(nat);library(png)}); source("R/startup/load_light.R"); source("R/figures/panels_chosen_cell_types.R"); build_chosen_ct_panels()'
  run "4z05 cluster_anatomy_gallery"  Rscript -e 'suppressMessages({library(patchwork)}); source("R/startup/load_light.R"); source("R/figures/panels_cluster_anatomy_gallery.R"); build_cluster_anatomy_gallery()'
  run "4z07 dcv_betweenness"  Rscript -e 'suppressMessages({library(arrow);library(scales);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_betweenness.R"); invisible(compute_betweenness("banc"))'
  run "4z08 dcv_metric_correlations"  Rscript -e 'suppressMessages({library(scales);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_metric_correlations.R"); build_dcv_metric_detail_scatters()'
  # 4H-4J -- soma volume-release and motor panels.
  run "4J motor DCV strip"         Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_motor_dcv_stripplot.R"); build_motor_dcv_stripplot()'
  # 4J2 -- figure S17(d); sourcing the file runs the build.
  run "4J2 motor DCV anatomy"      Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_motor_dcv_anatomy.R")'
  # 4L -- panels_manual_review.R is a top-level script (no builder function).
  run "4L manual review"           Rscript R/figures/panels_manual_review.R
  run "4z09 dcv_vs_neurotransmitter"  Rscript -e 'source("R/startup/load_light.R"); source("R/figures/panels_dcv_vs_neurotransmitter.R"); build_dcv_nt_concordant_panel()'
  run "4z10 dcv_metric_correlations"  Rscript -e 'suppressMessages({library(scales);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_metric_correlations.R"); build_dcv_reproducible_scatters()'
  run "4z13 dcv_spatial_density"  Rscript -e 'suppressMessages({library(arrow);library(cowplot);library(patchwork);library(scales)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_spatial_density.R"); build_fafb_vesicle_maps()'
  run "4z14 fca_muscle_npr"  Rscript -e 'suppressMessages({library(tidyr)}); source("R/startup/load_light.R"); source("R/startup/functions.R"); source("R/figures/panels_fca_muscle_npr.R"); build_fca_muscle_npr_panel()'
  run "4z15 fca_sensory_np"  Rscript -e 'suppressMessages({library(tidyr)}); source("R/startup/load_light.R"); source("R/startup/functions.R"); source("R/figures/panels_fca_sensory_np.R"); build_fca_sensory_np_panel()'
  run "4z19 pipeline_schematic"  Rscript -e 'source("R/startup/load_light.R"); source("R/figures/panels_pipeline_schematic.R"); build_pipeline_schematic()'
  run "4z20 chosen_cell_types"  Rscript -e 'suppressMessages({library(arrow);library(bit64);library(nat.ggplot);library(nat);library(png)}); source("R/startup/load_light.R"); source("R/figures/panels_chosen_cell_types.R"); build_schematic_render_asset()'
  run "4z22 soma_volume_control"  Rscript -e 'suppressMessages({library(patchwork)}); source("R/startup/load_light.R"); source("R/figures/panels_soma_volume_control.R"); build_soma_volume_control()'
  # (No 4z23.)
  # 4z26 -- a panel drawn by a page.
  run "4z26 percentile connectivity"  Rscript -e 'suppressMessages({library(patchwork);library(scales)}); source("R/startup/load_light.R"); source("R/figures/panels_dcv_percentile_connectivity.R"); build_dcv_percentile_connectivity_panel()'
  # 4z32 -- figure 6(d) and its supplement: clustered function x body-part influence heatmaps.
  run "4z32 influence function heatmaps"  Rscript -e 'suppressMessages({library(patchwork);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_influence_function_heatmap.R"); build_influence_function_heatmaps()'
  # 4z32b -- figure 4(c): per-cluster anatomy plus top sensory/effector influence. ~45 min.
  run "4z32b cluster influence gallery"    Rscript -e 'suppressMessages({library(patchwork);library(tidyr);library(ggrastr)}); source("R/startup/load_light.R"); source("R/figures/panels_cluster_influence_gallery.R"); build_cluster_influence_gallery()'
  # 4z33 -- the per-gene expression x DCV matrix.
  run "4z33 np gene dcv correlation"  Rscript -e 'suppressMessages({library(patchwork);library(tidyr)}); source("R/startup/load_light.R"); source("R/figures/panels_np_gene_dcv_correlation.R"); build_np_gene_dcv_correlation_panel()'
  # 4z34a -- the python analysis writes data/derived/single_cell/aminergic_np_coexpression.csv, which
  # numbers.R reads.
  run "4z34a aminergic co-expression"  python3 python/single_cell/aminergic_np_coexpression.py
  # 4z37 -- figure 7 and S20: every panel, from the tracked data/derived/fig6_*.csv tables. The influence
  # solves that write those tables are not stages (they read gitignored handoff/ caches and run for
  # hours); their order is in the header of R/figures/build_neuromodulation_panels.R.
  run "4z37 neuromodulation panels (figure 7, S20)"  Rscript R/figures/build_neuromodulation_panels.R
  run "4z38 hemilineage gene scan + cell rule"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_hemilineage_gene_scan.R"); build_hemilineage_gene_scan_panels(); build_cell_rule_panels()'
  run "4z39 soma vs presynaptic DCVs"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/panels_soma_vs_presyn_dcv.R"); build_soma_vs_presyn_dcv_panel()'
  [ -n "$S4_QUEUE_DIR" ] && s4_flush   # every queued builder finishes before the 4R re-saves
  # 4R -- slot re-saves for Figure 3 and S10-S12: each driver re-runs a panel's own producer and saves it at
  # its page slot, so these run after every other stage-4 producer and before stage 5 assembles the pages.
  # Order matters: np_placement_resave re-saves cell_dcv_enrichment_decay_fafb at its captured 8/28 width and the
  # 3b density view without the 3a/b in-plane rotation; placement_slot_resave k and ab then overwrite both at the
  # page's slot. placement_slot_resave takes one section per process (its producers define overlapping globals).
  # cytoneme_membrane_slot_resave gets explicit sections: its "score" default re-saves an asset no page draws.
  run "4R1 f3r_np re-save"           Rscript R/figures/np_placement_resave.R
  for s in ab c de fgj i k l; do   # no "mem": the membrane-apposition panels are not in the paper
    run "4R2 figure 3 slot re-save ($s)"  Rscript R/figures/placement_slot_resave.R "$s"
  done
  run "4R3 S10/S11 slot re-saves"    Rscript R/figures/cytoneme_membrane_slot_resave.R contacts fusion
fi

if want 5; then
  # 5 -- the ALL_FIGURES pages. Each builder writes only its own page files (png, pdf, txt, manifest.json) and
  # reads only saved panels, so the pages are split round-robin over 3 R sessions that run at once, each logging to
  # build_paper.5_assemble-<k>.log; DCV_SERIAL=1 runs them in one session. DCV_ASSEMBLY_ONLY=1: no page reads the metadata, so the sessions skip the
  # meta loaders (every page PNG checked byte-identical with and without it).
  ASSEMBLE_PAGES_R='
    suppressMessages(library(patchwork)); source("R/startup/load_light.R")
    source("R/figures/assemble_manuscript.R")
    # The page list is ALL_FIGURES in assemble_manuscript.R; never retype it here. Shard <k> of <n>.
    k <- as.integer(commandArgs(TRUE)[1]); n_shard <- as.integer(commandArgs(TRUE)[2])
    todo <- ALL_FIGURES[(seq_along(ALL_FIGURES) - 1L) %% n_shard == k - 1L]
    fails <- character()
    for (n in todo) {
      f <- paste0("figure_", n)
      # build_one() resolves the tag via TAG_BUILDER and passes FIGURE_ARGS
      r <- tryCatch({build_one(n); "ok"}, error = function(e) conditionMessage(e))
      cat(f, ":", r, "\n")
      if (r != "ok") fails <- c(fails, f)
    }
    # Report every page before failing
    if (length(fails)) stop("assembly failed at: ", paste(fails, collapse = ", "))'
  if [ "${DCV_SERIAL:-0}" = "1" ]; then
    run "5 assemble all"  env DCV_ASSEMBLY_ONLY=1 Rscript -e "$ASSEMBLE_PAGES_R" 1 1
  else
    run_parallel "5 assemble"  env DCV_ASSEMBLY_ONLY=1 Rscript -e "$ASSEMBLE_PAGES_R" -- 1/3 2/3 3/3
  fi
  # 5-lmem -- the LM-EM match galleries (supplement-4 and supplement-14) (kept out of assemble_manuscript.R; see that file's header)
  run "5-lmem LM-EM galleries"  Rscript -e 'suppressMessages(library(patchwork)); source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R"); source("R/figures/panels_lmem_galleries.R"); build_lmem_galleries(); source("R/figures/assemble_lmem_pages.R"); figure_1_supplement_lmem(); figure_4_supplement_mnad()'
fi

if want 5; then
  # Figure 2 and its supplements are assembled by o2's assembler from COMMITTED assets (it recomputes nothing).
  # 5a0 -- the error-kind definition (data/derived/dcv_appearance/error_kinds.json), read by everything that
  # greys a kind. Cheap.
  run "5a0 error-kind definition"        python3 python/dcv_appearance/error_kinds.py
  # 5d -- figure 2, S2 (written beside Figure 1) and S9: python/page_assembly/assemble_pages.py places the
  # committed panels (built on O2) and recomputes nothing.
  run "5d figure 2, S2, S9 (o2 assembler)"  python3 python/page_assembly/assemble_pages.py
fi

if want 6; then
  run "6 numbers.csv"  Rscript R/text/numbers.R
fi

echo
echo "== MANUAL ASSETS (cannot be rebuilt here, by design):" | tee -a "$LOG"
echo "   figure 1a's hand-drawn cell-biology diagram; figure 3f/g confocal images;" | tee -a "$LOG"
echo "   KMD's vesicle parquets and enriched feathers (O2)." | tee -a "$LOG"
if [ ${#FAILED[@]} -gt 0 ]; then
  echo "== FAILED STAGES: ${FAILED[*]}" | tee -a "$LOG"
  exit 1
fi
echo "== BUILD COMPLETE" | tee -a "$LOG"
