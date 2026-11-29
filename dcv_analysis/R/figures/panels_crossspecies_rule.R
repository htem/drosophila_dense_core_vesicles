# =============================================================================
#### S3(e): does the rule's readout transfer to other arthropods?            ####
# =============================================================================
# ASB, 2026-09-30, stating the purpose the species arms were fetched for:
#
#   *"The purpose of looking at other species, is to see whether we can apply a rule to them and
#   estimate how many neuropeptidergic neurons these animals have in comparison to the fly. I
#   suppose the picture is quite confusing."*
#
# It is confusing, and this panel exists to show WHY in one read rather than to answer the
# question. The answer, argued in data/derived/FIG2E_OTHER_INSECTS.md section 5, is that the paper
# should NOT carry a cross-species count: the rule was calibrated as a RELATIVE instrument
# (a threshold fitted so transcriptome rates would RANK fly nerve-cord hemilineages the way the
# fly connectome ranks them), and there is no connectome in ant, bee, mosquito or spider against
# which a transferred absolute number could be checked. This panel is the evidence for that
# negative, and it is the honest thing to show instead of a bar chart of counts.
#
# WHAT IT SHOWS. Seven machinery/readout genes; for each, the fly's own optic-to-central-brain
# range as a grey band with the nerve cord marked, and one point per species. ONE gene behaves
# across the three insects -- 7B2, a 14-point spread -- and every other gene spans 29-53 points,
# which for a conserved processing enzyme between three insect brains is a measurement problem
# rather than biology. The spider then breaks even 7B2 (29% against 69-83%).
#
# THE CEILING OBJECTION, TESTED. ASB asked whether 7B2's tightness is just that it is nearly
# ubiquitous, since a proportion near 80% has less room to vary than one near 15%. Tested on the
# logit scale 7B2 is still rank 1 (spread 0.79), and amon is the internal control that settles it:
# amon sits at 70.6% mean prevalence against 7B2's 76.9%, so the same compression is available to
# it, yet its logit spread is 2.78 -- three and a half times larger. Near-ubiquity is therefore
# not the explanation. The sidecar carries both scales.
#
# WHY THE SPECIES DISAGREE, AND WHY IT IS NOT DRAWN AS BIOLOGY. Three of the four arms rest on
# gene assignments that are not one-to-one. The ant was matched BY SYMBOL, and those symbols were
# assigned by the M. pharaonis annotators by probable best-hit to Drosophila with no reciprocal
# check; the bee needed NCBI gene ids because only 3.0% of its features carry a symbol; the
# mosquito used AAEL ids where svr alone had three candidate carboxypeptidase D genes. Only the
# SPIDER has a published reciprocal-best-hit mapping (Jin 2023 supplementary data 1, fetched from
# figshare 22303228), which is why its points are drawn as a different shape: they are the only
# ones whose orthology was established one-to-one by the dataset's own authors.
#
# A gene with no mapping in a species is drawn as a HOLLOW symbol at the axis, not omitted and not
# plotted as zero -- "no ortholog mapped" and "mapped, detected in no cell" are different claims.
#
# EVERY NUMBER IS READ, NONE IS TYPED, AND THE FLY TABLE IS THE ONE PANEL (a) USES. The fly's
# three regional columns come from `data/derived/fig2a_rule_candidates.csv`, which carries all seven
# genes against all three regions at the common 2,817 UMI depth and names its source file per row
# (allen_percell_expr_brain, cachero_percell_scores, cord_percell_scored_genes,
# kurmangaliyev_percell_np). A first version of this builder took the fly columns from the bee
# comparison table instead; that table has no Pal1 row, so Pal1's grey band silently vanished and
# `geom_segment` reported "removed 1 row containing missing values". The drop was the honest
# behaviour of a bad input choice -- the Python draft that preceded this builder had drawn that
# band from TYPED numbers with no committed source. They happened to be correct, but only this
# table makes them checkable, and reading them here also guarantees this panel and panel (a)
# cannot disagree about what the fly does.
#
# Inputs : data/derived/fig2a_rule_candidates.csv      (fly optic / central brain / nerve cord)
#          data/derived/fig2_bee_vs_fly_per_gene.csv   (Apis mellifera; R/process/fig2_bee_vs_fly_per_gene.R)
#          data/derived/fig2_ant_rates.csv             (Monomorium pharaonis; R/process/fig2_ant_rates.R)
#          data/derived/fig2_aedes_rates.csv           (Aedes aegypti; python/dcv_appearance/fig2_aedes_rates.py)
#          data/derived/fig2_spider_rates.csv          (Hylyphantes graminicola)
#
# Usage:
#   source("R/startup/load_light.R"); source("R/figures/panels_crossspecies_rule.R")
#   build_crossspecies_rule_panel()
# =============================================================================

# THE AMIDATION CASCADE IS THE WRONG PLACE TO LOOK FOR A CONSERVED RATE, and this is a fact about
# gene architecture rather than about our mapping. ASB, 2026-09-30: *"PAL1, PAL2 and PHM have an
# interesting evolutionary history. in some animals, their functions are performed by just one
# enzyme (PAM)."* Attenborough et al. 2012 (Mol Biol Evol 29:3095, doi 10.1093/molbev/mss114)
# survey it: in vertebrates BOTH activities sit in ONE bifunctional polypeptide, PAM; all insects
# they examined lack PAM and encode the domains separately; and among arthropods Daphnia pulex has
# a bifunctional PAM plus two PHMs and a PAL, while "in all arthropods except Daphnia, only
# stand-alone PHMs are present". Their Table 1, species by species:
#
#   Drosophila melanogaster   PHM + PAL-1 + PAL-2      <- two PALs
#   Anopheles gambiae         PHM + PAL-1 + PAL-2      <- two PALs
#   Apis mellifera            PHM + PAL                <- ONE PAL
#   Tribolium castaneum       PHM + PAL                <- ONE PAL
#   Daphnia pulex             PAM + PHM-1 + PHM-2 + PAL
#   Caenorhabditis elegans    PAM + PHM + PAL          <- fused AND separate in one species
#
# TWO CONSEQUENCES, AND THE FIRST IS A CORRECTION TO THIS PANEL'S OWN EARLIER READING. The
# honeybee's missing Pal1 is drawn here as "no ortholog mapped", and an earlier assessment
# (data/derived/FIG2E_OTHER_INSECTS.md section 5) put that class of absence down to symbol-matching
# failure. For Pal1 in the bee it is not: an independent phylogenomic survey finds Apis encodes
# ONE PAL, as does Tribolium. The hollow symbol there is a TRUE NEGATIVE. Copy number in this
# family varies within the insects, so "the percentage of cells expressing Pal2" is not a
# well-posed question in a species that has no second PAL.
#
# Second, it explains why 7B2 is the one gene that behaves. 7B2 is the chaperone of the
# convertase (amon), not a member of the amidation cascade, and it is architecturally stable and
# single-copy. The genes that scatter are the ones whose family is labile. So the panel's pattern
# is not only a measurement artefact -- part of it is real gene-family evolution, and both causes
# point the same way: an absolute cross-species rate built on this cascade cannot be compared.
#
# AND A CAVEAT THAT BITES ANY TRANSCRIPTOMIC VERSION OF THIS. The same paper notes that
# "alternative splicing of the primary transcript leads to the production of single domain
# proteins, so transcriptomic data alone may be inconclusive with respect to the presence or
# absence of genes encoding bifunctional PAM". Single-cell counts cannot resolve architecture.
#
# The three cascade members are daggered in the panel and the dagger is explained in the sidecar.
CS_GENE_ORDER <- c("7B2", "amon", "Phm", "svr", "Pal2", "Pal1", "Nplp1")

# PHM and the two PALs: the amidation cascade, fused into a single PAM gene in vertebrates and of
# varying copy number among arthropods (Attenborough et al. 2012).
CS_AMIDATION <- c("Phm", "Pal1", "Pal2")

# Purple for the spider because it is the one arm with a reciprocal-best-hit mapping and the one
# non-insect; the three insects take the qualitative palette in fetch order.
# From settings/paper_colours.csv (criterion 12; hexes moved there 2026-10-07), read lazily so
# the file can be sourced before get_colours.R.
CS_COLS <- c(ant = NA, honeybee = NA, mosquito = NA, spider = NA)
.cs_cols <- function() vapply(names(CS_COLS), paper_col, character(1))

.cs_read <- function() {
  need <- c("data/derived/fig2a_rule_candidates.csv", "data/derived/fig2_bee_vs_fly_per_gene.csv",
            "data/derived/fig2_ant_rates.csv", "data/derived/fig2_aedes_rates.csv",
            "data/derived/fig2_spider_rates.csv")
  miss <- need[!file.exists(need)]
  if (length(miss))
    stop("cross-species panel: missing input(s): ", paste(miss, collapse = ", "),
         ". data/PROVENANCE.tsv names each one's producer (fig2_spider_rates.csv: R/process/fig2_spider_rates.R,",
         " partial: its thinning step needs the authors' non-public Seurat object); background in",
         " data/derived/FIG2E_OTHER_INSECTS.md.", call. = FALSE)

  flyraw <- read.csv(need[1], stringsAsFactors = FALSE)
  bee <- read.csv(need[2], stringsAsFactors = FALSE)
  ant <- read.csv(need[3], stringsAsFactors = FALSE)
  mos <- read.csv(need[4], stringsAsFactors = FALSE)
  spi <- read.csv(need[5], stringsAsFactors = FALSE)

  # The fly table is long (region x rule); take the single-gene `detected` rows and pivot. Insist
  # on a complete 7 x 3 grid rather than letting a missing region become a silently shorter band.
  f <- flyraw[flyraw$kind == "detected" & flyraw$rule %in% CS_GENE_ORDER, ]
  pick <- function(g, reg) {
    v <- f$pct[f$rule == g & f$region == reg]
    if (length(v) != 1)
      stop(sprintf("cross-species panel: expected exactly 1 fly row for %s / %s, got %d",
                   g, reg, length(v)), call. = FALSE)
    v
  }
  fly <- data.frame(
    gene      = CS_GENE_ORDER,
    fly_optic = vapply(CS_GENE_ORDER, pick, numeric(1), reg = "optic lobe"),
    fly_brain = vapply(CS_GENE_ORDER, pick, numeric(1), reg = "central brain"),
    fly_cord  = vapply(CS_GENE_ORDER, pick, numeric(1), reg = "nerve cord"),
    stringsAsFactors = FALSE)
  stopifnot(nrow(fly) == length(CS_GENE_ORDER), !anyNA(fly[, -1]))
  long <- rbind(
    data.frame(gene = bee$gene, species = "honeybee", pct = bee$bee),
    data.frame(gene = ant$gene, species = "ant",      pct = ant$pct),
    data.frame(gene = mos$gene, species = "mosquito", pct = mos$aedes_pct),
    data.frame(gene = spi$gene, species = "spider",   pct = spi$pct))
  long <- long[long$gene %in% CS_GENE_ORDER, ]

  # A gene absent from a species' table is a MISSING MAPPING, not a zero. Make that explicit by
  # completing the grid and carrying NA through rather than letting the join drop the row.
  grid <- expand.grid(gene = CS_GENE_ORDER, species = names(CS_COLS),
                      stringsAsFactors = FALSE)
  long <- merge(grid, long, by = c("gene", "species"), all.x = TRUE)
  long$gene <- factor(long$gene, levels = rev(CS_GENE_ORDER))
  long$species <- factor(long$species, levels = names(CS_COLS))
  fly <- fly[match(CS_GENE_ORDER, fly$gene), ]
  fly$gene <- factor(fly$gene, levels = rev(CS_GENE_ORDER))
  list(fly = fly, long = long)
}

# h_main 2.4 keeps S4 under the 9 in cap; seven gene rows keep a 15 pt pitch at 2.4.
if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_crossspecies_rule_panel <- function(slot_in = PAGE_W / 2, h_main = 2.08) {   # h_main 2.08 with the key below the plot, matching row-mate s3f_pooled_pmf; slot_in defaults to the half-width slot
  d <- .cs_read()
  fly <- d$fly; long <- d$long
  NDX <- -2.2                                  # the hollow "no ortholog" slot, left of zero

  ok  <- long[!is.na(long$pct), ]
  nd  <- long[is.na(long$pct), ]
  nd$pct <- NDX

  p <- ggplot2::ggplot() +
    # THE FLY'S OWN MARKS ARE KEYED (style review 2026-11-09): band and tick are tiles with a fill key, so the
    # Drosophila range and nerve-cord value sit on the key line below the species.
    ggplot2::geom_tile(
      data = fly, ggplot2::aes(y = gene, x = (fly_optic + fly_brain) / 2,
                               width = pmax(abs(fly_brain - fly_optic), 0.6), fill = "range"), height = 0.36) +
    # the cord tick is a thin TILE, not shape 124: that shape is a '|' text glyph (it measured 4.9 pt as type)
    ggplot2::geom_tile(data = fly, ggplot2::aes(x = fly_cord, y = gene, fill = "cord"), width = 0.5, height = 0.5) +
    ggplot2::scale_fill_manual(values = c(range = paper_col("fly_range_band"), cord = paper_col("fly_range_tick")),
                               breaks = c("range", "cord"), name = NULL,
                               labels = c(range = expression(italic("Drosophila")~"optic–brain range"),
                                          cord  = expression(italic("Drosophila")~"nerve cord")),
                               guide = guide_house_keys(nrow = 1, order = 2, override.aes = list(shape = NA))) +   # no species glyph on the fly swatches
    ggplot2::geom_point(data = nd, ggplot2::aes(x = pct, y = gene, colour = species,
                                                shape = species),
                        size = 1.7, fill = NA, stroke = 0.7, show.legend = TRUE) +
    ggplot2::geom_point(data = ok, ggplot2::aes(x = pct, y = gene, colour = species,
                                                shape = species),
                        size = 1.9, stroke = 0.3) +
    # the unlabelled dotted separator under 7B2 is DROPPED (review should-fix S5 j); 7B2 still leads the order.
    # The two-line key (gray bar, tick, n.o., dagger) moved to the subtitle, i.e. the legend (ASB 2026-11-03, todo S5j).
    # SPECIES IN THEIR PALETTE KEYS (colour restore, ASB 2026-10-16), with shape kept as a
    # second, greyscale-safe channel; colour and shape share the key.
    ggplot2::scale_colour_manual(values = .cs_cols(), name = NULL) +
    ggplot2::scale_shape_manual(values = c(ant = 16, honeybee = 17, mosquito = 15, spider = 18),
                                name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(NDX, seq(0, 100, 20)), labels = c("n.o.", "", seq(20, 100, 20)),   # '0' unlabelled: it touched 'n.o.' 
                                limits = c(NDX - 2, 100)) +
    # The dagger marks the amidation cascade, whose gene architecture varies between animals
    # (see the header and the sidecar). Appending it to the tick label costs no page width.
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.6, 0.6)),   # the in-plot key is gone (2026-11-03)
      labels = function(x) ifelse(x %in% CS_AMIDATION, paste0(x, " \u2020"), x)) +
    # A TITLE AND A WHAT-IT-SHOWS SENTENCE (review 2026-11-04): with the key alone, the collected
    # legend for S4(g) was a fragment that never said what the panel draws. Both are stripped from _main.
    ggplot2::labs(x = "neurons detecting the gene (%)", y = NULL,
                  title = "Machinery-gene detection in four other arthropods, against the fly",
                  subtitle = paste0("Percentage of neurons detecting each processing-machinery gene and ",
                                    "Nplp1 in single-cell atlases of four other arthropods (color and ",
                                    "shape, species), beside the fly's own range. ",
                                    "Gray bar: fly optic-brain range; |: fly nerve cord; ",
                                    "n.o.: no ortholog; \u2020: amidation enzyme.")) +
                   # gene names italic
    # KEYS BELOW THE PLOT (style spec 2026-11-09): species on one line, the fly's own marks on the next.
    theme_house(legend = "bottom") +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"),
                   legend.box = "vertical", legend.box.just = "left", legend.spacing.y = grid::unit(1, "pt")) +
    ggplot2::guides(colour = guide_house_keys(nrow = 1, order = 1), shape = guide_house_keys(nrow = 1, order = 1))

  # SAVED AT slot_in / 0.625 so the plot fills its slot: panel() pads a narrower asset, it does
  # not scale it up.
  save_panel(p, "crossspecies_rule_consistency", .hx_w(slot_in), 3.0,
             fig = "figure_1", h_main = h_main)

  # ---- the sidecar: both scales, and the amon control ------------------------------------
  w <- reshape(ok[, c("gene", "species", "pct")], idvar = "gene",
               timevar = "species", direction = "wide")
  names(w) <- sub("^pct\\.", "", names(w))
  w <- w[match(CS_GENE_ORDER, as.character(w$gene)), ]
  ins <- c("ant", "honeybee", "mosquito")
  lg <- function(x) { x <- pmin(pmax(x/100, 1/2/22194), 1 - 1/2/22194); log(x/(1 - x)) }
  tab <- data.frame(
    gene          = CS_GENE_ORDER,
    fly_optic     = fly$fly_optic[match(CS_GENE_ORDER, as.character(fly$gene))],
    fly_brain     = fly$fly_brain[match(CS_GENE_ORDER, as.character(fly$gene))],
    ant           = round(w$ant, 2),
    honeybee      = round(w$honeybee, 2),
    mosquito      = round(w$mosquito, 2),
    spider        = round(w$spider, 2))
  im <- apply(tab[, ins], 1, function(v) { v <- v[is.finite(v)]
                                           if (!length(v)) NA else max(v) - min(v) })
  il <- apply(tab[, ins], 1, function(v) { v <- v[is.finite(v)]
                                           if (!length(v)) NA else max(lg(v)) - min(lg(v)) })
  tab$insect_spread       <- round(im, 1)
  tab$insect_logit_spread <- round(il, 2)

  write_stat_sidecar(
    file.path("figures", "figure_1", "links", "crossspecies_rule_consistency"),
    # A stats sidecar is what a reader cites from, and nothing checks a sidecar's self-description
    # against the assembler. The ASSET NAME is the stable identifier, the letter is not, so the
    # name is given first and the letter second.
    "crossspecies_rule_consistency -- S4(e) at time of writing: does the rule's readout transfer to other arthropods?",
    lines = c(
      "WHAT IS PLOTTED. Percentage of neurons detecting each gene after binomial thinning to a",
      "common 2,817 UMI depth. Gray band, the fly's optic-to-central-brain range; gray tick, the",
      "fly nerve cord. One point per species; the spider is drawn as a diamond because it is the",
      "only arm with a published RECIPROCAL-BEST-HIT mapping (Jin 2023 supplementary data 1).",
      "A HOLLOW symbol left of zero means NO ORTHOLOG MAPPED -- not detected in zero cells.",
      "",
      "THE READING. 7B2 is the only gene consistent across the three insects. Every other gene",
      "spans far more than a conserved processing enzyme plausibly should between insect brains,",
      "so the spread is read as gene-assignment failure, not biology. The spider breaks even 7B2.",
      "",
      "THE CEILING OBJECTION (ASB, 2026-09-30: \"Is it just that 7B2 is almost ubiquitous?\").",
      "Tested on the logit scale, which makes a proportion near 0.8 comparable to one near 0.15.",
      "7B2 is rank 1 on BOTH scales. And amon is the internal control: it sits at a near-identical",
      "mean prevalence to 7B2, so the same ceiling compression is available to it, yet its logit",
      "spread is several times larger. Near-ubiquity therefore does not explain 7B2's tightness.",
      "",
      "WHAT THIS PANEL DOES NOT SUPPORT. A cross-species COUNT of peptidergic neurons. The rule is",
      "a relative instrument calibrated against a fly connectome at a fly-specific depth, and no",
      "connectome exists in any of these species, so a transferred absolute number is uncheckable",
      "in principle. See data/derived/FIG2E_OTHER_INSECTS.md section 5.",
      "",
      "Per-gene values (%), and the spread among the three INSECTS on both scales:",
      ""),
    table = tab)
  invisible(TRUE)
}