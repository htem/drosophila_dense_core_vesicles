# Shared reliability key for type-level panels (Figure 3, S11, S12; ASB 2026-11-11: "i don't think we should use a
# threshold for inclusion. Many highly peptidergic cell types are rare"). Every type is drawn; how many neurons stand
# behind a point is encoded by its SIZE and ALPHA together, on one log scale with the same breaks on every panel, so the
# key reads the same wherever it appears. Use:
#   ggplot(T, aes(x, y, size = n, alpha = n)) + geom_point(shape = 16, stroke = 0) + scale_size_n() + scale_alpha_n() +
#     theme_house() + n_key(pos = c(0.02, 0.98))
# Highlighted points (exemplars, named types) keep their own fixed size and are drawn on top without the mapping.
# Panels that draw pairs (type x partner) map min(neurons left, right) and say so in the key title (`title =`).

N_KEY_BREAKS <- c(1, 3, 10, 30)
N_KEY_LIMITS <- c(1, 100)               # 100+ neurons print at the largest size (squished)
N_KEY_SIZE   <- c(0.45, 1.9)            # ggplot size (mm) at the saved size; 0.625 print scale -> 0.28-1.2 mm
N_KEY_ALPHA  <- c(0.35, 0.9)
N_KEY_TITLE  <- "neurons"

scale_size_n <- function(title = N_KEY_TITLE, range = N_KEY_SIZE)
  ggplot2::continuous_scale("size", palette = scales::rescale_pal(range), name = title, transform = "log10",
                            limits = N_KEY_LIMITS, breaks = N_KEY_BREAKS, labels = as.character(N_KEY_BREAKS), oob = scales::squish)

scale_alpha_n <- function(title = N_KEY_TITLE, range = N_KEY_ALPHA)
  ggplot2::continuous_scale("alpha", palette = scales::rescale_pal(range), name = title, transform = "log10",
                            limits = N_KEY_LIMITS, breaks = N_KEY_BREAKS, labels = as.character(N_KEY_BREAKS), oob = scales::squish)

#' The key's guide: drawn INSIDE the panel (other guides of the panel stay where theme_house put them). compact = title
#' above the keys (narrow panels).
guide_n <- function(compact = FALSE, colour = house_col("mark_dark"), position = "inside", tight = FALSE) {
  th <- NULL
  if (compact) th <- ggplot2::theme(legend.title.position = "top", legend.key.spacing.x = grid::unit(1, "pt"),
                                    legend.title = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), vjust = 0))
  if (tight) th <- (if (is.null(th)) ggplot2::theme() else th) +      # narrow slots: keys and labels close together
    ggplot2::theme(legend.key.spacing.x = grid::unit(0.5, "pt"), legend.key.width = grid::unit(3, "pt"),
                   legend.text = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), margin = ggplot2::margin(0, 1, 0, 0.5)))
  ggplot2::guide_legend(position = position, override.aes = list(colour = colour, shape = 16), theme = th)
}

#' Add after the scales and theme_house(): the merged size + alpha key inside the panel, anchored at `pos` (npc).
n_key <- function(pos = c(0.02, 0.98), compact = FALSE, colour = house_col("mark_dark"), where = c("inside", "bottom"), tight = FALSE) {
  where <- match.arg(where)
  list(ggplot2::guides(size = guide_n(compact, colour, where, tight), alpha = guide_n(compact, colour, where, tight)),
       if (where == "inside") ggplot2::theme(legend.position.inside = pos, legend.justification.inside = pos)
       else ggplot2::theme(legend.justification.bottom = "left"))
}

#' Text for sidecars: the key's definition, identical on every panel.
N_KEY_TXT <- paste("Point size and opacity = neurons behind the point (one log scale, keys 1, 3, 10, 30; >= 100 at the largest size),",
                   "the same key on every Figure 3 / S11 / S12 type panel. No type-size floor (ASB 2026-11-11).")
