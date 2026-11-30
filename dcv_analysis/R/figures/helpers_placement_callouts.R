# Figure 3 call-out set (ASB 2026-11-19 via the Figure 3 coordinator: "SAME CALL-OUT SET in i, k, m and the new g").
# Named on every Figure 3 type panel, and nothing else; neurosecretory types as a group (open diamonds + one group label).
# Call-outs are drawn as ink rings (shape 21, no fill) with ink labels on every panel; a type absent from a panel's data is
# said so in its sidecar.
# The set is READ from data/derived/kind_placement/placement_callout_types.csv
# (R/analysis/placement_callout_types.R): the anchors + types that are outliers in >= 2 families (scope "all"); the cytoneme tiles
# (scope "3d,3e") only on 3d and 3e. FIG3_CALLOUT_CORE = every non-SIFa name of scope "all".
.fig3_co <- utils::read.csv("data/derived/kind_placement/placement_callout_types.csv", comment.char = "#", stringsAsFactors = FALSE)
.fig3_co <- .fig3_co[.fig3_co$include %in% TRUE, ]
FIG3_CALLOUT_CLOCK <- c("s-LNv", "l-LNv", "DN1a", "DN1pA")
FIG3_SIFA          <- c("DNc01", "DNc02")
FIG3_CALLOUT_CORE  <- setdiff(.fig3_co$cell_type[.fig3_co$scope == "all"], FIG3_SIFA)
FIG3_TILES         <- .fig3_co$cell_type[.fig3_co$scope == "3d,3e"]
#' Display label of a call-out type (SIFa for DNc01 / DNc02, s-LNv for the split s-LNv_a / s-LNv_b, the dagger for IbSpsP).
fig3_label <- function(ct) { lab <- .fig3_co$label[match(ct, .fig3_co$cell_type)]
  lab[ct %in% c("s-LNv_a", "s-LNv_b")] <- "s-LNv"; lab[ct %in% FIG3_SIFA] <- "SIFa"; ifelse(is.na(lab), ct, lab) }
FIG3_SIFA_LAB      <- "SIFa"
FIG3_NSC_LAB       <- "neurosecretory"
FIG3_RING          <- list(shape = 21, size = 1.7, stroke = 0.35)

#' Sidecar line: which call-out types a panel's data holds, and which it does not (and, if given, why).
placement_callout_line <- function(present, why = NULL) {
  want <- c(FIG3_CALLOUT_CORE, FIG3_SIFA)
  if (any(c("s-LNv_a", "s-LNv_b") %in% present)) present <- c(present, "s-LNv")
  miss <- setdiff(want, present)
  paste0("Call-out set (data/derived/kind_placement/placement_callout_types.csv, scope all; ASB 2026-11-19 'independent families'): ", paste(want, collapse = ", "),
         " (SIFa = DNc01 + DNc02, one label); neurosecretory as a group. ",
         if (length(miss)) paste0("ABSENT from this panel's data: ", paste(miss, collapse = ", "), if (!is.null(why)) paste0(" (", why, ")"), ".")
         else "All present.")
}
