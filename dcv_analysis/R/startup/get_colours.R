# get_colours.R -- the paper's colours. settings/paper_colours.csv is the only source of colour.
# Defines paper.cols (hex named by label), paper.settings (the CSV), lacroix (base hexes by name),
# and the lookups paper_col() and paper_cols_of_type(). Sourced by startup.R and load_light.R.

# Colour vector, keyed by label
paper.settings = read.csv("settings/paper_colours.csv")
paper.cols = paper.settings$hex
names(paper.cols) = paper.settings$label
paper.cols = paper.cols[order(names(paper.cols))]
paper.cols = paper.cols[!is.na(names(paper.cols))]

# paper.cols is keyed on label alone, so a label carrying two different hexes silently takes the
# first. Warn about those; labels repeated with the SAME hex (spelling aliases) are deliberate.
.dup_n <- tapply(toupper(trimws(paper.settings$hex)), paper.settings$label,
                 function(h) length(unique(h)))
.dup_lab <- names(.dup_n)[!is.na(.dup_n) & .dup_n > 1]
if (length(.dup_lab))
  warning("paper_colours.csv: ", length(.dup_lab), " label(s) carry TWO different hexes, so every ",
          "lookup silently takes whichever sorts first -- ", paste(sort(.dup_lab), collapse = ", "),
          ". Where a call site means one TYPE, use paper_col(key, type = ...) or paper_cols_of_type(type).",
          call. = FALSE)
rm(.dup_n, .dup_lab)

# LaCroix base colours, by name
lacroix = c("#C70E7B", "#FC6882", "#007BC3", "#54BCD1", "#EF7C12", "#F4B95A",
            "#009F3F", "#8FDA04", "#AF6125", "#F4E3C7", "#B25D91", "#EFC7E6",
            "#EF7C12", "#F4B95A", "#C23A4B", "#FBBB48", "#EFEF46", "#31D64D",
            "#132157","#EE4244", "#D72000", "#1BB6AF")
names(lacroix) = c("purple", "pink",
                   "blue", "cyan",
                   "darkorange", "paleorange",
                   "darkgreen", "green",
                   "brown", "palebrown",
                   "mauve", "lightpink",
                   "orange", "midorange",
                   "darkred", "darkyellow",
                   "yellow", "palegreen",
                   "navy","cerise",
                   "red", "marine")

#' A colour from the palette by key; stops if the key is missing (never fall back to a call-site hex).
#' `type` picks the row with that `type` for labels that carry two hexes (e.g. `sensory` is both a
#' flow and a super_class colour); without it the first CSV row wins.
paper_col <- function(key, type = NULL) {
  if (!is.null(type)) {
    hit <- paper.settings$hex[paper.settings$label == key & paper.settings$type == type]
    if (!length(hit))
      stop("paper_col('", key, "', type = '", type, "'): no such row in settings/paper_colours.csv")
    return(hit[[1]])
  }
  v <- tryCatch(paper.cols[[key]], error = function(e) NULL)
  if (is.null(v) || is.na(v))
    stop("paper_col('", key, "'): not in settings/paper_colours.csv -- add it there rather than ",
         "typing a hex at the call site")
  v
}

#' The palette restricted to one `type`, as a named vector, for column-driven lookups such as
#' `paper_cols_of_type("super_class")[d$super_class]`.
paper_cols_of_type <- function(type) {
  s <- paper.settings[paper.settings$type == type, ]
  if (!nrow(s)) stop("paper_cols_of_type('", type, "'): no rows of that type in paper_colours.csv")
  stats::setNames(s$hex, s$label)
}
