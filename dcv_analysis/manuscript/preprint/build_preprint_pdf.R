# build_preprint_pdf.R -- one bioRxiv-ready PDF: the manuscript text, then every figure followed by its legend.
#
#   Rscript manuscript/preprint/build_preprint_pdf.R     # writes manuscript/preprint/dcv_biorxiv_v2_<date>.pdf and a
#                                                     # ghostscript-compressed _compressed.pdf, copied to the
#                                                     # tracked dcv_preprint_compressed.pdf; pending Doc
#                                                     # suggestions are shown accepted, with a warning
#   ... --reject-suggestions   # pending suggestions shown rejected instead
#   ... --no-compress          # skip the compressed copy (and leave the tracked draft alone)
#   env: DCV_MANUSCRIPT_DOC_ID (or a manuscript_doc_id row in data/private/keys.csv), the manuscript Google Doc;
#        BX_VERSION (default "v2"), the bioRxiv version in the file name; BX_SUFFIX, appended after the date
#
# 1. Doc -> .docx -> strip hyperlinks, colour, highlights and comment anchors, drop the tab-name page ->
#    upload as a temporary Google Doc -> export PDF -> delete the temporary Doc. (Drive cannot export a
#    PDF without links.) A link left in the text stops the build.
# 2. Drop the to-do pages: from the first page whose first line is TODO_HEADING to the end. Stops if the
#    heading is not at the top of a page (add a page break before it in the Doc).
# 3. Figures: figures/figure_*/figure_1..N_MAIN.pdf and figure_S1..SN.pdf (_fafbcell variants skipped). A missing or
#    duplicated page stops the build.
# 4. Layout: the Doc holds two legend blocks, in the order main legends, a section (STAR Methods), supplemental
#    legends, a section (references). The PDF is the text without either block, then each figure followed by its
#    legend on the next page, in the Doc's legend order. Unmatched legends or pages, or another order, stop the build.
#
# Output PDFs are gitignored (root .gitignore, manuscript/preprint/*.pdf): they are about 85 MB and regenerable.
# The one exception is dcv_preprint_compressed.pdf (~21 MB), the tracked current draft.
# Auth: googledrive with the cached token for DCV_GSHEET_EMAIL, the account numbers.R uses.

suppressPackageStartupMessages({ library(googledrive); library(pdftools); library(qpdf); library(xml2) })

# the manuscript Google Doc: $DCV_MANUSCRIPT_DOC_ID, else the manuscript_doc_id row of data/private/keys.csv (name,value)
DOC_ID <- Sys.getenv("DCV_MANUSCRIPT_DOC_ID", "")
if (!nzchar(DOC_ID) && file.exists("data/private/keys.csv")) {
  keys <- utils::read.csv("data/private/keys.csv", colClasses = "character")
  DOC_ID <- c(keys$value[keys$name == "manuscript_doc_id"], "")[1]
}
if (!nzchar(DOC_ID)) stop("no manuscript Doc id: set DCV_MANUSCRIPT_DOC_ID or add a manuscript_doc_id row to data/private/keys.csv")
TODO_HEADING <- "TODOS"   # the first line of the to-do page
N_MAIN       <- 7
OUT_DIR      <- "manuscript/preprint"
args         <- commandArgs(trailingOnly = TRUE)
stopifnot(file.exists("R/startup/startup.R"))   # run from the repo root

# ---- 1. the Doc, as PDF, without links or comments --------------------------------------------
# Unwrap <w:hyperlink> in one .docx part, stripping the link styling from the runs it held. Returns the count.
# A var/<name> link first takes its value from manuscript/preprint/numbers.csv, as updateHyperlinkVariables does in
# the Doc, so the PDF carries the current numbers even before the Apps Script has run (--keep-doc-numbers: skip).
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a
NUMBERS <- utils::read.csv("manuscript/preprint/numbers.csv", colClasses = "character", check.names = FALSE)
NUMBERS <- stats::setNames(NUMBERS$value, NUMBERS$variable_name)
refresh  <- !"--keep-doc-numbers" %in% args
n_var <- c(refreshed = 0L, unchanged = 0L, absent = 0L)
n_field <- 0L   # complex-field (fldChar) links removed
strip_links_part <- function(f) {
  x <- read_xml(f); ns <- xml_ns(x)
  hl <- xml_find_all(x, "//w:hyperlink", ns)
  rels_f <- file.path(dirname(f), "_rels", paste0(basename(f), ".rels"))
  target <- if (file.exists(rels_f)) { r <- read_xml(rels_f); rr <- xml_children(r)
    stats::setNames(xml_attr(rr, "Target"), xml_attr(rr, "Id")) } else character()
  for (h in hl) {
    v <- sub("^.*var/([A-Za-z0-9_]+)/?$", "\\1", target[xml_attr(h, "r:id", ns)] %||% "")
    if (refresh && !is.na(v) && nzchar(v) && v != (target[xml_attr(h, "r:id", ns)] %||% "")) {
      ts <- xml_find_all(h, ".//w:t", ns); val <- NUMBERS[v]
      if (is.na(val) || !nzchar(val) || val == "NA") n_var["absent"] <<- n_var["absent"] + 1L
      else if (length(ts) && paste(xml_text(ts), collapse = "") == val) n_var["unchanged"] <<- n_var["unchanged"] + 1L
      else if (length(ts)) { xml_text(ts[[1]]) <- val; for (t in ts[-1]) xml_text(t) <- ""
        n_var["refreshed"] <<- n_var["refreshed"] + 1L }
    }
    xml_remove(xml_find_all(h, ".//w:rPr/w:color | .//w:rPr/w:u | .//w:rPr/w:rStyle[@w:val='Hyperlink']", ns))
    for (k in xml_children(h)) xml_add_sibling(h, k, .where = "before")
    xml_remove(h)
  }
  # Complex-field links (w:fldChar begin / w:instrText HYPERLINK / separate / result runs / end), which some Doc
  # edits (API relinks, Paperpile citations inside suggestions) export instead of w:hyperlink: drop the field
  # machinery and keep the result runs as plain text.
  depth <- 0L; is_link <- FALSE; in_result <- FALSE; drop <- list(); result <- list()
  for (r in xml_find_all(x, "//w:r", ns)) {
    fc <- xml_attr(xml_find_first(r, "./w:fldChar", ns), "fldCharType")
    it <- xml_find_first(r, "./w:instrText", ns)
    if (!is.na(fc) && fc == "begin") { depth <- depth + 1L; if (depth == 1L) { is_link <- FALSE; in_result <- FALSE } }
    if (depth == 1L && !inherits(it, "xml_missing") && grepl("HYPERLINK", xml_text(it))) is_link <- TRUE
    if (depth == 1L && is_link && (!is.na(fc) || !inherits(it, "xml_missing"))) drop[[length(drop) + 1L]] <- r
    else if (depth == 1L && is_link && in_result) result[[length(result) + 1L]] <- r
    if (!is.na(fc) && fc == "separate" && depth == 1L) in_result <- TRUE
    if (!is.na(fc) && fc == "end") { depth <- max(0L, depth - 1L); if (depth == 0L && is_link) n_field <<- n_field + 1L }
  }
  for (r in result) xml_remove(xml_find_all(r, "./w:rPr/w:u | ./w:rPr/w:color | ./w:rPr/w:rStyle[@w:val='Hyperlink']", ns))
  for (r in drop) xml_remove(r)
  # All text black, nothing highlighted: drop run colour, highlight and shading
  xml_remove(xml_find_all(x, "//w:rPr/w:color | //w:rPr/w:highlight | //w:rPr/w:shd | //w:pPr/w:shd", ns))
  # comment anchors: the PDF never shows comments, but the temporary Doc should not carry them either
  xml_remove(xml_find_all(x, "//w:commentRangeStart | //w:commentRangeEnd | //w:r[w:commentReference]", ns))
  if (length(xml_find_all(x, "//w:hyperlink | //w:fldSimple[contains(@w:instr,'HYPERLINK')] | //w:instrText[contains(.,'HYPERLINK')]", ns)))
    stop("links survive in ", basename(f), " after stripping")
  write_xml(x, f, options = "no_declaration"); length(hl)
}
drive_auth(email = Sys.getenv("DCV_GSHEET_EMAIL"))
work <- tempfile("biorxiv_"); dir.create(work)
docx <- file.path(work, "doc.docx")
drive_download(as_id(DOC_ID), path = docx, type = "docx", overwrite = TRUE)
unz <- file.path(work, "x"); utils::unzip(docx, exdir = unz)
parts <- list.files(file.path(unz, "word"), pattern = "^(document|header[0-9]*|footer[0-9]*|footnotes|endnotes)\\.xml$",
                    full.names = TRUE)
n_links <- sum(vapply(parts, strip_links_part, 0L))
message(sprintf("hyperlinks removed: %d, plus %d complex-field links", n_links, n_field))
if (refresh) message(sprintf("var/ numbers from numbers.csv: %d refreshed, %d unchanged, %d not in numbers.csv (left as in the Doc)",
                             n_var["refreshed"], n_var["unchanged"], n_var["absent"]))
if (refresh && n_var["absent"] > 0) warning(n_var["absent"], " var/ link(s) have no value in numbers.csv; the Doc's text is kept for them.", call. = FALSE)
# A tabbed Doc's .docx opens with a page holding only the tab name: drop the first paragraph if its text is
# exactly the Doc's name.
dx_f <- file.path(unz, "word", "document.xml"); dx <- read_xml(dx_f); dns <- xml_ns(dx)
p1 <- xml_find_first(dx, "//w:body/w:p", dns)
doc_name <- drive_get(as_id(DOC_ID))$name
if (identical(trimws(xml_text(p1)), doc_name) && length(xml_find_all(p1, ".//w:sectPr", dns))) {
  xml_remove(p1); write_xml(dx, dx_f, options = "no_declaration")
  message(sprintf("dropped the tab-name page (\"%s\")", doc_name))
} else warning("first paragraph is not the tab-name page (\"", substr(xml_text(p1), 1, 60),
               "\"); nothing dropped -- check page 1 of the output.", call. = FALSE)
# Pending suggestions arrive as tracked changes (w:ins / w:del): accept them by default, or
# reject with --reject-suggestions. Either way their count is a warning.
accept <- !"--reject-suggestions" %in% args
ins <- xml_find_all(dx, "//w:ins", dns); del <- xml_find_all(dx, "//w:del", dns)
if (length(ins) + length(del)) {
  warning(sprintf("the Doc has %d pending suggested insertion(s) and %d deletion(s); they are %s in this PDF.",
                  length(ins), length(del), if (accept) "ACCEPTED" else "REJECTED (--reject-suggestions)"),
          call. = FALSE)
  unwrap <- function(n) { for (k in xml_children(n)) xml_add_sibling(n, k, .where = "before"); xml_remove(n) }
  if (accept) { xml_remove(del); for (n in ins) unwrap(n) } else {
    xml_remove(ins)
    for (t in xml_find_all(dx, "//w:del//w:delText", dns)) xml_name(t) <- "t"   # keeps the w: namespace; "w:t" would write <w:w:t>
    for (n in del) unwrap(n)
  }
  xml_remove(xml_find_all(dx, "//w:rPrChange | //w:pPrChange", dns))   # suggested formatting: keep as shown
  write_xml(dx, dx_f, options = "no_declaration")
}
# Put every legend on its own page so the PDF can be cut into [figure, legend] pairs (done here because
# legend pushes rewrite the Doc's legend paragraphs). Two blocks: the main legends run from the "Figure Legends"
# heading to the next heading after the last main legend, the supplemental legends from their heading to the next
# heading after the last one; the two legend-section headings are dropped.
paras <- xml_find_all(dx, "//w:body/w:p", dns); ptxt <- trimws(xml_text(paras))
pstyle <- xml_attr(xml_find_first(paras, "./w:pPr/w:pStyle", dns), "val")
leg <- which(grepl("^Figure S?[0-9]+\\. ", ptxt) & is.na(pstyle))
blk <- which(ptxt %in% c("Figure Legends", "Supplemental Figure Legends") & grepl("^Heading", pstyle))
if (length(leg) == 0 || length(blk) != 2 || blk[1] > min(leg))
  stop("legend section not found as expected: ", length(leg), " legend heading(s), ", length(blk), " section heading(s)")
is_main <- !grepl("^Figure S", ptxt[leg])
if (!any(is_main) || all(is_main)) stop("expected main and supplemental legends: ", sum(is_main), " main, ", sum(!is_main), " supplemental")
after_of <- function(k) which(seq_along(paras) > k & grepl("^Heading", pstyle))[1]
after_main <- after_of(max(leg[is_main])); after <- after_of(max(leg))
if (is.na(after) || is.na(after_main)) stop("no heading after the last main or supplemental legend")
if (any(leg[!is_main] < after_main) || after_main == after) stop("legend blocks not in the order main, section, supplemental, section")
page_break_before <- function(p) {
  ppr <- xml_find_first(p, "./w:pPr", dns)
  if (inherits(ppr, "xml_missing")) { xml_add_child(p, "w:pPr", .where = 0); ppr <- xml_find_first(p, "./w:pPr", dns) }
  xml_remove(xml_find_all(ppr, "./w:pageBreakBefore", dns))
  anchor <- xml_find_all(ppr, "./w:pStyle | ./w:keepNext | ./w:keepLines", dns)
  if (length(anchor)) xml_add_sibling(anchor[[length(anchor)]], "w:pageBreakBefore", .where = "after")
  else xml_add_child(ppr, "w:pageBreakBefore", .where = 0)
}
for (k in c(leg, after_main, after)) page_break_before(paras[[k]])
xml_remove(paras[blk])
write_xml(dx, dx_f, options = "no_declaration")
leg_ids <- sub("^Figure (S?[0-9]+)\\. .*", "\\1", ptxt[leg])
message(sprintf("legends: %d main, %d supplemental, each on its own page; \"%s\" and \"%s\" start a page", sum(is_main),
                sum(!is_main), substr(ptxt[after_main], 1, 40), substr(ptxt[after], 1, 40)))
# styles carry colour too (headings, the Hyperlink character style): black them at the source
sty <- file.path(unz, "word", "styles.xml"); sx <- read_xml(sty)
xml_remove(xml_find_all(sx, "//w:rPr/w:color | //w:rPr/w:highlight | //w:rPr/w:shd", xml_ns(sx)))
write_xml(sx, sty, options = "no_declaration")
clean <- file.path(work, "clean.docx")
old_wd <- setwd(unz); utils::zip(clean, list.files(".", recursive = TRUE, all.files = TRUE), flags = "-qX"); setwd(old_wd)
tmp_doc <- drive_upload(clean, name = sprintf("dcv_biorxiv_build_TEMP_%s", format(Sys.time(), "%Y%m%d%H%M%S")),
                        type = "document", overwrite = FALSE)
doc_pdf <- file.path(work, "doc.pdf")
tryCatch(drive_download(tmp_doc, path = doc_pdf, type = "pdf", overwrite = TRUE),
         finally = drive_rm(tmp_doc))   # the temporary Doc is this script's own; never leave it in Drive
txt <- pdf_text(doc_pdf)
message(sprintf("Doc exported: %d pages", length(txt)))

# ---- 2. drop the to-do pages ---------------------------------------------------------------------
first_line <- vapply(strsplit(trimws(txt), "\n"), function(l) trimws(l[1]), "")
top <- which(first_line == TODO_HEADING)
any_hit <- which(grepl(paste0("(^|\n)\\s*", TODO_HEADING, "\\s*(\n|$)"), txt))
if (length(top) == 0 && length(any_hit) > 0)
  stop("the to-do heading \"", TODO_HEADING, "\" is on page ", any_hit[1], " but NOT at its top, so a page cut ",
       "would drop text above it. Insert a page break before it in the Doc and re-run.")
if (length(top) == 0) {
  # No to-do heading, so every page is kept. Warn: a renamed heading would put planning pages into the PDF.
  warning("to-do heading \"", TODO_HEADING, "\" not found in the Doc, so no page is dropped; check the last pages of the ",
          "output.", call. = FALSE)
  keep <- seq_along(txt)
} else {
  first <- top[1]
  keep <- seq_len(first - 1)
  message(sprintf("dropping pages %d-%d (the to-do list); keeping %d", first, length(txt), length(keep)))
}
body_pdf <- tempfile(fileext = ".pdf")
invisible(pdf_subset(doc_pdf, pages = keep, output = body_pdf))

# ---- 3. the figure pages ------------------------------------------------------------------------
main <- sprintf("figures/figure_%d/figure_%d.pdf", seq_len(N_MAIN), seq_len(N_MAIN))
miss <- main[!file.exists(main)]
if (length(miss)) stop("main figure page(s) missing: ", paste(miss, collapse = ", "))

supp_all <- Sys.glob("figures/figure_*/figure_S*.pdf")
supp_all <- supp_all[grepl("^figure_S[0-9]+\\.pdf$", basename(supp_all))]   # skips *_fafbcell.pdf
sn <- as.integer(sub("^figure_S([0-9]+)\\.pdf$", "\\1", basename(supp_all)))
dup <- sn[duplicated(sn)]
if (length(dup)) stop("supplement number(s) built twice: S", paste(sort(unique(dup)), collapse = ", S"),
                      "\n  ", paste(supp_all[sn %in% dup], collapse = "\n  "))
gap <- setdiff(seq_len(max(sn)), sn)
if (length(gap)) stop("supplement number(s) missing from figures/: S", paste(gap, collapse = ", S"))
supp <- supp_all[order(sn)]
message(sprintf("figures: %d main, %d supplementary (S1-S%d)", N_MAIN, length(supp), max(sn)))

# ---- 4. cut the Doc PDF: body, legends, back matter ---------------------------------------------
# A legend starts a page whose first line is "Figure N." / "Figure SN.", in the Doc's order; it runs to the
# page before the next legend; the last main legend runs to the page before the section between the two blocks, and
# the last supplemental legend to the page before the section after them.
fl_keep <- first_line[keep]
lstart <- vapply(leg_ids, function(id) {
  h <- which(startsWith(fl_keep, paste0("Figure ", id, ". "))); if (length(h) != 1) NA_integer_ else h }, 0L)
if (anyNA(lstart) || is.unsorted(lstart))
  stop("legend pages not found once each, in order: ", paste(leg_ids[is.na(lstart)], collapse = ", "))
# A heading starts a page if the page's first line ends with the heading's alphabetic tail: glyphs and no-break
# spaces ("STAR Methods" with a star) do not survive from the docx to the PDF text.
heading_page <- function(k, from) {
  tail <- trimws(sub(".*?([A-Za-z ]+)$", "\\1", ptxt[k]))
  which(seq_along(fl_keep) > from & endsWith(trimws(fl_keep), tail))[1]
}
next_sec <- heading_page(after, max(lstart))
if (is.na(next_sec)) stop("the section after the legends (\"", ptxt[after], "\") does not start a page")
mid_sec <- heading_page(after_main, max(lstart[is_main]))
if (is.na(mid_sec) || mid_sec > min(lstart[!is_main])) stop("the section after the main legends (\"", ptxt[after_main], "\") does not start a page")
lend <- c(lstart[-1] - 1L, next_sec - 1L); lend[sum(is_main)] <- mid_sec - 1L
body_pages <- c(seq_len(lstart[1] - 1L), mid_sec:(min(lstart[!is_main]) - 1L), next_sec:length(keep))

fig_pdf <- setNames(c(main, supp), c(as.character(seq_len(N_MAIN)), paste0("S", sort(sn))))
if (!setequal(names(fig_pdf), leg_ids))
  stop("legends in the Doc (", paste(setdiff(leg_ids, names(fig_pdf)), collapse = ","), " without a page) and pages on disk (",
       paste(setdiff(names(fig_pdf), leg_ids), collapse = ","), " without a legend) disagree")

# ---- 5. combine: text, then each figure followed by its legend --------------------------------------
part <- function(pages) { f <- tempfile(fileext = ".pdf"); invisible(pdf_subset(body_pdf, pages = pages, output = f)); f }
pieces <- part(body_pages)
for (k in seq_along(leg_ids)) {
  fp <- fig_pdf[[leg_ids[k]]]
  if (pdf_info(fp)$pages != 1) stop(fp, " is not one page")
  pieces <- c(pieces, fp, part(lstart[k]:lend[k]))
}
out <- file.path(OUT_DIR, sprintf("dcv_biorxiv_%s_%s%s.pdf", Sys.getenv("BX_VERSION", "v2"), format(Sys.Date(), "%Y-%m-%d"), Sys.getenv("BX_SUFFIX")))
invisible(pdf_combine(pieces, output = out))
n_out <- pdf_info(out)$pages
stopifnot(n_out == length(keep) + length(fig_pdf), length(body_pages) + sum(lend - lstart + 1L) == length(keep))
message(sprintf("wrote %s: %d pages (%d text, %d figures, %d legend), %.1f MB", out, n_out, length(body_pages),
                length(fig_pdf), sum(lend - lstart + 1L), file.size(out) / 2^20))

if (!"--no-compress" %in% args) {
  small <- sub("\\.pdf$", "_compressed.pdf", out)
  st <- system2("gs", c("-sDEVICE=pdfwrite", "-dCompatibilityLevel=1.6", "-dPDFSETTINGS=/printer",
                        "-dNOPAUSE", "-dQUIET", "-dBATCH", paste0("-sOutputFile=", small), out))
  if (st != 0 || !file.exists(small)) stop("ghostscript failed (exit ", st, ")")
  message(sprintf("wrote %s: %.1f MB", small, file.size(small) / 2^20))
  # The tracked draft. Only the compressed copy fits under the 50 MB commit limit; the root .gitignore
  # un-ignores this one exact path.
  current <- file.path(OUT_DIR, "dcv_preprint_compressed.pdf")
  if (!file.copy(small, current, overwrite = TRUE)) stop("could not copy ", small, " to ", current)
  message("updated ", current, " (tracked; commit it with the release)")
}
