#!/usr/bin/env Rscript
########################################################################
#### Figure 1a: the APDN3 render composited with the schematic artwork ####
########################################################################
# Composites Meet Zandawala's cell-biology artwork (figures/figure_1/schematic_source.pdf, a byte
# copy of schematic.ai) with a render of one known peptidergic FAFB neuron (APDN3) and its DCVs:
# neuron (left, frontal view, two zoom circles), soma cartoon (right, dashed cone from the soma),
# gene -> prepropeptide -> propeptide boxes (bottom band).
# Inputs: the artwork, figures/figure_1/links/cell_dcv_schematic_render_fafb.png and its .soma.csv
# sidecar (from build_schematic_render_asset()). Output: figures/figure_1/schematic.pdf.
# The artwork is rendered WITHOUT its 3 pt text (Ghostscript -dFILTERTEXT) and every label is
# re-set at >= 5 pt (ASB, 2026-10-13), keeping Meet's wording ("apparatus" spelling fixed; the
# in-box "Exon" labels dropped as too wide). Its dashed cone is erased and redrawn for the frontal view.
# The canvas is in print inches: CAN_W is panel (a)'s drawn width on figure 1, so 5 pt here is 5 pt
# in print. If the slot changes, change CAN_W and figure_1()'s A_INK_W_IN together; do not scale.
# Pixel positions are measured on the current artwork and render; checks below stop the build if
# either has been redrawn.
#   Rscript R/figures/composite_schematic.R

suppressMessages({ library(magick) })
# The artwork is flattened to grey plus one accent for DCV cargo (house_flatten_raster() in theme.R; ASB, 2026-10-16),
# so the schematic spends no colour on decoration. The accent is dcv_em amber, the color the render beside it draws DCVs
# in, so one panel has one DCV color (skill lesson 11). The render is drawn in its final colors and is not flattened.
source("R/startup/load_light.R")

SRC      <- "figures/figure_1/schematic_source.pdf"   # byte copy of schematic.ai
LEGACY   <- "figures/figure_1/schematic.pdf"
RENDER   <- "figures/figure_1/links/cell_dcv_schematic_render_fafb.png"
SOMA     <- "figures/figure_1/links/cell_dcv_schematic_render_fafb.soma.csv"
EXEMPLAR <- "APDN3"   # must match build_schematic_render_asset()'s default

# The render's file name is shared by every exemplar, so check its sidecar names the expected cell.
sm <- strsplit(readLines(SOMA), ",")[[1]]
if (!identical(sm[1], EXEMPLAR))
  stop("render sidecar ", SOMA, " says the render on disk is ", sm[1], ", not ", EXEMPLAR,
       ". Rebuild it with build_schematic_render_asset(\"", EXEMPLAR, "\") (and keep that ",
       "function's default in step with EXEMPLAR) rather than compositing the wrong neuron.")
if (!file.exists(SRC))
  stop(SRC, " is missing. It is a byte copy of figures/figure_1/schematic.ai (an .ai file IS a ",
       "PDF); `cp` it rather than compositing from an earlier composite.")
if (!nzchar(Sys.which("gs")))
  stop("Ghostscript (`gs`) is not on the PATH. It renders the artwork without its text; no ",
       "other renderer here can, and compositing the artwork WITH its 3 pt labels under the ",
       "re-set ones would print both.")

# ---- layout, in print inches -------------------------------------------------
DPI   <- 600
CAN_W <- 2.45; CAN_H <- 2.18
LAB_PT <- 5.2                      # every label; the floor is 5
SG <- 1.40                         # scale of the soma diagram
BOX_GAP_IN <- 0.15                 # horizontal gap between the three steps of the bottom band: holds the arrow between them
SB <- (CAN_W - 0.02 - 2 * BOX_GAP_IN) / 3 * 600 / (406 + 14)   # boxes fill the width (inner 406 px + pad)
DIA_X <- 1.41; DIA_Y <- 0.13       # diagram's top-left (of its 600-dpi crop frame)
BOX_X <- 0.01; BOX_Y <- 1.69       # the box band's top-left
NEU_X <- 0.05; NEU_Y <- 0.20; NEU_W <- 0.86     # neuron's top-left and width (its height follows from its ink)
NEU_X_MAX <- 0.93                  # the diagram's left-hand labels start here
CIRC_D <- 0.46                     # zoom circles: diameter
SOMA_C <- c(0.26, 1.24); AXON_C <- c(0.76, 1.24)    # and centres
# Windows on the render (px) holding each ring and nothing else dark but the nucleus; find_ring() measures inside them.
WIN_SOMA_ZOOM <- list(x = c(100L, 600L), y = c(1480L, 1960L))
WIN_AXON_ZOOM <- list(x = c(650L, 1160L), y = c(1480L, 1960L))
WIN_SOMA_SRC  <- list(x = c(60L, 250L), y = c(70L, 250L))
px <- function(inches) round(inches * DPI)

# ---- 1. the artwork without its text ------------------------------------------
tmp <- tempfile(fileext = ".png")
st <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dFILTERTEXT", "-sDEVICE=png16m", "-r600",
                      "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                      paste0("-sOutputFile=", tmp), SRC))
if (st != 0 || !file.exists(tmp)) stop("Ghostscript failed to render ", SRC)
pg <- image_read(tmp); unlink(tmp)
pi <- image_info(pg)
stopifnot(pi$width == 6000, pi$height == 4800)       # 720 x 576 pt at 600 dpi
ART_CROP <- c(x = 2859, y = 1255, w = 842, h = 618)   # the artwork's ink box at 600 dpi
art <- image_crop(pg, sprintf("%dx%d+%d+%d", ART_CROP[["w"]], ART_CROP[["h"]],
                              ART_CROP[["x"]], ART_CROP[["y"]]))
# the crop must hold ALL the ink and touch it on every side, or the artwork has moved
gry <- function(im) as.integer(image_data(image_convert(im, colorspace = "gray"), "gray"))[, , 1]
ink_all <- sum(gry(pg) < 250); a_g <- gry(art); ink_in <- a_g < 250
if (ink_all != sum(ink_in) || !any(ink_in[1, ]) || !any(ink_in[nrow(ink_in), ]) ||
    !any(ink_in[, 1]) || !any(ink_in[, ncol(ink_in)]))
  stop("the artwork's ink is no longer the 842 x 618 px box at (2859, 1255) this layout was ",
       "measured on (", sum(ink_in), " of ", ink_all, " ink pixels inside it). schematic.ai has ",
       "been re-drawn: re-measure ART_CROP and every label position below.")
rm(pg)

# 1a. erase the artwork's own cone (two dashed lines above the soma): only dark neutral pixels
#     within 9 px of either line, so the pink soma edge and grey ribosomes survive.
ab <- image_data(art, "rgb")                           # raw (3, W, H)
ch <- function(k) matrix(as.integer(ab[k, , ]), dim(ab)[2], dim(ab)[3])
vv <- pmax(ch(1), ch(2), ch(3)); mm <- pmin(ch(1), ch(2), ch(3))
xx <- row(vv); yy <- col(vv)
near_seg <- function(x0, y0, x1, y1, d = 9) {
  t <- pmin(1, pmax(0, ((xx - x0) * (x1 - x0) + (yy - y0) * (y1 - y0)) /
                        ((x1 - x0)^2 + (y1 - y0)^2)))
  (xx - (x0 + t * (x1 - x0)))^2 + (yy - (y0 + t * (y1 - y0)))^2 < d^2
}
# Neutral = saturation < 0.06 (the soma's pale pink is 0.11), so a dash's anti-aliased fringe goes too.
cone <- (near_seg(50, 62, 228, 4, d = 15) | near_seg(236, 104, 257, 14, d = 11)) &
        vv < 252 & ifelse(vv > 0, (vv - mm) / vv, 0) < 0.06
if (sum(cone) < 400)
  stop("only ", sum(cone), " pixels matched the artwork's dashed cone; it has moved, and the ",
       "old one would print beside the new.")
for (k in 1:3) { m <- ab[k, , ]; m[cone] <- as.raw(255); ab[k, , ] <- m }
art <- image_read(ab)
rm(vv, mm, xx, yy, cone)
DIA_PX <- 335                                          # the diagram is the crop's left 335 px,
BOX_PX <- 425                                          # the boxes everything right of 425
dia <- image_crop(art, sprintf("%dx%d+0+0", DIA_PX, ART_CROP[["h"]]))
box <- image_trim(image_crop(art, sprintf("%dx%d+%d+0", ART_CROP[["w"]] - BOX_PX,
                                          ART_CROP[["h"]], BOX_PX)))
bi <- image_info(box)
stopifnot(abs(bi$width - 414) <= 3, abs(bi$height - 482) <= 3)   # boxes start at crop (427, 92)
# The three box frames are redrawn larger (5 pt labels need more room) and each box's contents
# cut out of its own frame. Frames are found as rows that are dark almost edge to edge.
bg <- gry(box)
hrow <- which(rowMeans(bg < 120) > 0.9)
runs <- split(hrow, cumsum(c(1, diff(hrow) > 1)))
if (length(runs) != 6)
  stop("expected 6 horizontal frame lines in the gene/peptide boxes, found ", length(runs))
edge <- vapply(runs, function(r) c(min(r), max(r)), numeric(2))    # 2 x 6: top/bottom of each line
FRAME_PX <- max(edge[2, ] - edge[1, ]) + 1
inner <- lapply(1:3, function(k) {
  y0 <- edge[2, 2 * k - 1] + 1; y1 <- edge[1, 2 * k] - 1
  list(im = image_crop(box, sprintf("%dx%d+%d+%d", bi$width - 2 * (FRAME_PX + 1), y1 - y0 + 1,
                                    FRAME_PX + 1, y0 - 1)), h = y1 - y0 + 1)
})

# 1c. flatten (after the frame search, which flattening would shift by a pixel). DCVs = dark neutral
#     pixels mostly surrounded by the pale-pink cytoplasm (excludes nucleolus and arrows); they and the
#     yellow peptide segment of the precursor boxes (hue 45-75) take the accent colour.
.rgb <- image_data(dia, "rgb")
.c <- function(k) matrix(as.integer(.rgb[k, , ]), dim(.rgb)[2], dim(.rgb)[3]) / 255
.r <- .c(1); .g <- .c(2); .b <- .c(3)
.pink <- .r > 0.92 & .g > 0.80 & .g < 0.93 & .b > 0.76 & .b < 0.92 & (.r - .b) > 0.05
.pk <- image_read(array(as.raw(255 * .pink), dim = c(1, dim(.pink))))
.pk <- image_blur(.pk, radius = 0, sigma = 7)
.pkf <- matrix(as.integer(image_data(.pk, "gray")[1, , ]), dim(.pink)) / 255
.mx <- pmax(.r, .g, .b)
.dots <- .mx < 0.50 & (.mx - pmin(.r, .g, .b)) < 0.12 & .pkf > 0.30
# A DCV is a round dot. The gate also takes the stretches of leader line and nuclear rim that cross pink, so they printed in
# the DCV color; opening with a disk wider than a line and narrower than a dot drops them, and the dilation restores the dots.
.dm <- image_read(array(as.raw(255 * .dots), dim = c(1, dim(.dots))))
.dm <- image_morphology(image_morphology(.dm, "Open", "Disk:2"), "Dilate", "Disk:2")
.dots <- .dots & matrix(as.integer(image_data(.dm, "gray")[1, , ]), dim(.dots)) > 127
if (sum(.dots) < 200)
  stop("found only ", sum(.dots), " DCV-dot pixels in the artwork; its colors have changed, ",
       "and the DCVs would print gray -- re-measure the pink gate.")
DCV_COL <- paper_col("dcv_em")
# The three half-dots on the release site's lower membrane are release sites (ASB 2026-11-09: "should be in red as
# they indicate release sites"): dark neutral pixels in their box (crop px x 66-104, y 555-570; the secretion arrow
# starts below y 571), drawn in the presynapse red after flattening.
.rel <- .mx < 0.60 & (.mx - pmin(.r, .g, .b)) < 0.15 & row(.mx) >= 66 & row(.mx) <= 104 &
        col(.mx) >= 555 & col(.mx) <= 570
if (sum(.rel) < 15)
  stop("found only ", sum(.rel), " release-site dot pixels; the artwork has moved -- re-measure their box.")
dia <- house_flatten_raster(dia, accent_hues = list(c(45, 75)), min_sat = 0.40,
                            accent_mask = .dots, accent_col = DCV_COL)
.da <- image_data(dia, "rgb"); .pre <- col2rgb(paper_col("presynapse"))[, 1]
for (k in 1:3) { m <- .da[k, , ]; m[.rel] <- as.raw(.pre[k]); .da[k, , ] <- m }
dia <- image_read(.da)
rm(.da, .pre, .rel)
inner <- lapply(inner, function(b) { b$im <- house_flatten_raster(b$im, accent_hues = list(c(45, 75)),
                                                                   min_sat = 0.40, accent_col = DCV_COL); b })
rm(.rgb, .r, .g, .b, .pink, .pk, .pkf, .mx, .dots)

# ---- 2. the canvas -----------------------------------------------------------
img <- image_draw(image_blank(px(CAN_W), px(CAN_H), "white"), res = 72)
paste_in <- function(im, x_in, y_in, w_in, h_in)
  rasterImage(as.raster(image_resize(im, sprintf("%dx%d!", px(w_in), px(h_in)))),
              px(x_in), px(y_in + h_in), px(x_in + w_in), px(y_in), interpolate = TRUE)
CEX <- LAB_PT * DPI / 72 / 12                          # the device draws cex 1 at 12 px
LINE <- LAB_PT * 1.12 / 72                             # line pitch, inches
#' label(s) at a point given in inches; `lines` stack downwards from y, centred on it
lab <- function(x, y, lines, adj = 0.5, col = "black") {
  y0 <- y - (length(lines) - 1) * LINE / 2
  for (i in seq_along(lines))
    text(px(x), px(y0 + (i - 1) * LINE), lines[i], col = col, cex = CEX,
         family = "Helvetica", adj = c(adj, 0.5))
}

# ---- 3. the soma diagram and its labels (positions in crop px, at the leaders' ends) ----
paste_in(dia, DIA_X, DIA_Y, DIA_PX / 600 * SG, ART_CROP[["h"]] / 600 * SG)
gx <- function(p) DIA_X + p / 600 * SG
gy <- function(p) DIA_Y + p / 600 * SG
lab(gx(326), gy(119), "nucleus", adj = 0)
lab(gx(266), gy(232) + 1.75 * LINE, c("rough", "endoplasmic", "reticulum"), adj = 0)
lab(gx(214), gy(357) + 0.85 * LINE, "Golgi apparatus", adj = 0)
lab(gx(30),  gy(252), c("dense core", "vesicles (DCVs)"), adj = 1)
lab(gx(40),  gy(345), c("axonal", "transport", "of DCVs"), adj = 1)
lab(gx(-10), gy(540), "release site", adj = 1)
lab(gx(176), gy(600), c("neuropeptide", "secretion"), adj = 0)

# ---- 4. the gene/peptide boxes: my frames, the artwork's contents, labels in px of each
#    box's interior (at the artwork's 600 dpi, before SB)
BOX_PAD_L <- 14                     # frames reach this far left of the artwork's, for the labels
BOX_TOP   <- c(14, 9, 14)            # extra interior height above each box's contents,
BOX_DX    <- c(0, 0, 34)           # box 3's artwork sits this far right, clear of its own labels
BOX_BOT   <- c(14, 0, 70)           # and below them (box 3: room for its labels set one line lower)

# box 2's crop ends on its lower frame and carries its anti-aliased top row, which would print as
# a stray line once boxes are padded to equal height. Shave it.
inner[[2]]$im <- image_crop(inner[[2]]$im, sprintf("%dx%d+0+0", image_info(inner[[2]]$im)$width,
                                                   inner[[2]]$h - 3))
inner[[2]]$h <- inner[[2]]$h - 3
inner_w <- image_info(inner[[1]]$im)$width
# One horizontal band: the three boxes side by side, tops aligned, all at the tallest one's height.
stopifnot(abs(inner_w - 406) <= 3)   # SB above was computed for this width
box_w <- (inner_w + BOX_PAD_L) / 600 * SB
h_all <- max(vapply(1:3, function(k) inner[[k]]$h + BOX_TOP[k] + BOX_BOT[k], numeric(1)))
box_left <- BOX_X + (0:2) * (box_w + BOX_GAP_IN)
for (k in 1:3) {
  paste_in(inner[[k]]$im, box_left[k] + (BOX_PAD_L + BOX_DX[k]) / 600 * SB, BOX_Y + BOX_TOP[k] / 600 * SB,
           inner_w / 600 * SB, inner[[k]]$h / 600 * SB)
  # UNBOXED (ASB 2026-11-03: "unbox the three boxed steps ... place an arrow transitioning between them"): no frame is drawn.
}
# an arrow from each step to the next, at the band's mid-height, in the house ink
arrow_y <- BOX_Y + h_all / 2 / 600 * SB
for (k in 1:2) {
  x0 <- box_left[k] + box_w + 0.02; x1 <- box_left[k + 1] - 0.02; head <- 0.045
  segments(px(x0), px(arrow_y), px(x1 - head), px(arrow_y), col = house_col("ink"), lwd = 4)
  polygon(px(c(x1, x1 - head, x1 - head)), px(c(arrow_y, arrow_y - head * 0.55, arrow_y + head * 0.55)),
          col = house_col("ink"), border = house_col("ink"))
}
if (box_left[3] + box_w > CAN_W - 0.005 || BOX_Y + h_all / 600 * SB > CAN_H - 0.005)
  stop(sprintf("the box band (%.3f x %.3f in from %.2f, %.2f) runs off the %.2f x %.2f in canvas.",
               box_left[3] + box_w, BOX_Y + h_all / 600 * SB, BOX_X, BOX_Y, CAN_W, CAN_H))
bl <- function(k, y_px, lines) lab(box_left[k] + 8 / 600 * SB, BOX_Y + y_px / 600 * SB, lines, adj = 0)
# y is from the FRAME's top, so it includes that box's BOX_TOP
bl(1, 17,  "chromosome")
bl(1, 141, "gene")
bl(2, 17,  "prepropeptide")
# the three step names share one baseline (ASB 2026-11-03: "align the top text")
bl(3, 17,  "propeptide")
bl(3, 204, c("neuropeptide", "packaged", "into vesicles"))

# ---- 5. the APDN3 render: the neuron above, its two zoom circles (soma, axonal varicosity) in their own band below.
rnd <- image_read(RENDER)
ri  <- image_info(rnd)
rb  <- image_data(rnd, "rgba")                     # raw, dim (4, W, H)
rw  <- dim(rb)[2]; rh <- dim(rb)[3]
ch <- function(k) matrix(as.integer(rb[k, , ]), rw, rh)
# Every marker color must have reached the render as drawn: the old build recolored saturated pixels here, so a render in
# another palette would pass unnoticed.
red   <- ch(1) > 170 & ch(2) < 90 & ch(3) < 90 & ch(4) > 128
amber <- ch(1) > 200 & ch(2) > 140 & ch(2) < 210 & ch(3) < 90 & ch(4) > 128
if (sum(red) < 200) stop("only ", sum(red), " red presynapse pixels in the render; the red dots are gone.")
if (sum(amber) < 2000) stop("only ", sum(amber), " dcv_em amber pixels in the render; rebuild it with build_schematic_render_asset().")

# 5a. Measure each ring from its own dark pixels (grey30, the only dark ink but the black nucleus inside it): the box
#     around them gives the centre and the outer radius, so the cut cannot drift off the ring (ASB 2026-11-04: pixels
#     overspilled the axon ring when it was cut at a typed centre and radius).
ring_dark <- pmax(ch(1), ch(2), ch(3)) < 130 & ch(4) > 128
find_ring <- function(x_win, y_win) {
  w <- ring_dark[x_win[1]:x_win[2], y_win[1]:y_win[2], drop = FALSE]
  xs <- x_win[1] - 1L + range(which(rowSums(w) > 0)); ys <- y_win[1] - 1L + range(which(colSums(w) > 0))
  r <- c(cx = mean(xs), cy = mean(ys), r = (diff(xs) + diff(ys)) / 4 + 0.5)
  th <- seq(0, 2 * base::pi, length.out = 720)              # the ring must really be there, all the way round
  on <- ring_dark[cbind(round(r[["cx"]] + (r[["r"]] - 2) * cos(th)), round(r[["cy"]] + (r[["r"]] - 2) * sin(th)))]
  if (mean(on) < 0.95)
    stop(sprintf("no complete ring at (%.0f, %.0f) r %.0f (%.0f%% dark): the render's layout changed, re-measure the windows.",
                 r[["cx"]], r[["cy"]], r[["r"]], 100 * mean(on)))
  message(sprintf("  ring at (%.1f, %.1f), outer radius %.1f px", r[["cx"]], r[["cy"]], r[["r"]]))
  r
}
RING_SOMA_ZOOM <- find_ring(WIN_SOMA_ZOOM$x, WIN_SOMA_ZOOM$y)
RING_AXON_ZOOM <- find_ring(WIN_AXON_ZOOM$x, WIN_AXON_ZOOM$y)
RING_SOMA_SRC  <- find_ring(WIN_SOMA_SRC$x,  WIN_SOMA_SRC$y)

# 5b. the zoom circles, each cut out ALONE at its ring's outer edge: everything beyond goes transparent.
zoom_circle <- function(r) {
  half <- ceiling(r[["r"]]) + 3
  xs <- (round(r[["cx"]]) - half):(round(r[["cx"]]) + half); ys <- (round(r[["cy"]]) - half):(round(r[["cy"]]) + half)
  cb <- rb[, xs, ys]
  out <- outer(xs - r[["cx"]], ys - r[["cy"]], function(a, b) a^2 + b^2) > r[["r"]]^2
  al <- cb[4, , ]; al[out] <- as.raw(0); cb[4, , ] <- al
  image_read(cb)
}
circle_at <- function(im, cx, cy, label) {
  paste_in(im, cx - CIRC_D / 2, cy - CIRC_D / 2, CIRC_D, CIRC_D)
  lab(cx, cy - CIRC_D / 2 - 0.045, label)
}
# both circles sit in the panel's lower left, under the neuron and left of the diagram's labels.
circle_at(zoom_circle(RING_SOMA_ZOOM), SOMA_C[1], SOMA_C[2], "soma")
circle_at(zoom_circle(RING_AXON_ZOOM), AXON_C[1], AXON_C[2], "axon")

# 5c. the neuron, FRONTAL VIEW as rendered: drop the zoom band, trim to ink, paste. The band starts just above the
#     rings, and nothing of the arbour may reach it.
band_top <- floor(min(RING_SOMA_ZOOM[["cy"]] - RING_SOMA_ZOOM[["r"]], RING_AXON_ZOOM[["cy"]] - RING_AXON_ZOOM[["r"]])) - 2L
if (any(ch(4)[, band_top] > 20)) stop("the arbour reaches the zoom band at row ", band_top, "; the two would be cut apart.")
rb[4, , band_top:rh] <- as.raw(0)
alpha <- matrix(as.integer(rb[4, , ]), rw, rh) > 20
nx <- range(which(rowSums(alpha) > 0)); ny <- range(which(colSums(alpha) > 0))
neuron <- image_crop(image_read(rb), sprintf("%dx%d+%d+%d",
                     diff(nx) + 1, diff(ny) + 1, nx[1] - 1, ny[1] - 1))
NEU_H <- NEU_W * (diff(ny) + 1) / (diff(nx) + 1)
if (NEU_X + NEU_W > NEU_X_MAX || NEU_Y + NEU_H > SOMA_C[2] - CIRC_D / 2 - 0.03)
  stop(sprintf("the neuron (%.2f x %.2f in) runs into the diagram's labels or the zoom circles.", NEU_W, NEU_H))
paste_in(neuron, NEU_X, NEU_Y, NEU_W, NEU_H)
# soma position within the render frame (fractions of the drawn data range; y from the data's
# bottom), written by build_schematic_render_asset(). The data range is the neuron's ink box
# to within a marker radius.
soma_x <- NEU_X + as.numeric(sm[3]) * NEU_W
soma_y <- NEU_Y + (1 - as.numeric(sm[4])) * NEU_H
# name right of the soma, above the cone; the neuron is inset from the top-left corner, where the
# page draws the panel letter.
lab(soma_x + 0.07, soma_y - 0.085, EXEMPLAR, adj = 0, col = house_col("ink"))

# ---- 6. the cone: this soma, magnified in the diagram. From the soma's ring to the diagram's
#    soma at its upper-left and left edges.
ring <- RING_SOMA_SRC[["r"]] / (diff(ny) + 1) * NEU_H  # the source ring's radius, drawn
cone_to <- function(tx, ty) {
  d <- sqrt((tx - soma_x)^2 + (ty - soma_y)^2)
  segments(px(soma_x + ring * (tx - soma_x) / d), px(soma_y + ring * (ty - soma_y) / d),
           px(tx), px(ty), col = house_col("ref"), lwd = 5, lty = "22")
}
cone_to(gx(40), gy(97))
cone_to(gx(6),  gy(165))

dev.off()
image_write(img, LEGACY, format = "pdf", density = DPI)
message(sprintf("wrote %s (%.2f x %.2f in, labels %.1f pt; neuron %.2f x %.2f in, soma at %.2f, %.2f)",
                LEGACY, CAN_W, CAN_H, LAB_PT, NEU_W, NEU_H, soma_x, soma_y))
