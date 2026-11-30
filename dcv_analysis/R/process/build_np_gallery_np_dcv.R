# Whole-cell NP-DCV coordinates of the neurons drawn in figure S13 (a) and (e).
#
# Input : np_dcv_final_banc.parquet, the output of
#           O2 script gallery_np_final_extract.py --roster data/derived/vignettes/np_gallery_roster.csv --out DIR
#         run on O2, where the final per-detection flags are held. One row per whole-cell detection of the
#         roster's neurons: root_id (v888, text), group_id, x, y, z (BANC nm), is_np (the final class call).
# Output: data/derived/vignettes/np_gallery_np_dcv_final.csv.gz, the rows with is_np TRUE: root_id, x, y, z (nm, rounded).
#
# Run from the repository root: Rscript R/process/build_np_gallery_np_dcv.R DIR/np_dcv_final_banc.parquet

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("usage: Rscript R/process/build_np_gallery_np_dcv.R <np_dcv_final_banc.parquet>")

detections <- as.data.frame(arrow::read_parquet(args[1], col_select = c("root_id", "x", "y", "z", "is_np")))
np_dcvs <- detections[detections$is_np, c("root_id", "x", "y", "z")]
np_dcvs[c("x", "y", "z")] <- round(np_dcvs[c("x", "y", "z")])

# Every roster neuron must have NP-DCVs; a neuron with none would draw as an empty tile.
roster <- utils::read.csv("data/derived/vignettes/np_gallery_roster.csv", colClasses = "character")
missing_ids <- setdiff(roster$id, np_dcvs$root_id)
if (length(missing_ids)) warning(length(missing_ids), " roster neuron(s) have no NP-DCVs: ", paste(missing_ids, collapse = ", "))

out_path <- "data/derived/vignettes/np_gallery_np_dcv_final.csv.gz"
out_con <- gzfile(out_path, "w")
utils::write.csv(np_dcvs, out_con, row.names = FALSE, quote = FALSE)
close(out_con)
message(sprintf("%s: %d NP-DCVs of %d detections, %d neurons", out_path, nrow(np_dcvs), nrow(detections), length(unique(np_dcvs$root_id))))
