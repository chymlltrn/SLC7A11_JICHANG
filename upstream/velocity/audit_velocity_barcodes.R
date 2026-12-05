# Rscript audit_velocity_barcodes.R annotated.rds loom_dir outdir
# Reads cell identifiers only. Compare both matching policies in historical loom order.
suppressPackageStartupMessages(library(Seurat))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 3)
dir.create(a[3], recursive = TRUE, showWarnings = FALSE)
cells <- Cells(readRDS(a[1]))
sample_of <- function(x) sub("[:_].*$", "", x)
barcode_of <- function(x) sub("\\.1$", "", sub("-1$", "", sub("x$", "", sub("^.*[:_]", "", x))))
cb <- barcode_of(cells)
cs <- sample_of(cells)
key <- paste(cs, cb, sep = "|")
stopifnot(!anyDuplicated(key))
dup_bc <- duplicated(cb) | duplicated(cb, fromLast = TRUE)
files <- list.files(a[2], "\\.loom$", full.names = TRUE, recursive = TRUE)
stopifnot(length(files) == 6)
matches <- lapply(files, function(f) {
  h <- hdf5r::H5File$new(f, mode = "r")
  ids <- h[["col_attrs/CellID"]][]
  h$close_all()
  sid <- sample_of(ids)
  bc <- barcode_of(ids)
  stopifnot(all(sid == tools::file_path_sans_ext(basename(f))), !anyDuplicated(ids))
  exact <- match(paste(sid, bc, sep = "|"), key)
  guess <- match(bc, cb)
  fill <- is.na(exact) & !is.na(guess) & !dup_bc[guess]
  hist <- exact
  hist[fill] <- guess[fill]
  data.frame(loom_sample = sid, exact = exact, historical = hist)
})
m <- do.call(rbind, matches)
for (policy in c("historical", "exact")) {
  idx <- match(seq_along(cells), m[[policy]])
  counts <- as.data.frame(table(expected_sample = cs, selected_loom = m$loom_sample[idx], useNA = "ifany"))
  write.table(counts, file.path(a[3], paste0(policy, "_samples.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(policy, " retained ", sum(!is.na(idx)), " of ", length(cells), " cells; first selected input column came from another sample for ",
          sum(cs != m$loom_sample[idx], na.rm = TRUE))
}
