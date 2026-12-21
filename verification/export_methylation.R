args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: export_methylation.R TCGA_DIR OUTPUT_DIR")
src <- args[1L]
dest <- args[2L]
beta <- readRDS(file.path(src, "TCGA_meth_subset.rds"))
groups <- readRDS(file.path(src, "meth_probes.rds"))

stopifnot(is.matrix(beta), is.numeric(beta), all(dim(beta) > 0L),
          !is.null(rownames(beta)), !is.null(colnames(beta)))
write_ids <- function(ids, name) {
    stopifnot(is.character(ids), length(ids) > 0L, !anyNA(ids),
              all(nzchar(ids)), !anyDuplicated(ids), !any(grepl("[\r\n]", ids)))
    writeLines(enc2utf8(ids), file.path(dest, paste0(name, ".txt")), useBytes = TRUE)
}
write_ids(rownames(beta), "probes")
write_ids(colnames(beta), "samples")
for (name in c("mb_prom", "mb_prom_ok", "ma_prom_ok", "bg")) {
    ids <- groups[[name]]
    stopifnot(all(ids %in% rownames(beta)))
    write_ids(ids, name)
}

# IEEE doubles in R column order.
writeBin(as.double(beta), file.path(dest, "beta.bin"), size = 8L, endian = "little")
