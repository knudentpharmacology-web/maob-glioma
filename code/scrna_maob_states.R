if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(),"inputs")
if (!dir.exists(PROJ_DIR)) stop("PROJ_DIR does not exist: ", PROJ_DIR,
                                "\nSet PROJ_DIR to the project folder and run again.")

SC_RAW <- file.path(PROJ_DIR, "data", "IDH_scRNA")      # same folder as idh_scrna_maob.R
SC_OUT <- file.path(PROJ_DIR, "recalc")
for (d in c(SC_RAW, SC_OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

NM_SCORE <- 4      # marker-set score that calls a non-malignant cell
MIN_GRP  <- 10     # MAOB+ and MAOB- malignant cells needed per tumour
N_BINS   <- 5      # bins of detected-gene count within a tumour
MIN_BIN  <- 3      # cells per group needed within a bin
GENE_DET <- 0.05   # genes ranked: detected in >= 5% of malignant cells
N_HVG    <- 2000
N_PC     <- 30
SEED     <- 1

pk <- c("data.table", "Matrix", "readxl", "irlba", "uwot", "fgsea")
pk_miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(pk_miss)) stop("Install first:\n  install.packages(c(",
                          paste0('"', setdiff(pk_miss, "fgsea"), '"', collapse = ", "), "))",
                          if ("fgsea" %in% pk_miss) "\n  BiocManager::install(\"fgsea\")")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })

# Input files

SC_FILES <- data.table(
  file  = c("GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
            "GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx"),   # sic
  dir   = c("samples/GSM3828nnn/GSM3828672/suppl/", "series/GSE131nnn/GSE131928/suppl/"),
  bytes = c(310775398, 848063))
SC_FILES[, path := file.path(SC_RAW, file)]
stopifnot(all(file.size(SC_FILES$path)==SC_FILES$bytes))
# Cells, cell types and UMAP (cached)

SC_NM <- list(Macrophage      = c("CD14", "AIF1", "FCER1G", "FCGR3A", "TYROBP", "CSF1R"),
              Tcell           = c("CD2", "CD3D", "CD3E", "CD3G"),
              Oligodendrocyte = c("MBP", "TF", "PLP1", "MAG", "MOG", "CLDN11"))

## GEO template sheet: the cell table starts under "Sample name"
sc_read_meta <- function(path) {
  x <- as.data.frame(readxl::read_excel(path, sheet = 1, col_names = FALSE, .name_repair = "minimal"))
  h <- which(x[[1]] == "Sample name")[1]
  if (is.na(h)) stop("header row 'Sample name' not found in ", basename(path))
  m <- x[(h + 1):nrow(x), ]; names(m) <- as.character(unlist(x[h, ]))
  data.table(cell = m[["Sample name"]], patient = m[["tumour name"]], age = m[["adult/pediatric"]])
}

## genes x adult cells, E = log2(TPM/10 + 1), sparse
sc_read_matrix <- function() {
  cat("reading", SC_FILES$file[1], "\n")
  meta <- sc_read_meta(SC_FILES$path[2])
  dt <- fread(SC_FILES$path[1], showProgress = FALSE)
  genes <- gsub("['\"]", "", dt[[1]])
  ## the sheet also lists the 10x cells of the series; keep the Smart-seq2 cells of the matrix
  if (!all(names(dt)[-1] %in% meta$cell)) stop("cells of the matrix missing from the sheet")
  meta <- meta[cell %in% names(dt) & age == "adult"]
  if (nrow(meta) != 5742) warning("adult Smart-seq2 cells: ", nrow(meta), " (5,742 when written)")
  j <- match(meta$cell, names(dt))
  X <- as(as.matrix(dt[, ..j]), "CsparseMatrix")
  rm(dt); invisible(gc())
  dimnames(X) <- list(make.unique(genes), meta$cell)
  list(X = X, meta = meta)
}

sc_cache <- file.path(SC_OUT, "scrna_gbm_cells.rds")
SC_X <- NULL
if (file.exists(sc_cache)) {
  SC_CELLS <- readRDS(sc_cache)
  cat("cell table with UMAP read from cache:", nrow(SC_CELLS), "cells\n")
} else {
  rd <- sc_read_matrix(); SC_X <- rd$X; SC_CELLS <- rd$meta; rm(rd)
  SC_CELLS[, nGene := Matrix::colSums(SC_X > 0)]
  sc_sc <- sapply(SC_NM, function(g) Matrix::colMeans(SC_X[g, , drop = FALSE]))
  SC_CELLS[, celltype := "Malignant"]
  SC_CELLS[sc_sc[, "Oligodendrocyte"] > NM_SCORE, celltype := "Oligodendrocyte"]
  SC_CELLS[sc_sc[, "Tcell"]           > NM_SCORE, celltype := "T cell"]
  SC_CELLS[sc_sc[, "Macrophage"]      > NM_SCORE, celltype := "Macrophage"]
  SC_CELLS[, MAOB := as.numeric(SC_X["MAOB", ])]
  ## highly variable genes: variance of E standardised within 20 bins of mean E
  det <- Matrix::rowMeans(SC_X > 0); mu <- Matrix::rowMeans(SC_X); v <- Matrix::rowMeans(SC_X^2) - mu^2
  ok <- names(det)[det >= 0.02]
  z <- ave(v[ok], cut(rank(mu[ok], ties.method = "first"), 20, labels = FALSE), FUN = function(a) (a - mean(a)) / sd(a))
  hvg <- ok[order(z, decreasing = TRUE)][seq_len(N_HVG)]
  Y <- scale(t(as.matrix(SC_X[hvg, ]))); Y[Y > 10] <- 10
  set.seed(SEED); pc <- irlba::prcomp_irlba(Y, n = N_PC, center = FALSE, scale. = FALSE)
  set.seed(SEED)
  um <- uwot::umap(pc$x, n_neighbors = 30, min_dist = 0.3, metric = "cosine",
                   n_threads = 2, n_sgd_threads = 1, verbose = FALSE)
  SC_CELLS[, `:=`(UMAP_1 = um[, 1], UMAP_2 = um[, 2])]
  rm(Y, pc, um); saveRDS(SC_CELLS, sc_cache)
}
stopifnot(SC_CELLS[, uniqueN(patient)] == 20)
SC_TYPES <- SC_CELLS[, .(cells = .N, tumours = uniqueN(patient), MAOB_detected = sum(MAOB > 0),
                         pct_detected = 100 * mean(MAOB > 0)), by = celltype][order(-cells)]
cat("\n== cell types (adult IDH-wt GBM) ==\n"); print(SC_TYPES)

# Within-tumour comparison, MAOB+ vs MAOB- malignant cells (cached)

SC_MAL <- SC_CELLS[celltype == "Malignant"]
SC_MAL[, pos := MAOB > 0]
SC_TUM <- SC_MAL[, .(malignant = .N, MAOB_pos = sum(pos), MAOB_neg = sum(!pos), pct_pos = 100 * mean(pos),
                     nGene_ratio_pos_neg = median(nGene[pos]) / median(nGene[!pos])), by = patient][order(-pct_pos)]
SC_TUM[, used := MAOB_pos >= MIN_GRP & MAOB_neg >= MIN_GRP]
SC_USE <- SC_TUM[used == TRUE, patient]
cat(sprintf("\ntumours with >= %d MAOB+ and MAOB- malignant cells: %d of %d (MAOB+ %d, MAOB- %d cells)\n",
            MIN_GRP, length(SC_USE), nrow(SC_TUM), SC_TUM[used == TRUE, sum(MAOB_pos)], SC_TUM[used == TRUE, sum(MAOB_neg)]))
cat(sprintf("genes detected per cell, MAOB+ / MAOB- (median of tumour ratios): %.3f\n",
            median(SC_TUM[used == TRUE, nGene_ratio_pos_neg])))

sc_rank_cache <- file.path(SC_OUT, "scrna_gbm_ranking.rds")
if (file.exists(sc_rank_cache) && identical(readRDS(sc_rank_cache)$use, SC_USE)) {
  SC_RK <- readRDS(sc_rank_cache)
} else {
  if (is.null(SC_X)) SC_X <- sc_read_matrix()$X
  XM <- SC_X[, SC_MAL$cell]
  G  <- setdiff(rownames(XM)[Matrix::rowMeans(XM > 0) >= GENE_DET], "MAOB")
  XM <- XM[G, ]; XT <- XM; XT@x <- 10 * (2^XT@x - 1)          # TPM
  ix <- setNames(seq_len(nrow(SC_MAL)), SC_MAL$cell)
  mean_log <- function(cells) Matrix::rowMeans(XM[, ix[cells], drop = FALSE])
  log_mean <- function(cells) log2(Matrix::rowMeans(XT[, ix[cells], drop = FALSE]) + 1)
  ## main ranking: depth-matched difference in mean log expression
  D <- sapply(SC_USE, function(p) {
    m <- SC_MAL[patient == p]
    m[, bin := cut(rank(nGene, ties.method = "first"), N_BINS, labels = FALSE)]
    num <- 0; den <- 0
    for (b in seq_len(N_BINS)) {
      pp <- m[bin == b & pos == TRUE, cell]; nn <- m[bin == b & pos == FALSE, cell]
      if (length(pp) < MIN_BIN || length(nn) < MIN_BIN) next
      w <- 1 / (1 / length(pp) + 1 / length(nn))
      num <- num + w * (mean_log(pp) - mean_log(nn)); den <- den + w
    }
    if (den == 0) rep(NA_real_, length(G)) else num / den
  })
  rownames(D) <- G
  ## comparison: pooled cells, all MAOB+ vs all MAOB- (the usual published approach)
  pooled <- log_mean(SC_MAL[patient %in% SC_USE & pos == TRUE, cell]) -
            log_mean(SC_MAL[patient %in% SC_USE & pos == FALSE, cell])
  ## expression level of each gene, for the sensitivity analysis in section 4
  A <- log_mean(SC_MAL[patient %in% SC_USE, cell])
  SC_RK <- list(use = SC_USE, G = G, D = D, pooled = pooled, A = A)
  saveRDS(SC_RK, sc_rank_cache); rm(XM, XT); invisible(gc())
}
sc_t <- function(L) { k <- rowSums(!is.na(L)); m <- rowMeans(L, na.rm = TRUE); s <- apply(L, 1, sd, na.rm = TRUE)
  t <- m / (s / sqrt(k)); t[!is.finite(t)] <- NA; t }
SC_TSTAT <- sc_t(SC_RK$D)
## sensitivity: t centred within deciles of expression level, in case set membership follows expression level
SC_TSTAT_DC <- SC_TSTAT - ave(SC_TSTAT, cut(rank(SC_RK$A, ties.method = "first"), 10, labels = FALSE),
                              FUN = function(a) median(a, na.rm = TRUE))
cat(sprintf("genes ranked: %d | share with t > 0: %.3f\n", sum(!is.na(SC_TSTAT)), mean(SC_TSTAT > 0, na.rm = TRUE)))

# Gene sets and GSEA

SC_SPEC <- c("VERHAAK_GLIOBLASTOMA_CLASSICAL", "VERHAAK_GLIOBLASTOMA_MESENCHYMAL",
             "VERHAAK_GLIOBLASTOMA_NEURAL", "VERHAAK_GLIOBLASTOMA_PRONEURAL",
             "LEIN_ASTROCYTE_MARKERS", "LEIN_NEURON_MARKERS", "LEIN_OLIGODENDROCYTE_MARKERS")
SC_SETS <- readRDS(file.path(PROJ_DIR, "data", "msigdb_sets.rds"))
SC_SETS <- SC_SETS[c(grep("^HALLMARK_", names(SC_SETS), value = TRUE), SC_SPEC)]
sc_nef <- read.csv(file.path(PROJ_DIR, "ref", "neftel_modules.csv"), stringsAsFactors = FALSE)
STATE_SETS <- split(sc_nef$gene, sc_nef$module)
names(STATE_SETS) <- paste0("STATE_", names(STATE_SETS))
SC_SETS <- c(SC_SETS, STATE_SETS)
SC_SPEC <- c(SC_SPEC, names(STATE_SETS))
stopifnot(length(SC_SETS) == 65, all(lengths(SC_SETS) > 0))
SC_SETS <- lapply(SC_SETS, unique)
cat("gene sets:", sum(grepl("^HALLMARK_", names(SC_SETS))), "Hallmark +", sum(names(SC_SETS) %in% SC_SPEC), "pre-specified\n")

sc_gsea <- function(stat, nperm = 20000) {
  s <- stat[!is.na(stat)]
  set.seed(42); s <- s + rnorm(length(s), 0, 1e-9)         # break exact ties reproducibly
  set.seed(42)
  r <- suppressWarnings(fgsea::fgsea(pathways = SC_SETS, stats = sort(s, decreasing = TRUE), minSize = 10,
                                     maxSize = 500, eps = 0, nPermSimple = nperm, nproc = 1))
  as.data.table(r)[, .(pathway, size, ES, NES, pval, padj, leadingEdge = vapply(leadingEdge, paste, "", collapse = " "))]
}
SC_G_MAIN <- sc_gsea(SC_TSTAT)
SC_G_DC   <- sc_gsea(SC_TSTAT_DC)
SC_G_POOL <- sc_gsea(SC_RK$pooled)
## direction in each tumour on its own differences
SC_G_PER <- rbindlist(lapply(colnames(SC_RK$D), function(p) sc_gsea(SC_RK$D[, p], 2000)[, .(pathway, NES, patient = p)]))
SC_CONS <- SC_G_PER[, .(tumours = sum(!is.na(NES)), tumours_NES_pos = sum(NES > 0, na.rm = TRUE)), by = pathway]
SC_GSEA <- merge(SC_G_MAIN, SC_CONS, by = "pathway")
SC_GSEA <- merge(SC_GSEA, SC_G_DC[, .(pathway, NES_expr_adjusted = NES, padj_expr_adjusted = padj)], by = "pathway")
SC_GSEA <- merge(SC_GSEA, SC_G_POOL[, .(pathway, NES_pooled_cells = NES, padj_pooled_cells = padj)], by = "pathway")
SC_GSEA[, prespecified := pathway %in% SC_SPEC]
SC_GSEA[, tumours_same_sign := ifelse(NES > 0, tumours_NES_pos, tumours - tumours_NES_pos)]
setorder(SC_GSEA, NES)
cat(sprintf("\nGSEA, patient-aware ranking: FDR < 0.05 in %d sets (%d up, %d down in MAOB+)\n",
            SC_GSEA[padj < 0.05, .N], SC_GSEA[padj < 0.05 & NES > 0, .N], SC_GSEA[padj < 0.05 & NES < 0, .N]))
cat(sprintf("  same direction and FDR < 0.05 after centring t within expression deciles: %d of these\n",
            SC_GSEA[padj < 0.05 & padj_expr_adjusted < 0.05 & sign(NES) == sign(NES_expr_adjusted), .N]))
cat(sprintf("GSEA, pooled-cell ranking:    FDR < 0.05 in %d sets (%d up, %d down); opposite sign to the patient-aware NES: %s\n",
            SC_GSEA[padj_pooled_cells < 0.05, .N], SC_GSEA[padj_pooled_cells < 0.05 & NES_pooled_cells > 0, .N],
            SC_GSEA[padj_pooled_cells < 0.05 & NES_pooled_cells < 0, .N],
            paste(SC_GSEA[padj_pooled_cells < 0.05 & sign(NES_pooled_cells) != sign(NES), pathway], collapse = ", ")))
print(SC_GSEA[padj < 0.05 | prespecified, .(pathway, size, NES = round(NES, 2), padj = signif(padj, 2),
                                             same_sign = paste0(tumours_same_sign, "/", tumours),
                                             NES_pooled = round(NES_pooled_cells, 2))])

fwrite(SC_TYPES, file.path(SC_OUT, "scrna_gbm_celltypes.csv"))
fwrite(SC_TUM, file.path(SC_OUT, "scrna_gbm_tumours.csv"))
sc_gene <- data.table(gene = SC_RK$G, t = SC_TSTAT, mean_difference = rowMeans(SC_RK$D, na.rm = TRUE),
                      tumours_up = rowSums(SC_RK$D > 0, na.rm = TRUE), tumours = rowSums(!is.na(SC_RK$D)),
                      pooled_cells_log2fc = SC_RK$pooled)
sc_gene <- cbind(sc_gene, as.data.table(SC_RK$D))[order(-t)]
fwrite(sc_gene, file.path(SC_OUT, "scrna_gbm_gene_ranking.csv"))
fwrite(SC_GSEA[order(padj)], file.path(SC_OUT, "scrna_gbm_gsea.csv"))
## objects read by paper_figures.R
saveRDS(list(CELLS = SC_CELLS, TYPES = SC_TYPES, TUM = SC_TUM, D = SC_RK$D, USE = SC_RK$use, TSTAT = SC_TSTAT,
             GSEA = SC_GSEA, G_PER = SC_G_PER, SPEC = SC_SPEC, SETS = SC_SETS),
        file.path(SC_OUT, "figdata_scrna_states.rds"))
