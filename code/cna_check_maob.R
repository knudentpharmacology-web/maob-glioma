suppressPackageStartupMessages(library(data.table))
if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(),"inputs")
RAW <- file.path(PROJ_DIR, "data", "IDH_scRNA")
OUT <- file.path(PROJ_DIR, "recalc")
POS_FILE <- file.path(PROJ_DIR, "data", "gene_positions_ensembl.tsv")

N_TOP    <- 6000   # genes used per data set
WIN      <- 100    # moving-average window, genes
CAP      <- 3      # cap on relative expression
Q_REF    <- 0.99   # reference-cell quantile that a cell with the event passes
REF_TYPES <- c("Macrophage", "T cell")   # reference cells
MIN_HALL <- 0.5    # share of malignant cells with +7/-10 that makes an IDH-wt tumour hallmark-positive
NM_SCORE <- 4      # marker-set score that calls a non-malignant cell (as idh_scrna_maob.R)
MIN_CONF <- 50     # malignant cells with the defining event a tumour needs (Figure 4A repeated)
MIN_POS  <- 10     # MAOB+ malignant cells a tumour needs for the paired MAOB+ / MAOB- tests

FILES <- c(GBM_IDHwt = "GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
           IDH_A = "GSE89567_IDH_A_processed_data.txt.gz",
           IDH_O = "GSE70630_OG_processed_data_v2.txt.gz")
NM_SETS <- list(Macrophage = c("CD14", "AIF1", "FCER1G", "FCGR3A", "TYROBP", "CSF1R"),
                Tcell = c("CD2", "CD3D", "CD3E", "CD3G"),
                Oligodendrocyte = c("MBP", "TF", "PLP1", "MAG", "MOG", "CLDN11"))

# gene positions: autosomes, symbol -> chromosome, start, arm
pos <- fread(POS_FILE, colClasses = "character")[chromosome_name %in% as.character(1:22)]
pos[, `:=`(chr = as.integer(chromosome_name), start = as.numeric(start_position), arm = substr(band, 1, 1))]
POS <- rbind(pos[external_gene_name != "", .(sym = external_gene_name, chr, start, arm)],
             pos[hgnc_symbol != "", .(sym = hgnc_symbol, chr, start, arm)])
POS <- POS[!duplicated(sym)]

# cells: the per-cell table and marker calls of idh_scrna_maob.R
CELLS <- readRDS(file.path(OUT, "idh_scrna_cells.rds"))
sc <- sapply(NM_SETS, function(g) rowMeans(as.matrix(CELLS[, g, with = FALSE])))
CELLS[, celltype := "Malignant"]
CELLS[sc[, "Oligodendrocyte"] > NM_SCORE, celltype := "Oligodendrocyte"]
CELLS[sc[, "Tcell"] > NM_SCORE, celltype := "T cell"]
CELLS[sc[, "Macrophage"] > NM_SCORE, celltype := "Macrophage"]
CELLS <- CELLS[age == "adult", .(cell, dataset, patient, celltype, nGene, MAOB)]
CELLS[, maob_pos := MAOB > 0]

# CNA inference, one data set at a time
moving_mean <- function(R, chr) {
  out <- matrix(0, nrow(R), ncol(R))
  h <- WIN %/% 2
  for (ch in unique(chr)) {
    i <- which(chr == ch); n <- length(i)
    cs <- rbind(0, apply(R[i, , drop = FALSE], 2, cumsum))
    lo <- pmax(1, seq_len(n) - h); hi <- pmin(n, seq_len(n) + h - 1)
    out[i, ] <- (cs[hi + 1, , drop = FALSE] - cs[lo, , drop = FALSE]) / (hi - lo + 1)
  }
  out
}

infer_cna <- function(ds) {
  path <- file.path(RAW, FILES[[ds]])
  meta <- CELLS[dataset == ds]
  hdr <- names(fread(path, nrows = 0))
  use <- intersect(hdr[-1], meta$cell)
  cat(sprintf("%s: reading %d of %d cells\n", ds, length(use), length(hdr) - 1))
  dt <- fread(path, select = c(hdr[1], use), showProgress = FALSE)
  genes <- gsub("['\"]", "", dt[[1]])
  ok <- genes %in% POS$sym & !duplicated(genes)
  num <- dt[, -1, with = FALSE]
  gmean <- Reduce(`+`, lapply(num, function(x) replace(x, is.na(x), 0))) / ncol(num)
  has_na <- Reduce(`|`, lapply(num, is.na))
  cand <- which(ok & !has_na)
  top <- cand[order(-gmean[cand])][seq_len(min(N_TOP, length(cand)))]
  g <- POS[match(genes[top], sym)]
  o <- order(g$chr, g$start)
  top <- top[o]; g <- g[o]
  E <- as.matrix(num[top])
  rm(dt, num); invisible(gc())
  meta <- meta[match(use, cell)]
  ref <- meta$celltype %in% REF_TYPES
  R <- E - rowMeans(E); rm(E)
  R[R > CAP] <- CAP; R[R < -CAP] <- -CAP
  M <- moving_mean(R, g$chr); rm(R)
  M <- sweep(M, 2, apply(M, 2, stats::median))
  CNA <- M - rowMeans(M[, ref, drop = FALSE]); rm(M); invisible(gc())
  arm_mean <- function(rows) colMeans(CNA[rows, , drop = FALSE])
  meta[, `:=`(chr7 = arm_mean(which(g$chr == 7)), chr10 = arm_mean(which(g$chr == 10)),
              chr1p = arm_mean(which(g$chr == 1 & g$arm == "p")), chr19q = arm_mean(which(g$chr == 19 & g$arm == "q")))]
  meta[, `:=`(s710 = chr7 - chr10, s1p19q = (chr1p + chr19q) / 2)]
  thr_710 <- unname(stats::quantile(meta$s710[ref], Q_REF))
  thr_1p19q <- unname(stats::quantile(meta$s1p19q[ref], 1 - Q_REF))
  meta[, `:=`(gain7_loss10 = s710 > thr_710, loss1p19q = s1p19q < thr_1p19q)]
  cat(sprintf("  %d genes; chr7 %d, chr10 %d, 1p %d, 19q %d; reference cells %d; thresholds: chr7-chr10 > %.3f, 1p/19q < %.3f\n",
              length(top), sum(g$chr == 7), sum(g$chr == 10), sum(g$chr == 1 & g$arm == "p"),
              sum(g$chr == 19 & g$arm == "q"), sum(ref), thr_710, thr_1p19q))
  list(cells = meta, genes = g[, .(sym, chr, start, arm)],
       thresholds = data.table(dataset = ds, genes = length(top), reference_cells = sum(ref), q = Q_REF,
                               chr7_10_thr = thr_710, loss1p19q_thr = thr_1p19q))
}

RES <- lapply(names(FILES), infer_cna); names(RES) <- names(FILES)
CNA_CELLS <- rbindlist(lapply(RES, `[[`, "cells"))
CNA_THR <- rbindlist(lapply(RES, `[[`, "thresholds"))
CNA_CELLS[, group := factor(dataset, levels = names(FILES))]

# readouts
CNA_CELLS[, grp := fifelse(celltype %in% REF_TYPES, "Reference (immune)",
                   fifelse(celltype == "Malignant", fifelse(maob_pos, "Malignant MAOB+", "Malignant MAOB-"), celltype))]
pct <- function(v) if (length(v)) 100 * mean(v) else NA_real_

## 1. share of cells with the defining event, by group (IDH-wt: +7/-10; IDH-O: 1p/19q loss)
## (dataset is a grouping column, so it has length 1 inside j)
CNA_GROUPS <- CNA_CELLS[dataset %in% c("GBM_IDHwt", "IDH_O"), {
  gbm <- dataset == "GBM_IDHwt"
  sc <- if (gbm) s710 else s1p19q; ev <- if (gbm) gain7_loss10 else loss1p19q
  .(cells = .N, event = if (gbm) "chr7 gain / chr10 loss" else "1p/19q loss",
    score_median = stats::median(sc), with_event = sum(ev), pct_event = pct(ev))
}, by = .(dataset, grp)][order(dataset, grp)]
cat("\ncells with their tumour type's defining event, by group:\n"); print(CNA_GROUPS)

## 2. per tumour, marker-called malignant cells
CNA_TUM <- CNA_CELLS[celltype == "Malignant", {
  ## the tumour type's defining event (dataset has length 1 here); IDH-A has none: all cells
  def <- if (dataset == "GBM_IDHwt") gain7_loss10 else if (dataset == "IDH_O") loss1p19q else rep(TRUE, .N)
  .(malignant = .N, maob_pos = sum(maob_pos),
    pct_710 = pct(gain7_loss10), pct_710_pos = pct(gain7_loss10[maob_pos]), pct_710_neg = pct(gain7_loss10[!maob_pos]),
    pct_1p19q = pct(loss1p19q), pct_1p19q_pos = pct(loss1p19q[maob_pos]), pct_1p19q_neg = pct(loss1p19q[!maob_pos]),
    defining = sum(def), pct_pos_all = pct(maob_pos), pct_pos_def = pct(maob_pos[def]))
}, by = .(dataset, patient)]
CNA_TUM[, hallmark := fcase(dataset == "GBM_IDHwt", pct_710 >= 100 * MIN_HALL, dataset == "IDH_O", pct_1p19q >= 100 * MIN_HALL,
                            default = NA)]

## 3. MAOB+ vs MAOB- malignant cells within IDH-wt tumours (hallmark-positive, >= MIN_POS MAOB+ cells)
sgn <- function(d) binom.test(sum(d > 0), sum(d != 0))$p.value
pw <- CNA_TUM[dataset == "GBM_IDHwt" & maob_pos >= MIN_POS & hallmark == TRUE]
## 4. Figure 4A repeated: % MAOB+ among malignant cells with the defining event, tumours with >= MIN_CONF such cells
hl_test <- function(x, y, label) {
  w <- suppressWarnings(wilcox.test(x, y, exact = FALSE, conf.int = TRUE))
  data.table(analysis = label, group_a = "IDH-wt", group_b = "IDH-mut", n_a = length(x), n_b = length(y),
             median_a = stats::median(x), median_b = stats::median(y), estimate = unname(w$estimate),
             ci_low = w$conf.int[1], ci_high = w$conf.int[2], p = w$p.value,
             estimate_type = "Hodges-Lehmann shift, IDH-wt minus IDH-mut; Wilcoxon rank-sum")
}
tw <- CNA_TUM[defining >= MIN_CONF]
CNA_STATS <- rbind(
  data.table(analysis = "cells with chr7 gain / chr10 loss (%), MAOB+ vs MAOB- malignant cells, per hallmark-positive IDH-wt tumour",
             group_a = "MAOB+", group_b = "MAOB-", n_a = nrow(pw), n_b = nrow(pw),
             median_a = stats::median(pw$pct_710_pos), median_b = stats::median(pw$pct_710_neg),
             estimate = stats::median(pw$pct_710_pos - pw$pct_710_neg), ci_low = NA_real_, ci_high = NA_real_,
             p = sgn(pw$pct_710_pos - pw$pct_710_neg),
             estimate_type = "median of per-tumour differences (MAOB+ minus MAOB-); two-sided sign test"),
  hl_test(tw[dataset == "GBM_IDHwt", pct_pos_all], tw[dataset != "GBM_IDHwt", pct_pos_all],
          "MAOB+ malignant cells (%), all marker-called malignant cells (same tumours)"),
  hl_test(tw[dataset == "GBM_IDHwt", pct_pos_def], tw[dataset != "GBM_IDHwt", pct_pos_def],
          "MAOB+ malignant cells (%), cells with the tumour type's defining copy-number event"))
cat("\n"); print(CNA_STATS[, .(analysis = substr(analysis, 1, 70), n_a, n_b, median_a = round(median_a, 2),
                              median_b = round(median_b, 2), estimate = round(estimate, 2), p = signif(p, 3))])
cat("IDH-wt tumours without the +7/-10 hallmark (<", 100 * MIN_HALL, "% of malignant cells):",
    paste(CNA_TUM[dataset == "GBM_IDHwt" & hallmark == FALSE, sprintf("%s (%.1f%%)", patient, pct_710)], collapse = ", "), "\n")

saveRDS(list(CELLS = CNA_CELLS[, .(cell, dataset, patient, celltype, grp, MAOB, maob_pos, chr7, chr10, chr1p, chr19q,
                                   s710, s1p19q, gain7_loss10, loss1p19q)],
             GROUPS = CNA_GROUPS, TUM = CNA_TUM, STATS = CNA_STATS, THR = CNA_THR,
             PARAMS = list(N_TOP = N_TOP, WIN = WIN, CAP = CAP, Q_REF = Q_REF, REF_TYPES = REF_TYPES,
                           MIN_HALL = MIN_HALL, MIN_CONF = MIN_CONF, MIN_POS = MIN_POS,
                           positions = "Ensembl BioMart, hsapiens_gene_ensembl, release 116")),
        file.path(OUT, "figdata_cna.rds"))
fwrite(CNA_CELLS[, .(cell, dataset, patient, celltype, MAOB, maob_pos, chr7, chr10, chr1p, chr19q, s710, s1p19q,
                     gain7_loss10, loss1p19q)], file.path(OUT, "cna_check_cells.csv.gz"))
fwrite(CNA_TUM, file.path(OUT, "cna_check_tumours.csv")); fwrite(CNA_STATS, file.path(OUT, "cna_check_stats.csv"))
cat("written: recalc/figdata_cna.rds and recalc/cna_check_*.csv\n")
