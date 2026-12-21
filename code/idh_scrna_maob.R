if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(),"inputs")
if (!dir.exists(PROJ_DIR)) stop("PROJ_DIR does not exist: ", PROJ_DIR,
                                "\nSet PROJ_DIR to the project folder and run again.")

IDH_RAW <- file.path(PROJ_DIR, "data", "IDH_scRNA")
IDH_OUT <- file.path(PROJ_DIR, "recalc")
for (d in c(IDH_RAW, IDH_OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

DET_THR   <- 0     # MAOB counted as detected if E > DET_THR
MIN_CELLS <- 50    # minimum malignant cells per tumour
NM_SCORE  <- 4     # marker-set score that calls a non-malignant cell
MIN_STRAT <- 20    # minimum cells per tumour within a stratum (panel d, depth window)

pk <- c("data.table", "R.utils", "readxl")
pk_miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(pk_miss)) stop("Install first:  install.packages(c(",
                          paste0('"', pk_miss, '"', collapse = ", "), "))")
suppressPackageStartupMessages({ library(data.table) })
HAS_LME4 <- requireNamespace("lme4", quietly = TRUE)

# Input files

IDH_FILES <- data.table(
  id    = c("gbm", "gbm_meta", "idha", "idho"),
  file  = c("GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
            "GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx",  # sic
            "GSE89567_IDH_A_processed_data.txt.gz",
            "GSE70630_OG_processed_data_v2.txt.gz"),
  dir   = c("samples/GSM3828nnn/GSM3828672/suppl/",
            "series/GSE131nnn/GSE131928/suppl/",
            "series/GSE89nnn/GSE89567/suppl/",
            "series/GSE70nnn/GSE70630/suppl/"),
  bytes = c(310775398, 848063, 124488185, 77246152))
IDH_FILES[, url  := paste0("https://ftp.ncbi.nlm.nih.gov/geo/", dir, file)]
IDH_FILES[, path := file.path(IDH_RAW, file)]

stopifnot(all(file.size(IDH_FILES$path)==IDH_FILES$bytes))
# Gene sets

## Non-malignant marker sets: Neftel et al. 2019, STAR Methods
## ("Cells were classified to each of these cell types by scores above 4").
NM_SETS <- list(
  Macrophage      = c("CD14", "AIF1", "FCER1G", "FCGR3A", "TYROBP", "CSF1R"),
  Tcell           = c("CD2", "CD3D", "CD3E", "CD3G"),
  Oligodendrocyte = c("MBP", "TF", "PLP1", "MAG", "MOG", "CLDN11"))

## Astrocytic-state score: canonical astrocyte markers (not the Neftel AC-like
## meta-module). To use the meta-module from the main pipeline, assign its gene
## vector to AC_GENES here and delete recalc/idh_scrna_cells.rds.
AC_GENES <- c("GFAP", "AQP4", "SLC1A3", "SLC1A2", "ALDOC", "CLU", "APOE",
              "SPARCL1", "GJA1", "ATP1A2")

## Controls. MAOA: paralogue next to MAOB on Xp11.3. GFAP: astrocytic identity.
## LDHA, RBP1: reported as silenced by promoter methylation in IDH-mutant
## glioma (Chesnelong et al. 2014, doi:10.1093/neuonc/not243; Chou et al. 2012,
## doi:10.1093/jnci/djs357), i.e. positive controls. ACTB: housekeeping.
CTRL_GENES <- c("MAOA", "GFAP", "LDHA", "RBP1", "ACTB")

IDH_KEEP <- unique(c("MAOB", unlist(NM_SETS), AC_GENES, CTRL_GENES))

# Per-cell table (cached)

## Reads a genes x cells table, returns one row per cell with the number of
## detected genes and E for the genes in `keep`. The full matrix is never
## copied, so peak memory is that of fread() alone.
idh_read_expr <- function(path, keep) {
  cat("reading", basename(path), "\n")
  dt    <- fread(file = path, showProgress = FALSE)
  genes <- gsub("['\"]", "", dt[[1]])              # IDH-A / IDH-O files quote gene names
  miss  <- setdiff(keep, genes)
  if (length(miss)) stop(basename(path), ": genes not found: ", paste(miss, collapse = ", "))
  ## GSE70630 holds NA for 21 genes in the cells of two tumours, hence na.rm
  n_gene <- vapply(2:ncol(dt), function(j) sum(dt[[j]] > 0, na.rm = TRUE), numeric(1))
  sub <- t(as.matrix(dt[match(keep, genes), -1]))
  colnames(sub) <- keep
  if (anyNA(sub)) stop(basename(path), ": NA among the genes kept")
  cat(sprintf("  %d genes x %d cells; genes detected per cell: median %.0f\n",
              length(genes), nrow(sub), median(n_gene)))
  cbind(data.table(cell = names(dt)[-1], nGene = n_gene), as.data.table(sub))
}

idh_tumour_from_cell <- function(cell) {
  p <- toupper(sub("[-_]P[0-9]+[-_].*$", "", cell))
  p <- sub("(NEG|POS)$", "", p)
  ifelse(grepl("^[0-9]+$", p), paste0("MGH", p), p)
}

## GSE131928 sheet: a GEO template; the cell table starts under "Sample name".
idh_read_gbm_meta <- function(path) {
  x <- as.data.frame(readxl::read_excel(path, sheet = 1, col_names = FALSE,
                                        .name_repair = "minimal"))
  h <- which(x[[1]] == "Sample name")[1]
  if (is.na(h)) stop("header row 'Sample name' not found in ", basename(path))
  m <- x[(h + 1):nrow(x), ]
  names(m) <- as.character(unlist(x[h, ]))
  data.table(cell = m[["Sample name"]], patient = m[["tumour name"]],
             age = m[["adult/pediatric"]])
}

idh_cache <- file.path(IDH_OUT, "idh_scrna_cells.rds")
if (file.exists(idh_cache) && all(IDH_KEEP %in% names(readRDS(idh_cache)))) {
  IDH_CELLS <- readRDS(idh_cache)
  cat("per-cell table read from cache:", nrow(IDH_CELLS), "cells\n")
} else {
  gbm <- idh_read_expr(IDH_FILES[id == "gbm", path], IDH_KEEP)
  gbm <- merge(gbm, idh_read_gbm_meta(IDH_FILES[id == "gbm_meta", path]),
               by = "cell", all.x = TRUE, sort = FALSE)
  gbm[, dataset := "GBM_IDHwt"]
  idha <- idh_read_expr(IDH_FILES[id == "idha", path], IDH_KEEP)
  idha[, `:=`(patient = idh_tumour_from_cell(cell), age = "adult", dataset = "IDH_A")]
  idho <- idh_read_expr(IDH_FILES[id == "idho", path], IDH_KEEP)
  idho[, `:=`(patient = idh_tumour_from_cell(cell), age = "adult", dataset = "IDH_O")]
  IDH_CELLS <- rbindlist(list(gbm, idha, idho), use.names = TRUE)
  rm(gbm, idha, idho); invisible(gc())
  saveRDS(IDH_CELLS, idh_cache)
}

stopifnot(!anyNA(IDH_CELLS$patient), !anyNA(IDH_CELLS$age),
          IDH_CELLS[, uniqueN(dataset), by = patient][, all(V1 == 1)],   # tumour names unique across studies
          IDH_CELLS[dataset == "GBM_IDHwt" & age == "adult", uniqueN(patient)] == 20,
          IDH_CELLS[dataset == "GBM_IDHwt" & age == "pediatric", uniqueN(patient)] == 8,
          IDH_CELLS[dataset == "IDH_A", uniqueN(patient)] == 10,
          IDH_CELLS[dataset == "IDH_O", uniqueN(patient)] == 6)

# Cell types and QC against the published counts

idh_sc <- sapply(NM_SETS, function(g) rowMeans(as.matrix(IDH_CELLS[, g, with = FALSE])))
IDH_CELLS[, nm_max := do.call(pmax, as.data.frame(idh_sc))]
IDH_CELLS[, celltype := "Malignant"]
IDH_CELLS[idh_sc[, "Oligodendrocyte"] > NM_SCORE, celltype := "Oligodendrocyte"]
IDH_CELLS[idh_sc[, "Tcell"]           > NM_SCORE, celltype := "T cell"]
IDH_CELLS[idh_sc[, "Macrophage"]      > NM_SCORE, celltype := "Macrophage"]
IDH_CELLS[, group := fifelse(dataset == "GBM_IDHwt" & age != "adult", "pedGBM_IDHwt", dataset)]

## Published: Neftel 2019 (7,930 cells; malignant cluster 6,864), Venteicher
## 2017 (6,341; 5,097 malignant), Tirosh 2016 (4,347; 4,044 malignant).
IDH_QC <- merge(
  dcast(IDH_CELLS[, .N, by = .(dataset, celltype)], dataset ~ celltype, value.var = "N", fill = 0),
  data.table(dataset = c("GBM_IDHwt", "IDH_A", "IDH_O"),
             cells_published = c(7930, 6341, 4347),
             malignant_published = c(6864, 5097, 4044)), by = "dataset")
IDH_QC[, cells := IDH_CELLS[, .N, by = dataset][IDH_QC, on = "dataset", N]]
IDH_QC[, malignant_diff_pct := round(100 * (Malignant - malignant_published) / malignant_published, 2)]
cat("\n== cell-type calls vs published counts ==\n"); print(IDH_QC)
stopifnot(all(IDH_QC$cells == IDH_QC$cells_published))

# Per-patient summary (malignant cells)

idh_tpm <- function(E) 10 * (2^E - 1)                      # back to TPM
idh_pb  <- function(E) log2(mean(idh_tpm(E)) + 1)          # pseudobulk, log2(TPM + 1)

IDH_MAL <- IDH_CELLS[celltype == "Malignant"]
IDH_MAL[, pos := MAOB > DET_THR]
IDH_MAL[, ac  := rowMeans(as.matrix(.SD)), .SDcols = AC_GENES]

IDH_PT <- IDH_MAL[, .(
  n_cells       = .N,
  median_nGene  = median(nGene),
  pct_pos       = 100 * mean(pos),
  pct_pos_tpm10 = 100 * mean(MAOB > 1),
  pb_MAOB       = idh_pb(MAOB),
  pb_MAOA       = idh_pb(MAOA),
  ratio_B_to_A  = mean(idh_tpm(MAOB)) / mean(idh_tpm(MAOA)),   # linear pseudobulk ratio
  ac_mean       = mean(ac)), by = .(group, dataset, patient)]
cat("\ntumours dropped for <", MIN_CELLS, "malignant cells:",
    paste(IDH_PT[n_cells < MIN_CELLS, paste0(patient, " (", n_cells, ")")], collapse = ", "), "\n")
IDH_PT <- IDH_PT[n_cells >= MIN_CELLS]
IDH_PT[, idh := fifelse(dataset == "GBM_IDHwt", "wt", "mut")]

## adult tumours only from here on; paediatric GBM stays in the table
ADULT    <- c("GBM_IDHwt", "IDH_A", "IDH_O")
IDH_MALA <- IDH_MAL[group %in% ADULT & patient %in% IDH_PT$patient]
IDH_MALA[, idh := factor(fifelse(group == "GBM_IDHwt", "wt", "mut"), levels = c("wt", "mut"))]

## depth-adjusted detection: logistic model with patient and log(genes detected),
## predicted at the overall median depth (same construction as Fig. 3c).
## Tumours with no MAOB-positive cell separate perfectly; their prediction is 0.
idh_fit_depth <- suppressWarnings(
  glm(pos ~ 0 + patient + log(nGene), family = binomial, data = IDH_MALA))
IDH_PT[group %in% ADULT, pct_pos_depth_adj := 100 * predict(
  idh_fit_depth, data.frame(patient = patient, nGene = median(IDH_MALA$nGene)), type = "response")]

## depth-matched: cells inside the pooled interquartile range of genes detected
idh_win <- quantile(IDH_MALA$nGene, c(0.25, 0.75))
IDH_PT <- merge(IDH_PT, IDH_MALA[nGene >= idh_win[1] & nGene <= idh_win[2],
                                 .(n_win = .N, pct_pos_depth_win = 100 * mean(pos)), by = patient],
                by = "patient", all.x = TRUE)
IDH_PT[n_win < MIN_STRAT, pct_pos_depth_win := NA_real_]

## astrocytic-score tertiles, cut-offs pooled over adult malignant cells
idh_cuts <- quantile(IDH_MALA$ac, c(1/3, 2/3))
IDH_MALA[, ac_tertile := cut(ac, c(-Inf, idh_cuts, Inf), labels = c("Low", "Middle", "High"))]
IDH_AC <- IDH_MALA[, .(n_cells = .N, pct_pos = 100 * mean(pos)),
                   by = .(group, patient, ac_tertile)][n_cells >= MIN_STRAT]
IDH_PT <- merge(IDH_PT, IDH_AC[ac_tertile == "High", .(patient, pct_pos_ac_high = pct_pos)],
                by = "patient", all.x = TRUE)

## excluding cells with an intermediate non-malignant score (2 to 4)
IDH_PT <- merge(IDH_PT, IDH_MAL[nm_max <= 2, .(n_strict = .N, pct_pos_strict = 100 * mean(pos)),
                                by = patient], by = "patient", all.x = TRUE)
IDH_PT[n_strict < MIN_CELLS, pct_pos_strict := NA_real_]

setorder(IDH_PT, group, -pct_pos)
cat("\n== per-patient summary ==\n")
print(IDH_PT[, .(group, patient, n_cells, median_nGene, pct_pos = round(pct_pos, 1),
                 depth_adj = round(pct_pos_depth_adj, 1), tpm10 = round(pct_pos_tpm10, 1),
                 pb_MAOB = round(pb_MAOB, 2), pb_MAOA = round(pb_MAOA, 2))])
cat("\n== group medians (patients) ==\n")
print(IDH_PT[, .(tumours = .N, cells = sum(n_cells),
                 pct_pos_median = round(median(pct_pos), 2),
                 q1 = round(quantile(pct_pos, 0.25), 2), q3 = round(quantile(pct_pos, 0.75), 2),
                 pb_MAOB_median = round(median(pb_MAOB), 2),
                 median_nGene = median(median_nGene)), by = group])

# Patient-level tests (IDH-wildtype GBM vs IDH-mutant, adults)

## Wilcoxon rank-sum, normal approximation (ties at zero). AUC = P(wt > mut).
idh_test <- function(dat, var, label, mut_groups = c("IDH_A", "IDH_O")) {
  x <- dat[group == "GBM_IDHwt" & !is.na(get(var)), get(var)]
  y <- dat[group %in% mut_groups & !is.na(get(var)), get(var)]
  w <- wilcox.test(x, y, exact = FALSE, conf.int = TRUE)
  data.table(analysis = label, variable = var, n_wt = length(x), n_mut = length(y),
             median_wt = median(x), median_mut = median(y),
             estimate_type = "Hodges-Lehmann shift, wt - mut",
             estimate = unname(w$estimate), CI_low = w$conf.int[1], CI_high = w$conf.int[2],
             AUC = unname(w$statistic) / (length(x) * length(y)), P = w$p.value)
}
IDH_AD <- IDH_PT[group %in% ADULT]
IDH_STATS <- rbind(
  idh_test(IDH_AD, "pct_pos",           "PRIMARY: MAOB-positive malignant cells (%)"),
  idh_test(IDH_AD, "pct_pos",           "wt vs astrocytoma only", "IDH_A"),
  idh_test(IDH_AD, "pct_pos",           "wt vs oligodendroglioma only", "IDH_O"),
  idh_test(IDH_AD, "pct_pos_tpm10",     "detection threshold TPM > 10"),
  idh_test(IDH_AD, "pct_pos_depth_adj", "depth-adjusted"),
  idh_test(IDH_AD, "pct_pos_depth_win", "depth-matched window"),
  idh_test(IDH_AD, "pct_pos_ac_high",   "top astrocytic-score tertile only"),
  idh_test(IDH_AD, "pct_pos_strict",    "intermediate non-malignant scores excluded"),
  idh_test(IDH_AD, "pb_MAOB",           "pseudobulk MAOB, log2(TPM + 1)"),
  idh_test(IDH_AD, "pb_MAOA",           "pseudobulk MAOA, log2(TPM + 1)"),
  idh_test(IDH_AD, "ratio_B_to_A",      "MAOB/MAOA, linear pseudobulk ratio"))
IDH_STATS[2:3, P_holm := p.adjust(P, "holm")]

## tumours with at least 5 % MAOB-positive malignant cells
idh_tab5 <- table(idh = IDH_AD$idh, ge5 = IDH_AD$pct_pos >= 5)
cat("\n== tumours with >= 5 % MAOB-positive malignant cells ==\n"); print(idh_tab5)
cat("Fisher exact P =", signif(fisher.test(idh_tab5)$p.value, 3), "\n")

## control genes: per-patient detection, same test
IDH_CTRL_PT <- melt(IDH_MALA[, lapply(.SD, function(x) 100 * mean(x > DET_THR)),
                             by = .(group, patient), .SDcols = c("MAOB", CTRL_GENES)],
                    id.vars = c("group", "patient"), variable.name = "gene", value.name = "pct")
IDH_CTRL <- rbindlist(lapply(c("MAOB", CTRL_GENES), function(g) {
  r <- idh_test(IDH_CTRL_PT[gene == g], "pct", g); r[, variable := NULL]; setnames(r, "analysis", "gene"); r }))
cat("\n== control genes, % of malignant cells with the gene detected ==\n")
print(IDH_CTRL[, .(gene, median_wt = round(median_wt, 1), median_mut = round(median_mut, 1),
                   AUC = round(AUC, 3), P = signif(P, 3))])

# Cell-level mixed model (supporting)

if (HAS_LME4) {
  idh_or <- function(fit, label) {
    s <- summary(fit)$coefficients["idhmut", ]
    data.table(analysis = label, variable = "pos (cell level)",
               n_wt = IDH_AD[idh == "wt", .N], n_mut = IDH_AD[idh == "mut", .N],
               estimate_type = "odds ratio, mut vs wt",
               estimate = exp(s[["Estimate"]]),
               CI_low   = exp(s[["Estimate"]] - 1.96 * s[["Std. Error"]]),
               CI_high  = exp(s[["Estimate"]] + 1.96 * s[["Std. Error"]]), P = s[["Pr(>|z|)"]])
  }
  idh_g1 <- lme4::glmer(pos ~ idh + scale(log(nGene)) + (1 | patient),
                        family = binomial, data = IDH_MALA)
  idh_g2 <- lme4::glmer(pos ~ idh + scale(log(nGene)) + scale(ac) + (1 | patient),
                        family = binomial, data = IDH_MALA)
  IDH_STATS <- rbind(IDH_STATS,
                     idh_or(idh_g1, "GLMM: depth + patient random intercept"),
                     idh_or(idh_g2, "GLMM: depth + astrocytic score + patient random intercept"),
                     fill = TRUE)
} else cat("\nlme4 not installed: mixed model skipped (install.packages(\"lme4\"))\n")

cat("\n== tests (estimate: Hodges-Lehmann shift wt - mut; odds ratio for the GLMM rows) ==\n")
print(IDH_STATS[, .(analysis, n_wt, n_mut, median_wt = round(median_wt, 2), median_mut = round(median_mut, 2),
                    estimate = signif(estimate, 3), CI_low = signif(CI_low, 3), CI_high = signif(CI_high, 3),
                    AUC = round(AUC, 3), P = signif(P, 3))])

fwrite(IDH_QC,    file.path(IDH_OUT, "idh_scrna_qc.csv"))
fwrite(IDH_PT,    file.path(IDH_OUT, "idh_scrna_patient.csv"))
fwrite(IDH_STATS, file.path(IDH_OUT, "idh_scrna_stats.csv"))
fwrite(IDH_CTRL,  file.path(IDH_OUT, "idh_scrna_controls.csv"))
## objects read by paper_figures.R
saveRDS(list(AD = IDH_AD, STATS = IDH_STATS, CTRL_PT = IDH_CTRL_PT, CTRL = IDH_CTRL, AC = IDH_AC,
             QC = IDH_QC, ADULT = ADULT), file.path(IDH_OUT, "figdata_idh_scrna.rds"))
