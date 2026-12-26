suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(), "inputs")
out <- file.path(PROJ_DIR, "figures")
panel_dir <- file.path(out, "source_data", "csv")
table_dir <- file.path(out, "tables")

read_input <- function(name, fields, folder = "recalc") {
  path <- file.path(PROJ_DIR, folder, paste0(name, ".rds"))
  if (!file.exists(path)) stop("Missing input: ", path)
  x <- readRDS(path)
  missing <- fields[vapply(fields, function(k) !length(x[[k]]), logical(1))]
  if (length(missing)) stop(name, " missing fields: ", paste(missing, collapse = ", "))
  x
}

ID <- read_input("figdata_idh_scrna", c("AD", "STATS", "CTRL_PT", "CTRL", "AC"))
BK <- read_input("figdata_bulk_idh", c("TCX", "GLX", "CP", "STATS", "COX", "METH", "HOTSPOT"))
SC <- read_input("figdata_scrna_states", c("CELLS", "TYPES", "TUM", "D", "GSEA"))
CN <- read_input("figdata_cna", c("CELLS", "GROUPS", "TUM", "STATS", "PARAMS"))
MS <- read_input("figdata_meth_subtype", "METH_SUB")
FD <- read_input("figure_data", c("A_cells", "B_cells", "A_neftel", "B_neftel",
                                  "B_doublet", "B_patient", "B_depth", "T_cn"), "Figure")
RC <- list(
  copykat = read_input("copykat_sens", c("g", "n", "nFeat", "pct")),
  direction = read_input("direction_patient", c("patient", "pct_Myeloid", "pct_Tumour")),
  ratio = read_input("ratio_linear", c("pooled", "patient")),
  depth = read_input("neftel_depth", "depth")
)

IDH_LEV <- c("IDHwt", "IDHmut-non-codel", "IDHmut-codel")
fmt_n <- function(x) formatC(round(x), format = "d", big.mark = ",")
SRC <- list()
TESTS <- list()

src <- function(id, d) {
  if (!nrow(d)) stop("Empty panel: ", id)
  if (id %in% names(SRC)) stop("Duplicate panel: ", id)
  SRC[[id]] <<- as.data.table(d)
  invisible(NULL)
}

add_test <- function(figure, comparison, test, n, estimate, p, p_holm = NA) {
  TESTS[[length(TESTS) + 1]] <<- data.table(figure = figure, comparison = comparison, test = test, n = as.character(n),
                                            estimate = as.numeric(estimate), p = as.numeric(p),
                                            p_holm = as.numeric(p_holm))
  invisible(NULL)
}

cr_logit <- function(formula, data, cluster, term) {
  data <- as.data.frame(data)
  rownames(data) <- NULL
  fit <- glm(formula, family = binomial, data = data)
  X <- model.matrix(fit)[, !is.na(coef(fit)), drop = FALSE]
  S <- rowsum(X * (fit$y - fit$fitted.values), data[[cluster]][as.integer(rownames(X))])
  B <- summary(fit)$cov.unscaled
  G <- nrow(S)
  V <- B %*% crossprod(S) %*% B * G / (G - 1)
  b <- coef(fit)[[term]]
  se <- sqrt(V[term, term])
  data.table(estimate = b, se_naive = sqrt(B[term, term]), se_robust = se, p = 2 * pnorm(-abs(b / se)),
             n = nrow(X), patients = G)
}

bk_stat <- function(cohort, variable, subset, analysis = NULL) {
  s <- BK$STATS
  i <- which(s$cohort == cohort & s$variable == variable & s$subset == subset)
  if (!is.null(analysis)) i <- i[grepl(analysis, s$analysis[i], fixed = TRUE)]
  if (!length(i)) stop("Missing comparison: ", cohort, ", ", variable, ", ", subset)
  s[i[1], ]
}

BK$TCX$idh3 <- factor(BK$TCX$idh3, levels = IDH_LEV)
BK$GLX$idh3 <- factor(BK$GLX$idh3, levels = IDH_LEV)
BK$CP$idh3  <- factor(BK$CP$idh3,  levels = IDH_LEV)
ID_MAP <- c(GBM_IDHwt = "IDHwt", IDH_A = "IDHmut-non-codel", IDH_O = "IDHmut-codel")

wt_vs_mut <- function(d, by) {
  d[, .(n_wt = sum(idh3 == "IDHwt"), n_mut = sum(idh3 != "IDHwt"),
        p = if (sum(idh3 == "IDHwt") > 1 && sum(idh3 != "IDHwt") > 1)
          wilcox.test(MAOB[idh3 == "IDHwt"], MAOB[idh3 != "IDHwt"])$p.value else NA_real_), by = by]
}

# Cell type and detection depth

ND <- as.data.table(FD$B_cells)[type == "GBM"]
ND[, grp := fifelse(celltype == "Glioma" & ck %in% "aneuploid", "Malignant", celltype)]
ND[, grp1 := fifelse(grp == "Malignant", "Malignant", fifelse(celltype == "Glioma", "GliomaOther", celltype))]
set.seed(1)
ND <- ND[sample(.N)]
src("1A", ND[, .(cell, patient, UMAP_1 = X, UMAP_2 = Y, author_celltype = celltype, copykat = ck,
                 group = fifelse(grp1 == "GliomaOther", "Glioma, not aneuploid", grp1))])
src("1B", ND[, .(cell, patient, UMAP_1 = X, UMAP_2 = Y, MAOB_lognorm = MAOB)])

F1C_ROWS <- c("Malignant", "Astrocyte", "Neuron", "OPC", "Oligodendrocyte", "Vascular",
              "Pericyte", "Myeloid / immune", "T cell", "B cell")
F1C_COLS <- c("GSE84465 core", "GSE84465 periphery", "GSE182109 ndGBM", "GSE131928 GBM")
map_a <- c(Neoplastic = "Malignant", Astrocyte = "Astrocyte", Neuron = "Neuron", OPC = "OPC",
           Oligodendrocyte = "Oligodendrocyte", Vascular = "Vascular", Immune = "Myeloid / immune")
map_b <- c(Malignant = "Malignant", Oligo = "Oligodendrocyte", Endo = "Vascular",
           Pericytes = "Pericyte", Myeloid = "Myeloid / immune", TCells = "T cell", BCells = "B cell")
map_c <- c(Malignant = "Malignant", Oligodendrocyte = "Oligodendrocyte", Macrophage = "Myeloid / immune",
           `T cell` = "T cell")
f1c_d <- rbind(
  as.data.table(FD$A_cells)[, .(n = .N, pos = sum(MAOB > 0)),
                            by = .(ct = map_a[celltype], ds = ifelse(tissue == "Core", F1C_COLS[1], F1C_COLS[2]))],
  ND[grp %in% names(map_b), .(ds = F1C_COLS[3], n = .N, pos = sum(MAOB > 0)), by = .(ct = map_b[grp])],
  SC$TYPES[celltype %in% names(map_c), .(ct = map_c[celltype], ds = F1C_COLS[4], n = cells, pos = MAOB_detected)],
  use.names = TRUE)
f1c_d <- merge(CJ(ct = F1C_ROWS, ds = F1C_COLS), f1c_d, by = c("ct", "ds"), all.x = TRUE)
f1c_d[, pct := ifelse(!is.na(n) & n >= 10, 100 * pos / n, NA_real_)]
f1c_d[, ct := factor(ct, levels = rev(F1C_ROWS))]
src("1C", f1c_d[order(ds, -as.integer(ct)), .(data_set = ds, cell_type = ct, cells = n, MAOB_detected = pos,
                                               pct_detected = pct)])

f1e_c <- ND[grp %in% c("Malignant", "Myeloid")]
f1e_c[, bin := cut(nFeature, c(0, seq(1000, 6000, 500), Inf), right = FALSE)]
f1e_b <- f1e_c[, .(n = .N, pct = 100 * mean(MAOB > 0), x = as.numeric(median(nFeature))), by = .(grp, bin)][n >= 100][order(grp, x)]
f1e_m <- cr_logit(det ~ cell_type + log(nFeature) + patient,
                  f1e_c[, .(det = as.integer(MAOB > 0), cell_type = factor(grp, levels = c("Malignant", "Myeloid")),
                            nFeature, patient = factor(patient))], "patient", "cell_typeMyeloid")
add_test("1E", "Myeloid vs malignant cells, MAOB detected, adjusted for log(genes) and patient",
         "logistic regression, patient-clustered robust SE", sprintf("%d cells, %d patients", f1e_m$n, f1e_m$patients),
         f1e_m$estimate, f1e_m$p)
src("1E", f1e_b[, .(cell_group = grp, genes_detected_bin = bin, cells = n, median_genes = x, pct_detected = pct)])

f1d_k <- as.data.table(RC$direction)
f1d_up <- f1d_k[, sum(pct_Tumour > pct_Myeloid)]
f1d_p <- binom.test(f1d_up, nrow(f1d_k))$p.value
add_test("1D", "Malignant above myeloid cells, per patient (ndGBM)", "two-sided sign test",
         sprintf("%d patients", nrow(f1d_k)), f1d_up, f1d_p)
src("1D", f1d_k[, .(patient, myeloid_cells = n_Myeloid, malignant_cells = n_Tumour, pct_myeloid = pct_Myeloid,
                    pct_malignant = pct_Tumour)])

# Malignant cell states

f2a_d <- rbind(as.data.table(FD$B_neftel)[, .(module, patient = Patient, r = adj, ds = "GSE182109")],
               as.data.table(FD$A_neftel)[, .(module, patient = Patient, r = adj, ds = "GSE84465")])
src("2A", f2a_d[, .(data_set = ds, patient, module = paste0(module, "-like"), partial_rho = r)])

f2b_d <- copy(SC$CELLS)[celltype == "Malignant"][, pos := MAOB > 0][order(pos)]
src("2B", f2b_d[, .(cell, tumour = patient, UMAP_1, UMAP_2,
                    MAOB_detected = pos)])

SC_MARK <- data.table(gene  = c("GFAP", "AQP4", "CLU", "CHI3L1", "CD44", "OLIG2", "PDGFRA", "SOX4", "DLL3", "MKI67", "TOP2A"),
                      state = c("AC", "AC", "AC", "MES", "MES", "OPC", "OPC", "NPC", "NPC", "Cycling", "Cycling"))
f2c_d <- rbindlist(lapply(SC_MARK$gene, function(g) data.table(gene = g, patient = colnames(SC$D), d = SC$D[g, ])))
f2c_d <- merge(f2c_d, SC_MARK, by = "gene")[!is.na(d)]
src("2C", f2c_d[order(match(gene, SC_MARK$gene), patient), .(state, gene, tumour = patient, difference_mean_log_expression = d)])

gs_label <- function(x) {
  lab <- c(STATE_AC = "AC-like", STATE_MES1 = "MES1-like", STATE_MES2 = "MES2-like", STATE_OPC = "OPC-like",
           STATE_NPC1 = "NPC1-like", STATE_NPC2 = "NPC2-like", `STATE_G1/S` = "G1/S", `STATE_G2/M` = "G2/M",
           VERHAAK_GLIOBLASTOMA_CLASSICAL = "Classical", VERHAAK_GLIOBLASTOMA_MESENCHYMAL = "Mesenchymal",
           VERHAAK_GLIOBLASTOMA_NEURAL = "Neural", VERHAAK_GLIOBLASTOMA_PRONEURAL = "Proneural",
           LEIN_ASTROCYTE_MARKERS = "Astrocyte", LEIN_NEURON_MARKERS = "Neuron",
           LEIN_OLIGODENDROCYTE_MARKERS = "Oligodendrocyte")
  ifelse(x %in% names(lab), lab[x], sub("^STATE_", "", x))
}

f2d_d <- SC$GSEA[prespecified == TRUE]
f2d_d[, block := factor(ifelse(grepl("^STATE_", pathway), "Neftel states",
                        ifelse(grepl("^VERHAAK_", pathway), "Subtypes", "Cell types")),
                        levels = c("Neftel states", "Subtypes", "Cell types"))]
src("2D", f2d_d[order(block, -NES), .(block, gene_set = pathway, label = gs_label(pathway), NES, FDR = padj,
                                       tumours_same_sign, tumours)])

# Bulk RNA and protein

src("3A", as.data.table(BK$TCX)[!is.na(idh3), .(patient, idh_1p19q = idh3, MAOB)])
src("3B", as.data.table(BK$GLX)[!is.na(idh3), .(patient, idh_1p19q = idh3, MAOB)])
src("3C", as.data.table(BK$CP)[!is.na(MAOB_protein) & !is.na(idh3), .(patient, idh = idh3, MAOB_protein)])
f3d_d <- as.data.table(BK$TCX)[!is.na(idh3) & !is.na(purity)]
src("3D", f3d_d[, .(patient, idh_1p19q = idh3, purity, MAOB)])

f3e_cn <- as.data.table(FD$T_cn)
f3e_d <- merge(as.data.table(BK$TCX)[!is.na(idh3)], f3e_cn[, .(patient = short, MAOB_cn, MAOA_cn)], by = "patient")
f3e_d <- f3e_d[(sex_use == "male" & MAOB_cn == 1) | (sex_use == "female" & MAOB_cn == 2)]
f3e_d[, stratum := factor(ifelse(sex_use == "male", "Male, 1 copy", "Female, 2 copies"),
                          levels = c("Male, 1 copy", "Female, 2 copies"))]
f3e_p <- wt_vs_mut(f3e_d, "stratum")[, p_holm := p.adjust(p, "holm")]
for (i in seq_len(nrow(f3e_p))) add_test("3E", sprintf("IDH-wt vs IDH-mut, TCGA, %s", f3e_p$stratum[i]),
                                         "Wilcoxon rank-sum", sprintf("%d / %d", f3e_p$n_wt[i], f3e_p$n_mut[i]), NA,
                                         f3e_p$p[i], f3e_p$p_holm[i])
src("3E", f3e_d[, .(patient, sex = sex_use, MAOB_copies = MAOB_cn, MAOA_copies = MAOA_cn, idh_1p19q = idh3, MAOB)])

F3F_UNITS <- c(TCGA = "TCGA, VST units", GLASS = "GLASS, log2(TPM + 1)",
               CPTAC = "CPTAC, log2(FPKM-UQ + 1) and log2 ratio")
F3F_EST <- c(HL = "Hodges-Lehmann shift", LM = "Linear model")
f3f_rows <- list(
  list("TCGA", "MAOB", "all patients",                "Wilcoxon", "Unadjusted"),
  list("TCGA", "MAOB", "+ purity",                    NULL,       "+ purity"),
  list("TCGA", "MAOB", "+ purity, sex, age, grade",   NULL,       "+ purity, sex, age, grade"),
  list("TCGA", "MAOB", "purity > 0.9 only, + purity", NULL,       "Purity > 0.9, + purity"),
  list("TCGA", "MAOB", "hotspot call only, + purity", NULL,       "IDH hotspot call, + purity"),
  list("TCGA", "MAOB", "grade 2/3 only",              NULL,       "Grade 2-3 only"),
  list("TCGA", "MAOB", "grade 4 only",                NULL,       "Grade 4 only"),
  list("GLASS", "MAOB", "all patients",               "Wilcoxon", "Unadjusted"),
  list("GLASS", "MAOB", "+ purity, sex, age, grade",  NULL,       "+ purity, sex, age, grade"),
  list("CPTAC", "MAOB mRNA", "all tumours",           NULL,       "mRNA"),
  list("CPTAC", "MAOB_protein", "all tumours",        NULL,       "Protein"))
f3f_d <- rbindlist(lapply(f3f_rows, function(r) {
  s <- bk_stat(r[[1]], r[[2]], r[[3]], r[[4]])
  data.table(cohort = r[[1]], label = r[[5]], est = s$estimate, lo = s$ci_low, hi = s$ci_high,
             n = sprintf("%d/%d", s$n_a, s$n_b), p = s$p, method = s$analysis,
             estimator = if (grepl("Wilcoxon", s$analysis)) F3F_EST[["HL"]] else F3F_EST[["LM"]])
}))
f3f_d[, cohort := factor(F3F_UNITS[cohort], levels = F3F_UNITS)]
src("3F", f3f_d[, .(cohort_units = cohort, model = label, estimator, estimate = est, ci_low = lo, ci_high = hi,
                    n_wt_mut = n, p, method)])

# IDH and methylation

f4a_d <- as.data.frame(copy(ID$AD)[, idh3 := factor(ID_MAP[group], levels = IDH_LEV)])
src("4A", as.data.table(f4a_d)[, .(tumour = patient, group = idh3, pct_MAOB_positive = pct_pos)])
f4b_d <- copy(ID$AC)[, idh3 := factor(ID_MAP[group], levels = IDH_LEV)]
src("4B", f4b_d[, .(tumour = patient, group = idh3, astrocytic_tertile = ac_tertile, pct_MAOB_positive = pct_pos)])

SEX_LEV <- c("Male", "Female")
f4c_d <- as.data.table(BK$CP)[!is.na(idh3) & !is.na(MAOB_meth) & !is.na(sex)]
f4c_d[, sexf := factor(sex, levels = c("male", "female"), labels = SEX_LEV)]
src("4C", f4c_d[, .(patient, sex = sexf, idh = idh3, MAOB_methylation_beta = MAOB_meth)])

f4d_d <- as.data.table(BK$TCX)[!is.na(meth_MAOB) & !is.na(idh3) & !is.na(sex_use)]
f4d_d[, sexf := factor(sex_use, levels = c("male", "female"), labels = SEX_LEV)]
f4d_t <- rbindlist(lapply(SEX_LEV, function(s) rbindlist(lapply(IDH_LEV[2:3], function(g) {
  a <- f4d_d[sexf == s & idh3 == "IDHwt", meth_MAOB]
  b <- f4d_d[sexf == s & idh3 == g, meth_MAOB]
  data.table(sexf = factor(s, levels = SEX_LEV), a = "IDHwt", b = g, n = sprintf("%d / %d", length(a), length(b)),
             p = wilcox.test(a, b)$p.value)
}))))
f4d_t[, p_holm := p.adjust(p, "holm")]
for (i in seq_len(nrow(f4d_t))) add_test("4D", sprintf("TCGA MAOB promoter methylation, %s, IDH-wt vs %s", f4d_t$sexf[i], f4d_t$b[i]),
                                         "Wilcoxon rank-sum", f4d_t$n[i], NA, f4d_t$p[i], f4d_t$p_holm[i])
src("4D", f4d_d[, .(patient, sex = sexf, idh_1p19q = idh3, MAOB_promoter_methylation_beta = meth_MAOB)])

f4e_m <- as.data.table(BK$METH)[gene == "MAOB" & sex != "both"]
f4e_d <- rbind(f4e_m[, .(idh, sex, kind = "Unadjusted", rho = rho_beta_expr, lo = rho_lo, hi = rho_hi)],
               f4e_m[, .(idh, sex, kind = "Given purity", rho = partial_rho_given_purity, lo = partial_lo, hi = partial_hi)])
f4e_d <- f4e_d[!is.na(rho)]
src("4E", f4e_d[, .(idh, sex, estimate = kind, rho, ci_low = lo, ci_high = hi)])

# Overall survival

F5A_MODELS <- c("All patients, unadjusted", "All patients, + IDH/1p19q", "All patients, + IDH/1p19q + covariates",
                "All patients, stratified by IDH/1p19q + covariates", "IDHwt, + covariates")
F5A_LABELS <- c("Unadjusted", "+ IDH/1p19q", "+ IDH/1p19q, age, grade, sex", "Stratified by IDH/1p19q, + covariates",
                "IDH-wt only, + covariates")
f5a_rows <- rbindlist(lapply(c("TCGA", "GLASS"), function(ch) data.table(cohort = ch, model = F5A_MODELS, label = F5A_LABELS)))
f5a_d <- as.data.table(BK$COX)[endpoint == "OS" & gene == "MAOB"][f5a_rows, on = c("cohort", "model")]
src("5A", f5a_d[, .(cohort, block = cohort, model = label, model_full = model, adjusted_for, n, events, HR_per_SD = hr_per_sd,
                    ci_low, ci_high, p, ph_test_p)])

km_set <- function(d, set) {
  d <- as.data.table(d)[!is.na(os_time) & os_time > 0 & !is.na(os_event) & !is.na(MAOB)]
  d[, grp := factor(ifelse(MAOB > median(MAOB), "High", "Low"), levels = c("High", "Low"))]
p <- pchisq(survdiff(Surv(os_time, os_event) ~ grp, data = d)$chisq, 1, lower.tail = FALSE)
  list(set = set, p = p, n = d[, .N, by = grp], data = d)
}

km_panels <- list(
  "5B" = km_set(BK$TCX[!is.na(BK$TCX$idh3), ], "TCGA, all patients"),
  "5C" = km_set(BK$TCX[which(BK$TCX$idh3 == "IDHwt"), ], "TCGA, IDH-wt"),
  "5D" = km_set(BK$TCX[which(BK$TCX$idh == "mut"), ], "TCGA, IDH-mut")
)
for (panel_id in names(km_panels)) {
  s <- km_panels[[panel_id]]
  add_test(panel_id, sprintf("TCGA overall survival, MAOB above vs below the median, %s", s$set), "log-rank",
           sprintf("%d / %d", s$n[grp == "High", N], s$n[grp == "Low", N]), NA, s$p)
  if (panel_id == "5D") {
    src(panel_id, s$data[, .(patient, MAOB, MAOB_group = grp, os_months = os_time, os_event)])
  } else {
    src(panel_id, s$data[, .(set = s$set, patient, idh_1p19q = idh3, MAOB, MAOB_group = grp,
                             os_months = os_time, os_event)])
  }
}

# CopyKat and patient-level detection

fs1a_d <- ND[, .(cell, X, Y, call = fifelse(celltype != "Glioma", "Not glioma",
                                    fifelse(is.na(ck), "Not called", fifelse(ck == "aneuploid", "Aneuploid", "Diploid"))))]
src("S1A", fs1a_d[, .(cell, UMAP_1 = X, UMAP_2 = Y, copykat_call = call)])
fs1b_d <- as.data.table(RC$copykat)
fs1b_nm <- c(`Glioma (aneuploid)` = "Glioma, aneuploid", `Glioma (diploid)` = "Glioma, diploid",
             `Glioma (CopyKat NA)` = "Glioma, not called", Myeloid = "Myeloid")
src("S1B", fs1b_d[, .(group = fs1b_nm[g], cells = n, median_genes = nFeat, pct_detected = pct)])
fs1c_w <- as.data.table(FD$B_doublet)
src("S1C", fs1c_w[, .(cell_type = Assignment, MAOB_detected = pos, cells = n, median_genes = nFeat, PTPRZ1, GFAP, PTPRC)])

TYPE_LAB <- c(GBM = "ndGBM", `Recurrent GBM` = "rGBM", Astrocytoma = "Astrocytoma", Oligodendroglioma = "Oligodendroglioma")
BP <- as.data.table(FD$B_patient)[order(-MAOB_pct)]
BP[, `:=`(Patient = factor(Patient, levels = Patient), Type = factor(Type, levels = names(TYPE_LAB)))]
src("S2A", BP[, .(patient = Patient, type = TYPE_LAB[as.character(Type)], sex, malignant_cells = n, pct_MAOB_positive = MAOB_pct)])

fs2b_d <- as.data.table(FD$B_cells)[celltype == "Glioma" & ck %in% "aneuploid" & MAOB > 0 &
                                      patient %in% levels(BP$Patient), .(cell, Patient = patient, MAOB)]
fs2b_d <- merge(fs2b_d, BP[, .(Patient = as.character(Patient), Type)], by = "Patient")
src("S2B", fs2b_d[, .(cell, patient = Patient, MAOB_lognorm = MAOB)])

fs2c_d <- merge(BP[, .(Patient = as.character(Patient), Type, MAOB_pct)],
                as.data.table(FD$B_depth)[, .(Patient, pred_pct, depth = nFeature_RNA)], by = "Patient")
fs2c_r <- cor.test(fs2c_d$MAOB_pct, fs2c_d$pred_pct, method = "spearman", exact = FALSE)
add_test("S2C", "GSE182109 patients, observed vs depth-standardised MAOB detection", "Spearman",
         sprintf("%d patients", nrow(fs2c_d)), fs2c_r$estimate, fs2c_r$p.value)
src("S2C", fs2c_d[, .(patient = Patient, type = TYPE_LAB[as.character(Type)], observed_pct = MAOB_pct,
                      predicted_pct = pred_pct, genes_per_cell = depth)])

src("S2D", SC$TUM[order(-pct_pos)][, .(tumour = patient, malignant_cells = malignant, pct_MAOB_positive = pct_pos, used_in_within_tumour = used)])

# MAOA and control genes

GRP_LAB <- c(Tumour = "Malignant", Astrocyte = "Astrocyte", Neuron = "Neuron", OPC = "OPC",
             Oligodendrocyte = "Oligodendrocyte", Vascular = "Vascular", Endothelial = "Endothelial",
             Pericyte = "Pericyte", `Myeloid/lymphoid` = "Immune")
DS_LAB <- c(GSE84465 = "GSE84465", GSE182109 = "GSE182109 ndGBM")
map84 <- c(Neoplastic = "Tumour", Astrocyte = "Astrocyte", Neuron = "Neuron", OPC = "OPC",
           Oligodendrocyte = "Oligodendrocyte", Vascular = "Vascular", Immune = "Myeloid/lymphoid")
map182 <- c(Malignant = "Tumour", Myeloid = "Myeloid/lymphoid", TCells = "Myeloid/lymphoid", BCells = "Myeloid/lymphoid",
            Endo = "Endothelial", Pericytes = "Pericyte", Oligo = "Oligodendrocyte")
fs3a_d <- rbind(
  as.data.table(FD$A_cells)[!(celltype == "Neoplastic" & tissue == "Periphery"),
                            .(ds = "GSE84465", n = .N, MAOB = 100 * mean(MAOB > 0), MAOA = 100 * mean(MAOA > 0)),
                            by = .(grp = map84[celltype])],
  ND[grp %in% names(map182), .(ds = "GSE182109", n = .N, MAOB = 100 * mean(MAOB > 0), MAOA = 100 * mean(MAOA > 0)),
     by = .(grp = map182[grp])])
src("S3A", fs3a_d[, .(data_set = ds, cell_group = GRP_LAB[grp], cells = n, pct_MAOB = MAOB, pct_MAOA = MAOA)])

fs3b_lab <- function(x) as.data.table(x)[, `:=`(ds = factor(DS_LAB[ds], levels = DS_LAB),
                                                lab = factor(GRP_LAB[grp], levels = rev(GRP_LAB)))][]
src("S3B", rbind(fs3b_lab(RC$ratio$pooled)[, .(level = "pooled cells", data_set = ds, cell_group = lab, patient = NA_character_,
                                               log2_ratio = log2r)],
                 fs3b_lab(RC$ratio$patient)[, .(level = "patient", data_set = ds, cell_group = lab,
                                                patient = as.character(patient),
                                                log2_ratio = log2r)]))

FS3C_GENES <- c("MAOB", "MAOA", "GFAP", "LDHA", "ACTB")
fs3c_d <- copy(ID$CTRL_PT)[gene %in% FS3C_GENES]
fs3c_d[, `:=`(idh3 = factor(ID_MAP[group], levels = IDH_LEV), gene = factor(gene, levels = FS3C_GENES))]
src("S3C", fs3c_d[, .(gene, tumour = patient, group = idh3, pct_detected = pct)])

# Enrichment and correlations

src("S4A", SC$GSEA[grepl("^HALLMARK_", pathway)][order(-NES), .(gene_set = pathway, NES, FDR = padj, tumours_same_sign, tumours)])
fs4b_d <- copy(SC$GSEA)[, flip := padj_pooled_cells < 0.05 & sign(NES_pooled_cells) != sign(NES)]
src("S4B", fs4b_d[, .(gene_set = pathway, NES_within_tumour = NES, NES_pooled_cells, FDR_pooled_cells = padj_pooled_cells,
                      opposite_sign_FDR_below_0.05 = flip)])
fs4c_r <- cor(SC$GSEA$NES, SC$GSEA$NES_expr_adjusted, use = "complete.obs")
add_test("S4C", "GSE131928 gene sets, NES within-tumour vs decile-centred ranking", "Pearson correlation",
         sprintf("%d gene sets", sum(complete.cases(SC$GSEA$NES, SC$GSEA$NES_expr_adjusted))), fs4c_r, NA)
src("S4C", SC$GSEA[, .(gene_set = pathway, NES_within_tumour = NES, NES_decile_centred = NES_expr_adjusted)])

BN <- as.data.table(FD$B_neftel)
fs4d_s <- rbind(BN[, .(med = median(unadj), pos = sum(unadj > 0), k = .N), by = module][, kind := "Unadjusted"],
                BN[, .(med = median(adj), pos = sum(adj > 0), k = .N), by = module][, kind := "Given the other five modules"],
                as.data.table(RC$depth$depth)[, .(module, med, pos, k)][, kind := "Given the other five + log(genes per cell)"])
fs4d_s[, `:=`(block = "Neftel states", lab = paste0(module, "-like"))]
src("S4D", fs4d_s[, .(block, row = lab, estimate = kind, median_rho = med, patients_positive = pos, patients = k)])

# Grade, detection thresholds and methylation

GRADES <- c("G2", "G3", "G4")
fs5a_d <- as.data.table(BK$TCX)[!is.na(idh3) & !is.na(grade) & grade %in% GRADES]
fs5a_d[, g := match(grade, GRADES)]
fs5a_p <- wt_vs_mut(fs5a_d, "g")[order(g)][, p_holm := p.adjust(p, "holm")]
for (i in seq_len(nrow(fs5a_p))) add_test("S5A", sprintf("IDH-wt vs IDH-mut, TCGA, grade %d", fs5a_p$g[i] + 1),
                                          "Wilcoxon rank-sum", sprintf("%d / %d", fs5a_p$n_wt[i], fs5a_p$n_mut[i]), NA,
                                          fs5a_p$p[i], fs5a_p$p_holm[i])
src("S5A", fs5a_d[, .(patient, grade, idh_1p19q = idh3, MAOB)])

fs5b_rows <- c(`PRIMARY: MAOB-positive malignant cells (%)` = "Primary (detection > 0)",
               `detection threshold TPM > 10` = "Detection TPM > 10",
               `depth-adjusted` = "Depth-adjusted",
               `depth-matched window` = "Depth-matched cells only",
               `top astrocytic-score tertile only` = "Top astrocytic tertile only",
               `intermediate non-malignant scores excluded` = "Ambiguous cells excluded",
               `wt vs astrocytoma only` = "vs astrocytoma only",
               `wt vs oligodendroglioma only` = "vs oligodendroglioma only")
fs5b_d <- ID$STATS[analysis %in% names(fs5b_rows)][, label := fs5b_rows[analysis]]
src("S5B", fs5b_d[, .(analysis = label, analysis_full = analysis, n_wt, n_mut, difference = estimate, ci_low = CI_low,
                      ci_high = CI_high, P)])

fs5c_d <- as.data.table(BK$HOTSPOT)[recorded_status %in% c("wt", "mut") & hotspot_call %in% c("wt", "mut")]
src("S5C", fs5c_d[, .(recorded_status, hotspot_call, patients)])
src("S5D", f4d_d[, .(patient, sex = sexf, idh_1p19q = idh3, MAOB_promoter_methylation_beta = meth_MAOB, MAOB)])

F5E_SUB <- c(IDHwt = "IDH-wt", `IDHmut-non-codel` = "IDH-mut non-codel", `IDHmut-codel` = "IDH-mut codel")
fs5e_d <- as.data.table(MS$METH_SUB)
src("S5E", fs5e_d[, .(subtype, sex, n, grades, median_beta, rho_unadjusted = rho, p_unadjusted = p,
                      partial_rho_purity = rho_purity, p_purity, partial_rho_purity_grade = rho_adj, ci_low = lo_adj,
                      ci_high = hi_adj, p = p_adj, p_holm = p_adj_holm)])
for (i in seq_len(nrow(fs5e_d))) add_test("S5E", sprintf("TCGA MAOB promoter beta vs expression, %s, %s, given purity and grade",
                                                         F5E_SUB[fs5e_d$subtype[i]], fs5e_d$sex[i]),
                                          "partial Spearman (rank regression on purity rank and grade)", fs5e_d$n[i],
                                          fs5e_d$rho_adj[i], fs5e_d$p_adj[i], fs5e_d$p_adj_holm[i])

# Additional Cox models and sex comparison

fs6_rows <- data.table(
  cohort = c(rep("TCGA", 3), rep("GLASS", 2), rep("TCGA", 4), rep("TCGA", 3)),
  endpoint = c(rep("OS", 5), rep("PFS", 4), rep("OS", 3)),
  gene = c(rep("MAOB", 9), rep("MAOA", 3)),
  model = c("IDHwt grade 4, + MGMT promoter status + covariates", "IDHmut-non-codel, + covariates",
            "IDHmut-codel, + covariates",
            "IDHmut-non-codel, unadjusted", "IDHmut (all), unadjusted",
            "All patients, unadjusted", "All patients, + IDH/1p19q + covariates", "IDHwt, + covariates",
            "IDHmut (all), + covariates",
            "All patients, unadjusted", "All patients, + IDH/1p19q + covariates", "IDHwt, + covariates"),
  label = c("IDH-wt grade 4, + MGMT", "IDH-mut non-codel", "IDH-mut codel (age only)",
            "IDH-mut non-codel, unadjusted", "IDH-mut, all, unadjusted",
            "All, unadjusted", "All, + IDH/1p19q, covariates", "IDH-wt", "IDH-mut",
            "All, unadjusted", "All, + IDH/1p19q, covariates", "IDH-wt"),
  block = c(rep("TCGA OS, within IDH group", 3), rep("GLASS OS, IDH-mutant", 2),
            rep("TCGA PFS", 4), rep("TCGA OS, MAOA", 3)))
fs6a_d <- as.data.table(BK$COX)[fs6_rows, on = c("cohort", "endpoint", "gene", "model")]
src("S6A", fs6a_d[, .(block, model = label, model_full = model, cohort, endpoint, gene, adjusted_for, n, events,
                      HR_per_SD = hr_per_sd, ci_low, ci_high, p, ph_test_p)])

fs6b_d <- copy(BP)[, sexf := factor(sex, levels = c("female", "male"), labels = c("Female", "Male"))]
fs6b_n <- fs6b_d[, .N, by = sexf][order(sexf)]
fs6b_p <- wilcox.test(MAOB_pct ~ sexf, fs6b_d)$p.value
add_test("S6B", "GSE182109 patients, MAOB+ malignant cells, female vs male", "Wilcoxon rank-sum",
         sprintf("%d / %d", fs6b_n$N[1], fs6b_n$N[2]), NA, fs6b_p)
src("S6B", fs6b_d[, .(patient = Patient, sex = sexf, type = TYPE_LAB[as.character(Type)], pct_MAOB_positive = MAOB_pct)])

# Chromosome scores

S7_GRP <- c("Reference (immune)", "Oligodendrocyte", "Malignant MAOB-", "Malignant MAOB+")
s7_cells <- as.data.table(CN$CELLS)
src("S7A", s7_cells[dataset == "GBM_IDHwt" & grp %in% S7_GRP][, .(cell, tumour = patient, group = grp, chr7, chr10, chr7_minus_chr10 = s710,
                        gain7_loss10 = gain7_loss10)])
src("S7B", s7_cells[dataset == "IDH_O" & grp %in% S7_GRP][, .(cell, tumour = patient, group = grp, chr1p, chr19q, mean_1p_19q = s1p19q, loss_1p19q = loss1p19q)])
s7c_d <- as.data.table(CN$TUM)[dataset == "GBM_IDHwt" & maob_pos >= CN$PARAMS$MIN_POS]
src("S7C", s7c_d[, .(tumour = patient, malignant_cells = malignant, MAOB_pos_cells = maob_pos, tumour_carries_7_10 = hallmark,
                     pct_7_10_all = pct_710, pct_7_10_MAOB_neg = pct_710_neg, pct_7_10_MAOB_pos = pct_710_pos)])

s7d_d <- as.data.table(CN$TUM)[defining >= CN$PARAMS$MIN_CONF][, idh3 := factor(ID_MAP[dataset], levels = IDH_LEV)]
s7d_t <- rbindlist(lapply(IDH_LEV[2:3], function(g) {
  a <- s7d_d[idh3 == "IDHwt", pct_pos_def]
  b <- s7d_d[idh3 == g, pct_pos_def]
  data.table(a = "IDHwt", b = g, n = sprintf("%d / %d", length(a), length(b)), p = wilcox.test(a, b, exact = FALSE)$p.value)
}))[, p_holm := p.adjust(p, "holm")]
for (i in seq_len(nrow(s7d_t))) add_test("S7D", sprintf("MAOB+ malignant cells (%%) with the defining copy-number event, IDH-wt vs %s", s7d_t$b[i]),
                                         "Wilcoxon rank-sum", s7d_t$n[i], NA, s7d_t$p[i], s7d_t$p_holm[i])
src("S7D", s7d_d[, .(tumour = patient, group = idh3, malignant_cells = malignant, cells_with_defining_event = defining,
                     pct_MAOB_positive_all = pct_pos_all, pct_MAOB_positive_defining_event = pct_pos_def)])

# Supplementary tables

TESTS_HERE <- rbindlist(TESTS)

table_s1 <- function() {
  n_tum <- function(g) as.data.table(ID$AD)[ID_MAP[group] == g, uniqueN(patient)]
  rows <- list(
    list("GSE84465", "GEO", "Darmanis et al., Cell Rep 2017", "scRNA-seq, Smart-seq2",
         sprintf("IDH-wt GBM, %d patients, tumour core and periphery; %s cells after QC",
                              uniqueN(FD$A_cells$patient), fmt_n(nrow(FD$A_cells))),
         "1C; 2A; S3A, S3B"),
    list("GSE182109", "GEO; Single Cell Portal SCP1985", "Abdelfattah et al., Nat Commun 2022",
         "scRNA-seq, 10x Genomics 3' (V1 or V3); authors' cell types, UMAP and CopyKAT calls",
         sprintf("%d patients (ndGBM %d, rGBM %d, LGG %d), %s cells; ndGBM %s cells",
                              uniqueN(FD$B_cells$patient), uniqueN(FD$B_cells$patient[FD$B_cells$type == "GBM"]),
                              uniqueN(FD$B_cells$patient[FD$B_cells$type == "Recurrent GBM"]),
                              uniqueN(FD$B_cells$patient[!FD$B_cells$type %in% c("GBM", "Recurrent GBM")]),
                              fmt_n(nrow(FD$B_cells)), fmt_n(sum(FD$B_cells$type == "GBM"))),
         "1A-E; 2A; S1; S2A-C; S3A, S3B; S4D; S6B"),
    list("GSE131928", "GEO", "Neftel et al., Cell 2019", "scRNA-seq, Smart-seq2 (log2(TPM/10 + 1))",
         sprintf("adult IDH-wt GBM, %d tumours, %s malignant cells", uniqueN(SC$CELLS$patient),
                 fmt_n(SC$CELLS[celltype == "Malignant", .N])), "1C; 2B-D; 4A, 4B; S2D; S3C; S4A-C; S5B; S7"),
    list("GSE89567", "GEO", "Venteicher et al., Science 2017", "scRNA-seq, Smart-seq2",
         sprintf("IDH-mut astrocytoma, %d tumours", n_tum("IDHmut-non-codel")), "4A, 4B; S3C; S5B; S7D"),
    list("GSE70630", "GEO", "Tirosh et al., Nature 2016", "scRNA-seq, Smart-seq2",
         sprintf("IDH-mut, 1p/19q-codeleted oligodendroglioma, %d tumours", n_tum("IDHmut-codel")), "4A, 4B; S3C; S5B; S7B, S7D"),
    list("TCGA LGG and GBM", "GDC; cBioPortal lgggbm_tcga_pub, lgg_tcga_pan_can_atlas_2018, gbm_tcga_pan_can_atlas_2018",
         "Ceccarelli et al., Cell 2016; Liu et al., Cell 2018",
         "RNA-seq (STAR counts, DESeq2 VST), IDH/1p19q, MC3 mutations, ASCAT copy number, 450k methylation, survival",
         sprintf("%d primary tumours with IDH/1p19q group and MAOB; %d with ASCAT copy number; %d with promoter methylation",
                 as.data.table(BK$TCX)[!is.na(idh3) & !is.na(MAOB), .N], nrow(FD$T_cn),
                 as.data.table(BK$TCX)[!is.na(meth_MAOB), .N]),
         "3A, 3D-F; 4D, 4E; 5A-E; S5A, S5C-E; S6A, S6C"),
    list("GLASS", "cBioPortal difg_glass (Diffuse Glioma, GLASS Consortium)", "Varn et al., Cell 2022",
         "RNA-seq (log2 TPM + 1), survival",
         sprintf("primary tumours of %d patients who are not TCGA cases", as.data.table(BK$GLX)[!is.na(idh3), .N]),
         "3B, 3F; 5A; S6A, S6C"),
    list("CPTAC GBM", "cBioPortal gbm_cptac_2021", "Wang et al., Cancer Cell 2021",
         "RNA-seq, proteomics (log2 ratio), gene-level DNA methylation",
         sprintf("%d tumours with MAOB protein and IDH status; %d with methylation",
                 as.data.table(BK$CP)[!is.na(MAOB_protein) & !is.na(idh3), .N],
                 as.data.table(BK$CP)[!is.na(MAOB_meth) & !is.na(idh3), .N]), "3C, 3F; 4C"),
    list("Gene positions", "Ensembl BioMart, hsapiens_gene_ensembl", "Ensembl release 116",
         "chromosome, start and cytoband of each gene (GRCh38)", "", "S7"),
    list("Gene sets", "MSigDB via msigdbr 7.5.1; Neftel et al. 2019 Table S2",
         "Liberzon et al. 2015; Verhaak et al. 2010; Lein et al. 2007; Neftel et al. 2019",
         "Hallmark; glioblastoma subtypes; brain cell-type markers; malignant-cell meta-modules", "", "2A, 2D; S4"))
  rbindlist(lapply(rows, function(r) setNames(as.data.table(r), c("Data set", "Accession or source", "Reference",
                                                                  "Assay", "Samples analysed", "Figures"))))
}

ID_VAR <- c(pct_pos = "MAOB+ malignant cells (%), per tumour",
            pct_pos_tpm10 = "MAOB+ malignant cells (%, TPM > 10), per tumour",
            pct_pos_depth_adj = "MAOB+ malignant cells (%), depth-adjusted, per tumour",
            pct_pos_depth_win = "MAOB+ malignant cells (%), depth-matched cells, per tumour",
            pct_pos_ac_high = "MAOB+ malignant cells (%), top astrocytic-score tertile, per tumour",
            pct_pos_strict = "MAOB+ malignant cells (%), ambiguous cells excluded, per tumour",
            pb_MAOB = "pseudobulk MAOB, log2(TPM + 1), per tumour",
            pb_MAOA = "pseudobulk MAOA, log2(TPM + 1), per tumour",
            ratio_B_to_A = "MAOB / MAOA, ratio of linear pseudobulk TPM, per tumour",
            `pos (cell level)` = "MAOB detected (yes/no), per malignant cell")

table_s2 <- function() {
  b <- as.data.table(BK$STATS)[, .(source = "bulk_idh_maob.R", cohort, analysis, estimate_type = "", variable, subset,
                                   group_a, group_b, n_a, n_b, value_a, value_b, estimate, ci_low, ci_high, p,
                                   p_holm = NA_real_, note)]
  b[grepl("^Wilcoxon", analysis), estimate_type := "Hodges-Lehmann shift, a minus b (value_a, value_b: medians)"]
  b[grepl("^linear model", analysis), estimate_type := "coefficient of the linear model (see analysis)"]
  b[grepl("^Spearman", analysis), estimate_type := "Spearman rho"]
  b[analysis == "median", estimate_type := "median (value_a)"]
  b[subset == "IDH / 1p19q groups" & variable == "MAOB" & grepl("^Wilcoxon", analysis),
    p_holm := p.adjust(p, "holm"), by = cohort]
  s <- as.data.table(ID$STATS)
  glmm <- grepl("^odds ratio", s$estimate_type)
  s <- s[, .(source = "idh_scrna_maob.R", cohort = "GSE131928 / GSE89567 / GSE70630", analysis,
             estimate_type = ifelse(glmm, "odds ratio of MAOB detection, IDH-mut vs IDH-wt (cell level)",
                                    "Hodges-Lehmann shift, IDH-wt minus IDH-mut (value_a, value_b: medians)"),
             variable = unname(ID_VAR[variable]), subset = "",
             group_a = ifelse(glmm, "IDH-mut", "IDH-wt"), group_b = ifelse(glmm, "IDH-wt", "IDH-mut"),
             n_a = ifelse(glmm, n_mut, n_wt), n_b = ifelse(glmm, n_wt, n_mut),
             value_a = ifelse(glmm, NA_real_, median_wt), value_b = ifelse(glmm, NA_real_, median_mut),
             estimate, ci_low = CI_low, ci_high = CI_high, p = P, p_holm = P_holm,
             note = ifelse(glmm, "n: tumours; the model is fitted on malignant cells", ""))]
  k <- as.data.table(ID$CTRL)[, .(source = "idh_scrna_maob.R", cohort = "GSE131928 / GSE89567 / GSE70630",
                                  analysis = "Wilcoxon rank-sum", estimate_type, variable = paste(gene, "detected (% of malignant cells)"),
                                  subset = "control genes", group_a = "IDH-wt", group_b = "IDH-mut", n_a = n_wt, n_b = n_mut,
                                  value_a = median_wt, value_b = median_mut,
                                  estimate, ci_low = CI_low, ci_high = CI_high, p = P, p_holm = NA_real_, note = "")]
  cn <- as.data.table(CN$STATS)[, .(source = "cna_check_maob.R", cohort = "GSE131928 / GSE89567 / GSE70630",
                                    analysis = ifelse(grepl("sign test", estimate_type), "sign test", "Wilcoxon rank-sum"),
                                    estimate_type, variable = analysis, subset = "copy-number check (Figure S7)",
                                    group_a, group_b, n_a, n_b, value_a = median_a, value_b = median_b, estimate,
                                    ci_low, ci_high, p, p_holm = NA_real_, note = "")]
  cn_g <- as.data.table(CN$GROUPS)[, .(source = "cna_check_maob.R", cohort = dataset, analysis = "count",
                                       estimate_type = "cells with the event (%)", variable = paste("cells with", event),
                                       subset = paste("copy-number check (Figure S7):", grp), group_a = grp, group_b = "",
                                       n_a = cells, n_b = NA_real_, value_a = with_event, value_b = NA_real_,
                                       estimate = pct_event, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_,
                                       p_holm = NA_real_, note = sprintf("median score %.3f", score_median))]
  f <- TESTS_HERE[, .(source = paste0("paper_figures.R (Figure ", figure, ")"), cohort = "", analysis = test,
                      estimate_type = fifelse(is.na(estimate), "", "see analysis"), variable = comparison, subset = "",
                      group_a = "", group_b = "", n_a = NA_real_, n_b = NA_real_, value_a = NA_real_, value_b = NA_real_,
                      estimate, ci_low = NA_real_, ci_high = NA_real_, p, p_holm, note = paste("n:", n))]
  out <- rbind(b, s, k, cn, cn_g, f, fill = TRUE)
  out[, `:=`(n_a = as.numeric(n_a), n_b = as.numeric(n_b))]
  out[]
}

table_s4 <- function() {
  x <- as.data.table(BK$COX)
  x[, note := ""]
  x[grepl("[+] covariates", model) & (is.na(adjusted_for) | adjusted_for == ""),
    note := "no covariate entered (fewer than 10 events per model parameter); same model as the unadjusted row"]
  x[!is.na(ph_test_p) & ph_test_p < 0.05,
    note := trimws(paste(note, "proportional-hazards test (cox.zph) P < 0.05", sep = fifelse(note == "", "", "; ")))]
  x[]
}

tabs <- list(
  TableS1 = table_s1(),
  TableS2 = table_s2(),
  TableS3 = as.data.table(SC$GSEA)[order(-NES)],
  TableS4 = table_s4()
)
stopifnot(length(SRC) == 49L, all(vapply(tabs, nrow, integer(1)) > 0))
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
for (id in names(SRC)) fwrite(SRC[[id]], file.path(panel_dir, paste0("Figure", id, ".csv")))
for (id in names(tabs)) fwrite(tabs[[id]], file.path(table_dir, paste0(id, ".csv")))
