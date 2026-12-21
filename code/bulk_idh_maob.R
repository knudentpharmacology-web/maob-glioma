if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(),"inputs")
if (!dir.exists(PROJ_DIR)) stop("PROJ_DIR does not exist: ", PROJ_DIR,
                                "\nSet PROJ_DIR to the project folder and run again.")

BK_RAW  <- file.path(PROJ_DIR, "data", "cbioportal")
BK_OUT  <- file.path(PROJ_DIR, "recalc")
for (d in c(BK_RAW, BK_OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

EPV <- 10   # events per Cox model parameter required before a covariate is added

pk <- c("jsonlite", "survival")
pk_miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(pk_miss)) stop("Install first:  install.packages(c(",
                          paste0('"', pk_miss, '"', collapse = ", "), "))")
suppressPackageStartupMessages({ library(survival) })

BK_G3  <- c("IDHwt", "IDHmut-non-codel", "IDHmut-codel")
BK_ADJ <- c("age", "grade", "sex")

# cBioPortal

options(timeout = max(600, getOption("timeout")))

bk_get <- function(file, path, query = NULL, rows = TRUE) {
  f <- file.path(BK_RAW, file)
  if (!file.exists(f)) stop("Missing cBioPortal file: ", f)
  out <- tryCatch(jsonlite::fromJSON(f), error = function(e)
    stop(file, " could not be read (incomplete download?). Delete it and run again.\n  ", conditionMessage(e)))
  if (rows && (!is.data.frame(out) || !nrow(out))) stop(file, " holds no rows. Delete it and run again.")
  out
}
bk_clin <- function(study, level)
  bk_get(sprintf("clin__%s__%s.json", study, level), sprintf("/studies/%s/clinical-data", study),
         c(clinicalDataType = level, projection = "SUMMARY", pageSize = "10000000"))
bk_mol <- function(profile, sample_list, entrez) {
  d <- bk_get(sprintf("mol__%s__%s.json", profile, entrez),
              sprintf("/molecular-profiles/%s/molecular-data", profile),
              c(sampleListId = sample_list, entrezGeneId = entrez, projection = "SUMMARY"))
  setNames(suppressWarnings(as.numeric(d$value)), d$sampleId)
}
## long clinical table -> one row per sample or patient
bk_wide <- function(d, id) {
  ids <- unique(d[[id]]); at <- unique(d$clinicalAttributeId)
  m <- matrix(NA_character_, length(ids), length(at), dimnames = list(NULL, at))
  m[cbind(match(d[[id]], ids), match(d$clinicalAttributeId, at))] <- as.character(d$value)
  out <- data.frame(id = ids, m, stringsAsFactors = FALSE, check.names = FALSE)
  if (id == "sampleId") out$patient <- d$patientId[match(ids, d$sampleId)]
  out
}
bk_col   <- function(tab, ids, col)
  if (col %in% names(tab)) tab[[col]][match(ids, tab$id)] else rep(NA_character_, length(ids))
bk_first <- function(a, b) ifelse(is.na(a), b, a)
bk_num   <- function(x) suppressWarnings(as.numeric(x))
bk_event <- function(x) as.integer(substr(x, 1, 1))            # "1:DECEASED" -> 1
ENTREZ   <- c(MAOB = 4129, MAOA = 4128)

# TCGA: one row per patient

cat("\n== TCGA ==\n")
tcs <- bk_wide(bk_clin("lgggbm_tcga_pub", "SAMPLE"),  "sampleId")    # Ceccarelli et al. 2016
tcp <- bk_wide(bk_clin("lgggbm_tcga_pub", "PATIENT"), "patientId")
pcl <- bk_wide(bk_clin("lgg_tcga_pan_can_atlas_2018", "PATIENT"), "patientId")   # survival endpoints
pcg <- bk_wide(bk_clin("gbm_tcga_pan_can_atlas_2018", "PATIENT"), "patientId")
pcs <- bk_wide(bk_clin("lgg_tcga_pan_can_atlas_2018", "SAMPLE"),  "sampleId")    # LGG grade
pc_cols <- c("id", "AGE", "SEX", "OS_MONTHS", "OS_STATUS", "PFS_MONTHS", "PFS_STATUS")
pcp <- rbind(pcl[, pc_cols], pcg[, pc_cols])
bk_rsem <- lapply(ENTREZ, function(g) c(
  bk_mol("lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna", "lgg_tcga_pan_can_atlas_2018_all", g),
  bk_mol("gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna", "gbm_tcga_pan_can_atlas_2018_all", g)))

TC <- data.frame(patient = tcs$patient, sample = tcs$id, stringsAsFactors = FALSE)
if (any(substr(TC$sample, 14, 15) != "01") || anyDuplicated(TC$patient))
  stop("lgggbm_tcga_pub: expected one primary-tumour sample per patient")
TC$project <- ifelse(grepl("Glioblastoma", bk_col(tcp, TC$patient, "STUDY")), "GBM", "LGG")

## IDH status as recorded in the TCGA pan-glioma table (Ceccarelli et al. 2016)
TC$idh  <- factor(c(Mutant = "mut", WT = "wt")[bk_col(tcs, TC$sample, "IDH_STATUS")],
                  levels = c("mut", "wt"))
TC$idh3 <- factor(bk_col(tcs, TC$sample, "IDH_CODEL_SUBTYPE"), levels = BK_G3)
TC$idh3[is.na(TC$idh3) & !is.na(TC$idh) & TC$idh == "wt"] <- "IDHwt"
TC$meth_cluster    <- bk_col(tcs, TC$sample, "SUPERVISED_DNA_METHYLATION_CLUSTER")
TC$purity_absolute <- bk_num(bk_col(tcs, TC$sample, "PURITY_ABSOLUTE"))
TC$mgmt            <- bk_col(tcs, TC$sample, "MGMT_PROMOTER_STATUS")

TC$age   <- bk_num(bk_first(bk_col(tcp, TC$patient, "AGE"), bk_col(pcp, TC$patient, "AGE")))
TC$sex   <- tolower(bk_first(bk_col(pcp, TC$patient, "SEX"), bk_col(tcp, TC$patient, "SEX")))
TC$grade <- ifelse(TC$project == "GBM", "G4",
                   bk_first(bk_col(pcs, TC$sample, "GRADE"), bk_col(tcs, TC$sample, "GRADE")))
TC$os_time   <- bk_num(bk_col(pcp, TC$patient, "OS_MONTHS"))
TC$os_event  <- bk_event(bk_col(pcp, TC$patient, "OS_STATUS"))
TC$pfs_time  <- bk_num(bk_col(pcp, TC$patient, "PFS_MONTHS"))
TC$pfs_event <- bk_event(bk_col(pcp, TC$patient, "PFS_STATUS"))

TC$MAOB_rsem <- log2(bk_rsem$MAOB[TC$sample] + 1)
TC$MAOA_rsem <- log2(bk_rsem$MAOA[TC$sample] + 1)

## the rule used so far: IDH status inferred from the DNA-methylation cluster
bk_infer <- function(cl) ifelse(cl %in% c("Codel", "G-CIMP-high", "G-CIMP-low"), "mut",
                         ifelse(cl %in% c("Classic-like", "Mesenchymal-like", "LGm6-GBM"), "wt", NA))
TC$idh_inferred <- bk_infer(TC$meth_cluster)
TC$sex_rna <- NA_character_

bk_meta_file <- list.files(PROJ_DIR, pattern = "^meta_annotated\\.rds$", recursive = TRUE, full.names = TRUE)
if (length(bk_meta_file)) {
  cat("expression, purity and RNA-based sex from", bk_meta_file[1], "\n")
  um <- as.data.frame(readRDS(bk_meta_file[1]), stringsAsFactors = FALSE)
  if (!all(c("barcode", "MAOB_expr") %in% names(um)))
    stop("meta_annotated.rds needs the columns barcode and MAOB_expr; it has: ",
         paste(names(um), collapse = ", "))
  um$barcode <- as.character(um$barcode)
  if (all(nchar(um$barcode) >= 15)) um <- um[substr(um$barcode, 14, 15) == "01", , drop = FALSE]
  um <- um[order(um$barcode), , drop = FALSE]
  um <- um[!duplicated(substr(um$barcode, 1, 12)), , drop = FALSE]
  bk_i <- match(TC$patient, substr(um$barcode, 1, 12))
  bk_u <- function(v) if (v %in% names(um)) um[[v]][bk_i] else rep(NA, length(bk_i))
  TC$MAOB <- as.numeric(bk_u("MAOB_expr")); TC$MAOA <- as.numeric(bk_u("MAOA_expr"))
  TC$purity_cpe <- as.numeric(bk_u("CPE"))
  sx <- tolower(as.character(bk_u("sex_rna")))
  TC$sex_rna <- ifelse(grepl("^m", sx), "male", ifelse(grepl("^f", sx), "female", NA))
  ui <- tolower(as.character(bk_u("IDH")))
  if (any(!is.na(ui))) TC$idh_inferred <- ifelse(ui %in% c("mut", "wt"), ui, NA)
  BK_EXPR <- "VST"
  bk_ok <- !is.na(TC$MAOB) & !is.na(TC$MAOB_rsem)
  cat(sprintf("your MAOB_expr vs cBioPortal log2(RSEM + 1): Spearman rho %.3f in %d patients\n",
              cor(TC$MAOB[bk_ok], TC$MAOB_rsem[bk_ok], method = "spearman"), sum(bk_ok)))
  cat("patients in your table without a row in the Ceccarelli table:",
      sum(!substr(um$barcode, 1, 12) %in% TC$patient), "\n")
} else {
  cat("meta_annotated.rds not found under PROJ_DIR: using cBioPortal RSEM values\n")
  TC$MAOB <- TC$MAOB_rsem; TC$MAOA <- TC$MAOA_rsem; TC$purity_cpe <- NA_real_
  BK_EXPR <- "RSEM"
}
if (any(!is.na(TC$purity_cpe))) { TC$purity <- TC$purity_cpe;      BK_PUR <- "CPE"
} else                          { TC$purity <- TC$purity_absolute; BK_PUR <- "ABSOLUTE" }
TC$sex_use <- bk_first(TC$sex_rna, TC$sex)

## Hotspot calls (IDH1 R132, IDH2 R172) in the PanCancer Atlas (MC3) mutation profiles,
## as a check on the recorded status: a patient sequenced there without such a call
## counts as wild-type. A failure here does not stop the script.
TC$idh_hotspot <- NA_character_
bk_hot_ok <- tryCatch({
  st <- c("lgg_tcga_pan_can_atlas_2018", "gbm_tcga_pan_can_atlas_2018")
  seqd <- unlist(lapply(st, function(s)
    bk_get(sprintf("seq__%s.json", s), sprintf("/sample-lists/%s_sequenced/sample-ids", s), rows = FALSE)))
  hot <- unlist(lapply(st, function(s) lapply(c(3417, 3418), function(g) {        # IDH1, IDH2
    d <- bk_get(sprintf("mut__%s_mutations__%s.json", s, g), sprintf("/molecular-profiles/%s_mutations/mutations", s),
                c(sampleListId = paste0(s, "_all"), entrezGeneId = g, projection = "SUMMARY"), rows = FALSE)
    if (!is.data.frame(d) || !nrow(d)) return(character(0))
    if (!all(c("sampleId", "proteinChange") %in% names(d)))
      stop("mutation rows lack sampleId / proteinChange; columns: ", paste(names(d), collapse = ", "))
    d$sampleId[grepl(if (g == 3417) "^R132" else "^R172", d$proteinChange)]
  })))
  if (!is.character(seqd) || length(seqd) < 800 || length(hot) < 300)
    stop("unexpected size: ", length(seqd), " sequenced samples, ", length(hot), " hotspot calls")
  TC$idh_hotspot <- ifelse(TC$sample %in% seqd, ifelse(TC$sample %in% hot, "mut", "wt"), NA)
  TRUE
}, error = function(e) { cat("IDH hotspot cross-check skipped:", conditionMessage(e), "\n"); FALSE })

TCX <- TC[!is.na(TC$MAOB), , drop = FALSE]
cat(sprintf("patients with expression: %d (LGG %d, GBM %d); IDH status known: %d; purity (%s): %d\n",
            nrow(TCX), sum(TCX$project == "LGG"), sum(TCX$project == "GBM"),
            sum(!is.na(TCX$idh)), BK_PUR, sum(!is.na(TCX$purity))))

# TCGA: inferred label, recorded IDH status and hotspot calls

bk_lab <- function(x) ifelse(is.na(x), "not available", as.character(x))
BK_LABEL <- as.data.frame(table(inferred_from_methylation_cluster = bk_lab(TCX$idh_inferred),
                                recorded_status = bk_lab(TCX$idh)), stringsAsFactors = FALSE)
names(BK_LABEL)[3] <- "patients"
BK_CLUSTER <- as.data.frame(table(methylation_cluster = bk_lab(TCX$meth_cluster),
                                  recorded_status = bk_lab(TCX$idh)), stringsAsFactors = FALSE)
names(BK_CLUSTER)[3] <- "patients"
cat("\nlabel inferred from the methylation cluster (rows) vs recorded IDH status (columns):\n")
print(table(inferred = bk_lab(TCX$idh_inferred), recorded = bk_lab(TCX$idh)))
bk_both <- !is.na(TCX$idh_inferred) & !is.na(TCX$idh)
cat(sprintf("labelled by both: %d, discordant: %d; no inferred label but a recorded status: %d\n",
            sum(bk_both), sum(TCX$idh_inferred[bk_both] != as.character(TCX$idh[bk_both])),
            sum(is.na(TCX$idh_inferred) & !is.na(TCX$idh))))
BK_HOTSPOT <- NULL
if (bk_hot_ok) {
  BK_HOTSPOT <- as.data.frame(table(recorded_status = bk_lab(TCX$idh),
                                    hotspot_call = ifelse(is.na(TCX$idh_hotspot), "not sequenced", TCX$idh_hotspot)),
                              stringsAsFactors = FALSE)
  names(BK_HOTSPOT)[3] <- "patients"
  cat("\nrecorded IDH status (rows) vs IDH1 R132 / IDH2 R172 call in the MC3 mutation profile (columns):\n")
  print(table(recorded = bk_lab(TCX$idh), hotspot_call = ifelse(is.na(TCX$idh_hotspot), "not sequenced", TCX$idh_hotspot)))
  bk_both <- !is.na(TCX$idh) & !is.na(TCX$idh_hotspot)
  cat(sprintf("with both: %d, concordant: %d\n", sum(bk_both),
              sum(as.character(TCX$idh[bk_both]) == TCX$idh_hotspot[bk_both])))
}

# Statistics helpers

BK_STATS <- list(); BK_COX <- list()
bk_row <- function(cohort, analysis, variable, subset = "", group_a = "", group_b = "",
                   n_a = NA, n_b = NA, value_a = NA, value_b = NA,
                   estimate = NA, ci_low = NA, ci_high = NA, auc = NA, p = NA, note = "") {
  BK_STATS[[length(BK_STATS) + 1L]] <<- data.frame(
    cohort, analysis, variable, subset, group_a, group_b, n_a, n_b, value_a, value_b,
    estimate = unname(estimate), ci_low = unname(ci_low), ci_high = unname(ci_high),
    auc = unname(auc), p = unname(p), note, stringsAsFactors = FALSE)
  invisible(NULL)
}
## two groups: medians, Hodges-Lehmann shift a - b with 95% CI, AUC = P(a > b), Wilcoxon P
bk_wilcox <- function(cohort, variable, a, b, subset = "", group_a = "IDH-wt", group_b = "IDH-mut",
                      note = "") {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 3 || length(b) < 3) return(invisible(NULL))
  w <- suppressWarnings(wilcox.test(a, b, conf.int = TRUE, exact = FALSE))
  bk_row(cohort, "Wilcoxon rank-sum; estimate = Hodges-Lehmann shift a - b", variable, subset,
         group_a, group_b, length(a), length(b), median(a), median(b),
         w$estimate, w$conf.int[1], w$conf.int[2],
         unname(w$statistic) / (length(a) * length(b)), w$p.value, note)
}
## linear model: coefficient of IDH-wt (reference IDH-mut)
bk_lmrow <- function(cohort, variable, d, covars, subset) {
  d <- d[stats::complete.cases(d[, c(variable, covars), drop = FALSE]), , drop = FALSE]
  if (min(table(d$idh)) < 3) return(invisible(NULL))
  m <- lm(as.formula(paste(variable, "~", paste(covars, collapse = " + "))), d)
  ci <- confint(m)["idhwt", ]
  bk_row(cohort, "linear model; estimate = IDH-wt minus IDH-mut", variable, subset,
         "IDH-wt", "IDH-mut", sum(d$idh == "wt"), sum(d$idh == "mut"),
         estimate = coef(m)[["idhwt"]], ci_low = ci[1], ci_high = ci[2],
         p = summary(m)$coefficients["idhwt", 4])
}
## Spearman rho with an approximate (Fisher z) 95% CI
bk_spearman <- function(x, y) {
  ok <- stats::complete.cases(x, y); n <- sum(ok)
  if (n < 6) return(c(rho = NA, lo = NA, hi = NA, p = NA, n = n))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  r <- unname(ct$estimate); se <- 1 / sqrt(n - 3)
  c(rho = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se), p = ct$p.value, n = n)
}
## partial Spearman of x and y given z (ranks, residuals of rank regressions)
bk_pspearman <- function(x, y, z) {
  ok <- stats::complete.cases(x, y, z); n <- sum(ok)
  if (n < 8) return(c(rho = NA, lo = NA, hi = NA, p = NA, n = n))
  rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  r <- cor(resid(lm(rx ~ rz)), resid(lm(ry ~ rz))); se <- 1 / sqrt(n - 4)
  tt <- r * sqrt((n - 3) / (1 - r^2))
  c(rho = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se),
    p = 2 * pt(-abs(tt), n - 3), n = n)
}
bk_sprow <- function(cohort, variable, s, subset, analysis = "Spearman correlation", note = "")
  bk_row(cohort, analysis, variable, subset, n_a = s[["n"]], estimate = s[["rho"]],
         ci_low = s[["lo"]], ci_high = s[["hi"]], p = s[["p"]], note = note)

## IDH association in one cohort. d needs: MAOB, MAOA, idh (mut/wt), idh3, grade, age, sex, purity
bk_assoc <- function(cohort, d) {
  for (y in c("MAOB", "MAOA")) {
    if (!y %in% names(d) || all(is.na(d[[y]]))) next
    dd <- d[!is.na(d[[y]]) & !is.na(d$idh), , drop = FALSE]
    bk_wilcox(cohort, y, dd[[y]][dd$idh == "wt"], dd[[y]][dd$idh == "mut"], "all patients")
    bk_lmrow(cohort, y, dd, "idh", "unadjusted")
    usable <- function(v) v %in% names(dd) && sum(!is.na(dd[[v]])) >= 0.7 * nrow(dd) &&
      length(unique(dd[[v]][!is.na(dd[[v]])])) > 1
    if (usable("purity")) {
      bk_lmrow(cohort, y, dd, c("idh", "purity"), "+ purity")
      dh <- dd[which(dd$purity > 0.9), , drop = FALSE]            # tumour-rich samples only
      if (nrow(dh) >= 30 && length(unique(dh$idh)) == 2 && min(table(dh$idh)) >= 5)
        bk_lmrow(cohort, y, dh, c("idh", "purity"), "purity > 0.9 only, + purity")
    }
    full <- Filter(usable, c("purity", "sex", "age", "grade"))
    if (length(full) > 1) bk_lmrow(cohort, y, dd, c("idh", full), paste("+", paste(full, collapse = ", ")))
    for (gr in list(c("G2", "G3"), "G4")) {
      ds <- dd[which(dd$grade %in% gr), , drop = FALSE]
      bk_wilcox(cohort, y, ds[[y]][ds$idh == "wt"], ds[[y]][ds$idh == "mut"],
                paste("grade", paste(sub("G", "", gr), collapse = "/"), "only"))
    }
  }
  ## MAOB by IDH / 1p19q group, pairwise with Holm correction
  dd <- d[!is.na(d$MAOB) & !is.na(d$idh3), , drop = FALSE]
  pr <- list(c(1, 2), c(1, 3), c(2, 3)); k0 <- length(BK_STATS)
  for (p in pr) bk_wilcox(cohort, "MAOB", dd$MAOB[dd$idh3 == BK_G3[p[1]]], dd$MAOB[dd$idh3 == BK_G3[p[2]]],
                          "IDH / 1p19q groups", BK_G3[p[1]], BK_G3[p[2]])
  if (length(BK_STATS) > k0) {
    idx <- (k0 + 1):length(BK_STATS)
    ph <- p.adjust(vapply(BK_STATS[idx], function(r) r$p, numeric(1)), "holm")
    for (j in seq_along(idx)) BK_STATS[[idx[j]]]$note <<- sprintf("Holm-adjusted P %.3g", ph[j])
  }
  ## purity: slope within each group, and whether the IDH gap changes with purity
  dp <- d[stats::complete.cases(d[, c("MAOB", "purity", "idh")]), , drop = FALSE]
  if (nrow(dp) >= 40 && min(table(dp$idh)) >= 10) {
    for (g in BK_G3) {
      ds <- dp[which(dp$idh3 == g), , drop = FALSE]
      if (nrow(ds) < 10) next
      bk_sprow(cohort, "MAOB vs purity", bk_spearman(ds$MAOB, ds$purity), g)
      m <- lm(MAOB ~ purity, ds); ci <- confint(m)["purity", ]
      bk_row(cohort, "linear model; estimate = slope per unit purity", "MAOB vs purity", g,
             n_a = nrow(ds), estimate = coef(m)[["purity"]], ci_low = ci[1], ci_high = ci[2],
             p = summary(m)$coefficients["purity", 4])
    }
    m <- lm(MAOB ~ idh * purity, dp); b <- coef(m); V <- vcov(m); ci <- confint(m)["idhwt:purity", ]
    bk_row(cohort, "linear model MAOB ~ IDH x purity; estimate = slope(IDH-wt) - slope(IDH-mut)",
           "MAOB vs purity", "interaction", "IDH-wt", "IDH-mut", sum(dp$idh == "wt"), sum(dp$idh == "mut"),
           estimate = b[["idhwt:purity"]], ci_low = ci[1], ci_high = ci[2],
           p = summary(m)$coefficients["idhwt:purity", 4])
    for (pu in c(0.5, 1)) {
      est <- b[["idhwt"]] + pu * b[["idhwt:purity"]]
      se  <- sqrt(V["idhwt", "idhwt"] + pu^2 * V["idhwt:purity", "idhwt:purity"] + 2 * pu * V["idhwt", "idhwt:purity"])
      bk_row(cohort, "linear model MAOB ~ IDH x purity; estimate = fitted IDH-wt minus IDH-mut", "MAOB",
             sprintf("at purity %.1f", pu), "IDH-wt", "IDH-mut", sum(dp$idh == "wt"), sum(dp$idh == "mut"),
             estimate = est, ci_low = est - qt(0.975, m$df.residual) * se, ci_high = est + qt(0.975, m$df.residual) * se,
             p = 2 * pt(-abs(est / se), m$df.residual))
    }
  }
  invisible(NULL)
}

## one Cox model: HR per 1 SD of y. forced covariates always enter; the others while EPV holds.
bk_cox1 <- function(cohort, model, d, covars = character(), forced = character(), strata_var = NULL,
                    y = "MAOB", endpoint = "OS") {
  tv <- if (endpoint == "OS") "os_time" else "pfs_time"
  ev <- if (endpoint == "OS") "os_event" else "pfs_event"
  if (!all(c(tv, ev, y) %in% names(d))) return(invisible(NULL))
  d <- d[!is.na(d[[tv]]) & d[[tv]] > 0 & !is.na(d[[ev]]) & !is.na(d[[y]]), , drop = FALSE]
  if (!is.null(strata_var)) d <- d[!is.na(d[[strata_var]]), , drop = FALSE]
  used <- character(); npar <- 1
  for (v in c(forced, covars)) {
    if (!v %in% names(d)) next
    ok <- !is.na(d[[v]])
    if (!v %in% forced && sum(ok) < 0.8 * nrow(d)) next     # known in under 80%: leave it out
    k <- if (is.numeric(d[[v]])) 1 else length(unique(d[[v]][ok])) - 1
    if (k < 1) next
    if (v %in% forced || sum(d[[ev]][ok]) / (npar + k) >= EPV) {
      used <- c(used, v); npar <- npar + k; d <- d[ok, , drop = FALSE]
    }
  }
  if (nrow(d) < 10 || sum(d[[ev]]) < EPV) return(invisible(NULL))
  d$z <- as.numeric(scale(d[[y]]))
  for (v in used) if (!is.numeric(d[[v]])) d[[v]] <- factor(d[[v]])
  rhs <- c("z", used, if (!is.null(strata_var)) sprintf("strata(%s)", strata_var))
  m <- coxph(as.formula(sprintf("Surv(%s, %s) ~ %s", tv, ev, paste(rhs, collapse = " + "))), data = d)
  s <- summary(m)
  ph <- tryCatch(cox.zph(m)$table["z", "p"], error = function(e) NA_real_)
  BK_COX[[length(BK_COX) + 1L]] <<- data.frame(
    cohort, endpoint, gene = y, model,
    adjusted_for = paste(c(used, if (!is.null(strata_var)) paste0("strata:", strata_var)), collapse = ", "),
    n = s$n, events = s$nevent, hr_per_sd = s$conf.int["z", 1], ci_low = s$conf.int["z", 3],
    ci_high = s$conf.int["z", 4], p = s$coefficients["z", 5], ph_test_p = ph, stringsAsFactors = FALSE)
  invisible(NULL)
}
bk_cox_set <- function(cohort, d, y = "MAOB", endpoint = "OS") {
  di <- d[!is.na(d$idh3), , drop = FALSE]        # same patients in every "All patients" model
  bk_cox1(cohort, "All patients, unadjusted", di, y = y, endpoint = endpoint)
  bk_cox1(cohort, "All patients, + IDH/1p19q", di, forced = "idh3", y = y, endpoint = endpoint)
  bk_cox1(cohort, "All patients, + IDH/1p19q + covariates", di, BK_ADJ, forced = "idh3", y = y, endpoint = endpoint)
  bk_cox1(cohort, "All patients, stratified by IDH/1p19q + covariates", di, BK_ADJ, strata_var = "idh3",
          y = y, endpoint = endpoint)
  for (g in BK_G3) {
    ds <- d[which(d$idh3 == g), , drop = FALSE]
    bk_cox1(cohort, paste0(g, ", unadjusted"), ds, y = y, endpoint = endpoint)
    bk_cox1(cohort, paste0(g, ", + covariates"), ds, BK_ADJ, y = y, endpoint = endpoint)
  }
  dm <- d[which(d$idh == "mut"), , drop = FALSE]
  bk_cox1(cohort, "IDHmut (all), unadjusted", dm, y = y, endpoint = endpoint)
  bk_cox1(cohort, "IDHmut (all), + covariates", dm, c("idh3", BK_ADJ), y = y, endpoint = endpoint)
  invisible(NULL)
}

# TCGA: IDH status and MAOB and tumour purity

bk_assoc("TCGA", TCX)

## the purity-adjusted model once more with the inferred label, for comparison
bk_d <- TCX[!is.na(TCX$idh_inferred) & !is.na(TCX$purity), , drop = FALSE]
if (min(table(bk_d$idh_inferred)) >= 3) {
  bk_d$idh_inf <- factor(bk_d$idh_inferred, levels = c("mut", "wt"))
  bk_m <- lm(MAOB ~ idh_inf + purity, bk_d); bk_ci <- confint(bk_m)["idh_infwt", ]
  bk_row("TCGA", "linear model; estimate = IDH-wt minus IDH-mut", "MAOB",
         "inferred (methylation-cluster) label, + purity", "IDH-wt", "IDH-mut",
         sum(bk_d$idh_inf == "wt"), sum(bk_d$idh_inf == "mut"), estimate = coef(bk_m)[["idh_infwt"]],
         ci_low = bk_ci[1], ci_high = bk_ci[2], p = summary(bk_m)$coefficients["idh_infwt", 4])
}
for (cl in sort(unique(TCX$meth_cluster[!is.na(TCX$meth_cluster)]))) {
  v <- TCX$MAOB[which(TCX$meth_cluster == cl)]
  bk_row("TCGA", "median", "MAOB", paste("methylation cluster", cl), n_a = length(v), value_a = median(v))
}
## sensitivity: IDH status from the hotspot call alone
if (bk_hot_ok) {
  bk_d <- TCX[!is.na(TCX$idh_hotspot), , drop = FALSE]
  bk_d$idh <- factor(bk_d$idh_hotspot, levels = c("mut", "wt"))
  bk_wilcox("TCGA", "MAOB", bk_d$MAOB[bk_d$idh == "wt"], bk_d$MAOB[bk_d$idh == "mut"], "hotspot call only")
  bk_lmrow("TCGA", "MAOB", bk_d, c("idh", "purity"), "hotspot call only, + purity")
}

# TCGA: promoter methylation within sex

##  MAOB is X-linked: a female sample carries an inactive X, so its promoter
##  beta is offset upwards whatever the tumour does. Every correlation is
##  therefore computed within sex, with and without adjustment for purity.

bk_meth_file  <- list.files(PROJ_DIR, pattern = "^TCGA_meth_subset\\.rds$", recursive = TRUE, full.names = TRUE)
bk_probe_file <- list.files(PROJ_DIR, pattern = "^meth_probes\\.rds$", recursive = TRUE, full.names = TRUE)
BK_HAS_METH <- length(bk_meth_file) > 0 && length(bk_probe_file) > 0
BK_METH <- NULL
if (BK_HAS_METH) {
  cat("\n== TCGA promoter methylation ==\n")
  bk_beta <- readRDS(bk_meth_file[1]); bk_P <- readRDS(bk_probe_file[1])
  bk_pick <- function(a, b) intersect(as.character(if (!is.null(bk_P[[a]])) bk_P[[a]] else bk_P[[b]]),
                                      rownames(bk_beta))
  bk_prB <- bk_pick("mb_prom_ok", "mb_prom"); bk_prA <- bk_pick("ma_prom_ok", "ma_prom")
  if (length(bk_prB) < 2) stop("fewer than 2 MAOB promoter probes found in TCGA_meth_subset.rds")
  bk_cn <- colnames(bk_beta); bk_keep <- !is.na(bk_cn) & substr(bk_cn, 14, 15) == "01"
  bk_pat <- substr(bk_cn[bk_keep], 1, 12)
  bk_agg <- function(pr) {
    if (!length(pr)) return(setNames(numeric(0), character(0)))
    tapply(colMeans(bk_beta[pr, bk_keep, drop = FALSE], na.rm = TRUE), bk_pat, mean, na.rm = TRUE)
  }
  bk_mB <- bk_agg(bk_prB); bk_mA <- bk_agg(bk_prA)
  TC$meth_MAOB <- as.numeric(bk_mB[TC$patient]); TC$meth_MAOA <- as.numeric(bk_mA[TC$patient])
  TCX <- TC[!is.na(TC$MAOB), , drop = FALSE]
  cat(sprintf("MAOB promoter probes: %d (%s); MAOA: %d; primary-tumour arrays: %d; patients with beta and expression: %d\n",
              length(bk_prB), paste(bk_prB, collapse = " "), length(bk_prA), sum(bk_keep),
              sum(!is.na(TCX$meth_MAOB))))
  if (any(!is.na(TCX$sex_rna) & !is.na(TCX$sex)))
    cat("RNA-based sex differs from the clinical record in", sum(TCX$sex_rna != TCX$sex, na.rm = TRUE), "patients\n")

  bk_ms <- list()
  for (gene in c("MAOB", "MAOA")) for (ih in c("wt", "mut")) for (sx in c("male", "female", "both")) {
    ds <- TCX[which(TCX$idh == ih & (sx == "both" | TCX$sex_use == sx)), , drop = FALSE]
    bcol <- paste0("meth_", gene)
    ds <- ds[!is.na(ds[[bcol]]) & !is.na(ds[[gene]]), , drop = FALSE]
    if (nrow(ds) < 8) next
    s0 <- bk_spearman(ds[[bcol]], ds[[gene]]); s1 <- bk_pspearman(ds[[bcol]], ds[[gene]], ds$purity)
    s2 <- bk_spearman(ds[[bcol]], ds$purity)
    bk_ms[[length(bk_ms) + 1L]] <- data.frame(
      gene, idh = ih, sex = sx, n = nrow(ds), median_beta = median(ds[[bcol]]),
      rho_beta_expr = s0[["rho"]], rho_lo = s0[["lo"]], rho_hi = s0[["hi"]], p = s0[["p"]],
      n_purity = s1[["n"]], partial_rho_given_purity = s1[["rho"]], partial_lo = s1[["lo"]],
      partial_hi = s1[["hi"]], partial_p = s1[["p"]],
      rho_beta_purity = s2[["rho"]], rho_beta_purity_p = s2[["p"]], stringsAsFactors = FALSE)
    lab <- sprintf("IDH-%s, %s", ih, if (sx == "both") "both sexes (not for interpretation)" else sx)
    bk_sprow("TCGA", paste(gene, "promoter beta vs expression"), s0, lab)
    bk_sprow("TCGA", paste(gene, "promoter beta vs expression"), s1, lab,
             "partial Spearman correlation given purity")
    bk_sprow("TCGA", paste(gene, "promoter beta vs purity"), s2, lab)
  }
  BK_METH <- do.call(rbind, bk_ms)
  ## size of the sex offset, and IDH difference within sex
  for (ih in c("wt", "mut")) {
    ds <- TCX[which(TCX$idh == ih), , drop = FALSE]
    bk_wilcox("TCGA", "MAOB promoter beta", ds$meth_MAOB[which(ds$sex_use == "female")],
              ds$meth_MAOB[which(ds$sex_use == "male")], paste0("IDH-", ih), "female", "male")
  }
  for (sx in c("male", "female")) {
    ds <- TCX[which(TCX$sex_use == sx), , drop = FALSE]
    bk_wilcox("TCGA", "MAOB promoter beta", ds$meth_MAOB[which(ds$idh == "wt")],
              ds$meth_MAOB[which(ds$idh == "mut")], sx)
    for (cl in sort(unique(ds$meth_cluster[!is.na(ds$meth_cluster) & !is.na(ds$meth_MAOB)]))) {
      v <- ds$meth_MAOB[which(ds$meth_cluster == cl)]; v <- v[!is.na(v)]
      bk_row("TCGA", "median", "MAOB promoter beta", paste0(sx, ", methylation cluster ", cl),
             n_a = length(v), value_a = median(v))
    }
  }
  cat("\npromoter beta vs expression (Spearman), raw and given purity:\n")
  print(format(BK_METH[, c("gene", "idh", "sex", "n", "median_beta", "rho_beta_expr", "p",
                           "partial_rho_given_purity", "partial_p", "rho_beta_purity")], digits = 3),
        row.names = FALSE)
} else {
  cat("\nTCGA_meth_subset.rds / meth_probes.rds not found under PROJ_DIR: section 6 skipped\n")
}

# GLASS: replication outside TCGA

cat("\n== GLASS ==\n")
gls <- bk_wide(bk_clin("difg_glass", "SAMPLE"),  "sampleId")
glp <- bk_wide(bk_clin("difg_glass", "PATIENT"), "patientId")
bk_tpm <- lapply(ENTREZ, function(g) bk_mol("difg_glass_rna_seq_mrna", "difg_glass_all", g))
GL <- data.frame(patient = gls$patient, sample = gls$id, stringsAsFactors = FALSE)
GL$sample_type <- bk_col(gls, GL$sample, "SAMPLE_TYPE")
GL$source      <- bk_col(glp, GL$patient, "CASE_PROJECT")            # "GLSS" or "TCGA"
GL$idh3 <- factor(c(IDHwt = "IDHwt", `IDHmut-noncodel` = "IDHmut-non-codel", `IDHmut-codel` = "IDHmut-codel")[
  bk_col(gls, GL$sample, "IDH_CODEL_STATUS")], levels = BK_G3)
GL$idh  <- factor(ifelse(is.na(GL$idh3), NA, ifelse(GL$idh3 == "IDHwt", "wt", "mut")), levels = c("mut", "wt"))
GL$grade  <- unname(c(II = "G2", III = "G3", IV = "G4")[bk_col(gls, GL$sample, "TUMOR_GRADE")])
GL$purity <- bk_num(bk_col(gls, GL$sample, "PURITY"))
GL$age <- bk_num(bk_col(glp, GL$patient, "AGE")); GL$sex <- tolower(bk_col(glp, GL$patient, "SEX"))
GL$os_time  <- bk_num(bk_col(glp, GL$patient, "OS_MONTHS"))
GL$os_event <- bk_event(bk_col(glp, GL$patient, "OS_STATUS"))
GL$MAOB <- log2(bk_tpm$MAOB[GL$sample] + 1); GL$MAOA <- log2(bk_tpm$MAOA[GL$sample] + 1)
GLX <- GL[which(!is.na(GL$MAOB) & GL$source == "GLSS" & GL$sample_type == "Tumor Primary" & !is.na(GL$idh)), ]
GLX <- GLX[!duplicated(GLX$patient), , drop = FALSE]
cat(sprintf("primary tumours with RNA-seq, not TCGA cases: %d patients (IDH-wt %d, IDH-mut %d)\n",
            nrow(GLX), sum(GLX$idh == "wt"), sum(GLX$idh == "mut")))
bk_assoc("GLASS", GLX)

# CPTAC glioblastoma: protein, and methylation by sex

cat("\n== CPTAC GBM ==\n")
cps <- bk_wide(bk_clin("gbm_cptac_2021", "SAMPLE"),  "sampleId")
cpp <- bk_wide(bk_clin("gbm_cptac_2021", "PATIENT"), "patientId")
CP <- data.frame(patient = cps$patient, sample = cps$id, stringsAsFactors = FALSE)
CP$sex <- tolower(bk_col(cpp, CP$patient, "SEX")); CP$age <- bk_num(bk_col(cpp, CP$patient, "AGE"))
bk_cp <- function(profile, g) bk_mol(profile, "gbm_cptac_2021_all", g)[CP$sample]
CP$MAOB <- log2(bk_cp("gbm_cptac_2021_mrna", 4129) + 1)                     # FPKM-UQ
CP$MAOA <- log2(bk_cp("gbm_cptac_2021_mrna", 4128) + 1)
CP$MAOB_protein <- bk_cp("gbm_cptac_2021_protein_quantification", 4129)     # log2 abundance ratio
CP$MAOA_protein <- bk_cp("gbm_cptac_2021_protein_quantification", 4128)
CP$MAOB_meth    <- bk_cp("gbm_cptac_2021_methylation_epic", 4129)           # gene-level beta (EPIC)
CP$MAOA_meth    <- bk_cp("gbm_cptac_2021_methylation_epic", 4128)
## IDH1/IDH2 mutations in the cBioPortal mutation profile gbm_cptac_2021_mutations,
## IDH1 R132H in six tumours, IDH1 R222C in one (not a canonical
## hotspot: left out of both groups), no IDH2 mutation.
cp_calls <- jsonlite::fromJSON(file.path(PROJ_DIR,"data","CPTAC","IDH1.json"))
cp_idh2 <- jsonlite::fromJSON(file.path(PROJ_DIR,"data","CPTAC","IDH2.json"))
BK_CPTAC_R132 <- cp_calls$sampleId[cp_calls$proteinChange=="R132H"]
BK_CPTAC_OTHER_IDH <- cp_calls$sampleId[cp_calls$proteinChange=="R222C"]
stopifnot(length(cp_idh2)==0L,nrow(cp_calls)==7L,length(BK_CPTAC_R132)==6L,length(BK_CPTAC_OTHER_IDH)==1L)
if (!all(c(BK_CPTAC_R132, BK_CPTAC_OTHER_IDH) %in% CP$sample)) stop("CPTAC sample IDs changed: check the IDH1 list")
CP$idh <- factor(ifelse(CP$sample %in% BK_CPTAC_R132, "mut", ifelse(CP$sample %in% BK_CPTAC_OTHER_IDH, NA, "wt")),
                 levels = c("mut", "wt"))
CP$idh3 <- factor(ifelse(is.na(CP$idh), NA, ifelse(CP$idh == "wt", "IDHwt", "IDHmut-non-codel")), levels = BK_G3)
cat(sprintf("tumours: %d (IDH-wt %d, IDH1 R132H %d); with methylation: %d\n", nrow(CP),
            sum(CP$idh == "wt", na.rm = TRUE), sum(CP$idh == "mut", na.rm = TRUE), sum(!is.na(CP$MAOB_meth))))
bk_cw <- which(CP$idh == "wt"); bk_cm <- which(CP$idh == "mut")
for (v in c("MAOB", "MAOB_protein", "MAOB_meth", "MAOA", "MAOA_protein", "MAOA_meth"))
  bk_wilcox("CPTAC", sub("^(MAO[AB])$", "\\1 mRNA", v), CP[[v]][bk_cw], CP[[v]][bk_cm], "all tumours")
for (sx in c("male", "female"))
  bk_wilcox("CPTAC", "MAOB_meth", CP$MAOB_meth[intersect(bk_cw, which(CP$sex == sx))],
            CP$MAOB_meth[intersect(bk_cm, which(CP$sex == sx))], sx)
bk_sprow("CPTAC", "MAOB mRNA vs protein", bk_spearman(CP$MAOB, CP$MAOB_protein), "all tumours")
bk_sprow("CPTAC", "MAOA mRNA vs protein", bk_spearman(CP$MAOA, CP$MAOA_protein), "all tumours")
bk_wilcox("CPTAC", "MAOB_meth", CP$MAOB_meth[intersect(bk_cw, which(CP$sex == "female"))],
          CP$MAOB_meth[intersect(bk_cw, which(CP$sex == "male"))], "IDH-wt", "female", "male")
for (sx in c("male", "female", "both")) {
  i <- if (sx == "both") bk_cw else intersect(bk_cw, which(CP$sex == sx))
  lab <- paste0("IDH-wt, ", if (sx == "both") "both sexes (not for interpretation)" else sx)
  bk_sprow("CPTAC", "MAOB gene-level beta vs mRNA",    bk_spearman(CP$MAOB_meth[i], CP$MAOB[i]), lab)
  bk_sprow("CPTAC", "MAOB gene-level beta vs protein", bk_spearman(CP$MAOB_meth[i], CP$MAOB_protein[i]), lab)
}

bk_cox_set("TCGA", TCX)
bk_cox_set("TCGA", TCX, endpoint = "PFS")
bk_cox_set("TCGA", TCX, y = "MAOA")                       # neighbouring gene as a control
bk_d <- TCX[which(TCX$idh3 == "IDHwt" & TCX$grade == "G4"), , drop = FALSE]
bk_cox1("TCGA", "IDHwt grade 4, + MGMT promoter status + covariates", bk_d, c("age", "sex"), forced = "mgmt")
bk_cox_set("GLASS", GLX)
BK_STATS <- do.call(rbind, BK_STATS); BK_COX <- do.call(rbind, BK_COX)
write.csv(BK_LABEL, file.path(BK_OUT, "bulk_idh_label_check.csv"), row.names = FALSE)
write.csv(BK_CLUSTER, file.path(BK_OUT, "bulk_idh_cluster_check.csv"), row.names = FALSE)
if (!is.null(BK_HOTSPOT)) write.csv(BK_HOTSPOT, file.path(BK_OUT, "bulk_idh_hotspot_check.csv"), row.names = FALSE)
write.csv(BK_STATS, file.path(BK_OUT, "bulk_idh_stats.csv"), row.names = FALSE)
write.csv(BK_COX,   file.path(BK_OUT, "bulk_idh_cox.csv"), row.names = FALSE)
if (!is.null(BK_METH)) write.csv(BK_METH, file.path(BK_OUT, "bulk_idh_methylation_by_sex.csv"), row.names = FALSE)
write.csv(TCX, file.path(BK_OUT, "bulk_idh_patients_TCGA.csv"), row.names = FALSE)
write.csv(GLX, file.path(BK_OUT, "bulk_idh_patients_GLASS.csv"), row.names = FALSE)
write.csv(CP,  file.path(BK_OUT, "bulk_idh_patients_CPTAC.csv"), row.names = FALSE)
## objects read by paper_figures.R
saveRDS(list(TCX = TCX, GLX = GLX, CP = CP, STATS = BK_STATS, COX = BK_COX, METH = BK_METH,
             HOTSPOT = BK_HOTSPOT, LABEL = BK_LABEL, EPV = EPV, PUR = BK_PUR, EXPR = BK_EXPR, G3 = BK_G3),
        file.path(BK_OUT, "figdata_bulk_idh.rds"))
