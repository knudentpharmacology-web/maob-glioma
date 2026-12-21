if (!exists("PROJ_DIR")) PROJ_DIR <- file.path(getwd(),"inputs")
OUT <- file.path(PROJ_DIR, "recalc")
TCX <- readRDS(file.path(OUT, "figdata_bulk_idh.rds"))$TCX

ms_pspearman <- function(x, y, Z) {
  ok <- stats::complete.cases(x, y, Z); n <- sum(ok)
  rx <- rank(x[ok]); ry <- rank(y[ok])
  Zc <- Z[ok, , drop = FALSE]
  X <- do.call(cbind, lapply(Zc, function(v) {
    if (is.numeric(v)) return(rank(v))
    v <- droplevels(factor(v))
    if (nlevels(v) < 2) return(NULL)
    stats::model.matrix(~ v)[, -1, drop = FALSE]
  }))
  k <- if (is.null(X)) 0L else ncol(X)
  if (n - 3 - k < 3) return(c(rho = NA, lo = NA, hi = NA, p = NA, n = n, k = k))
  r <- if (k) cor(resid(lm(rx ~ X)), resid(lm(ry ~ X))) else cor(rx, ry)
  df <- n - 2 - k; tt <- r * sqrt(df / (1 - r^2)); se <- 1 / sqrt(n - 3 - k)
  c(rho = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se),
    p = 2 * pt(-abs(tt), df), n = n, k = k)
}

SUB <- c("IDHwt", "IDHmut-non-codel", "IDHmut-codel")
d0 <- TCX[!is.na(TCX$MAOB) & !is.na(TCX$meth_MAOB) & !is.na(TCX$idh3) & TCX$sex_use %in% c("male", "female"), ]
cat("patients with expression, promoter beta, subtype and sex:", nrow(d0),
    "| of these with purity and grade:", sum(!is.na(d0$purity) & !is.na(d0$grade)), "\n")
cat("subtype labels in TCX:", paste(sort(unique(as.character(d0$idh3))), collapse = ", "), "\n")
stopifnot(all(as.character(d0$idh3) %in% SUB))

rows <- list()
for (st in SUB) for (sx in c("male", "female")) {
  d <- d0[as.character(d0$idh3) == st & d0$sex_use == sx & !is.na(d0$purity) & !is.na(d0$grade), ]
  a <- ms_pspearman(d$meth_MAOB, d$MAOB, d[, "purity", drop = FALSE])
  b <- ms_pspearman(d$meth_MAOB, d$MAOB, d[, c("purity", "grade"), drop = FALSE])
  r0 <- suppressWarnings(cor.test(d$meth_MAOB, d$MAOB, method = "spearman", exact = FALSE))
  rows[[length(rows) + 1]] <- data.frame(
    subtype = st, sex = sx, n = nrow(d), grades = paste(sort(unique(d$grade)), collapse = "/"),
    median_beta = median(d$meth_MAOB), rho = unname(r0$estimate), p = r0$p.value,
    rho_purity = a[["rho"]], p_purity = a[["p"]],
    rho_adj = b[["rho"]], lo_adj = b[["lo"]], hi_adj = b[["hi"]], p_adj = b[["p"]], k_adj = b[["k"]],
    stringsAsFactors = FALSE)
}
METH_SUB <- do.call(rbind, rows)
METH_SUB$p_adj_holm <- p.adjust(METH_SUB$p_adj, "holm")
cat("\nMAOB promoter beta vs MAOB expression, within subtype and sex (TCGA):\n")
print(format(METH_SUB[, c("subtype", "sex", "n", "grades", "rho", "rho_purity", "rho_adj", "lo_adj", "hi_adj",
                          "p_adj", "p_adj_holm")], digits = 3), row.names = FALSE)
cat("total n:", sum(METH_SUB$n), "\n")

saveRDS(list(METH_SUB = METH_SUB), file.path(OUT, "figdata_meth_subtype.rds"))
write.csv(METH_SUB, file.path(OUT, "meth_subtype_sex.csv"), row.names = FALSE)
cat("written: recalc/figdata_meth_subtype.rds, recalc/meth_subtype_sex.csv\n")
