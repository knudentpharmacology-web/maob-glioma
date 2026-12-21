## Run from the extracted package root with R and jsonlite.
## Rscript verification/verify_denominators.R . ../denominator_checks.csv
## Only aggregate results are written. Source observations are matched by ID.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1], mustWork = TRUE)
path <- function(...) file.path(root, ...)
tcga <- function(f) path("inputs", "data", "TCGA", f)
clinical <- jsonlite::fromJSON(path("inputs", "data", "cbioportal", "clin__lgggbm_tcga_pub__SAMPLE.json"))
meta <- readRDS(tcga("meta_annotated.rds"))
beta <- readRDS(tcga("TCGA_meth_subset.rds"))
probe <- read.csv(tcga("MAOB_promoter_probes.csv"))
p <- probe$probe[probe$used]
stopifnot(length(p) == 7L, "cg09357232" %in% p, all(p %in% rownames(beta)))
## TCGA primary tumour sample IDs include the patient ID and sample type 01.
sample_id <- function(x) substr(x, 1L, 15L)
meta <- meta[order(meta$barcode), ]
rna <- sample_id(meta$barcode)
meth <- sample_id(colnames(beta))
study <- unique(clinical$sampleId)
stopifnot(all(endsWith(c(rna, meth, study), "-01")), !anyDuplicated(meth))
ids <- Reduce(intersect, list(study, rna, meth))
expr <- meta$MAOB_expr[match(ids, rna)]
b <- beta[p, match(ids, meth), drop = FALSE]
m <- colMeans(b, na.rm = TRUE)
stopifnot(length(ids) == 594L, all(is.finite(m)), all(is.finite(expr)))
idh <- subset(clinical, clinicalAttributeId == "IDH_STATUS")
stopifnot(!anyDuplicated(idh$sampleId), all(idh$value %in% c("WT", "Mutant")))
status <- unname(c(WT = "wt", Mutant = "mut")[idh$value[match(ids, idh$sampleId)]])
patients <- read.csv(path("inputs", "recalc", "bulk_idh_patients_TCGA.csv"))
paired <- patients[complete.cases(patients[, c("meth_MAOB", "MAOB")]), ]
stopifnot(!anyDuplicated(paired$sample), setequal(ids, paired$sample))
d <- paired[match(ids, paired$sample), ]
stopifnot(identical(status, d$idh), max(abs(d$meth_MAOB - m)) < 1e-12,
          max(abs(d$MAOB - expr)) < 1e-12)
known <- !is.na(status)
covered <- !is.na(b["cg09357232", ])
all_probes <- colSums(!is.na(b)) == length(p)
stopifnot(all(covered == all_probes), all(colSums(is.na(b)) <= 1L))
subclass <- !is.na(d$idh3)
adjusted <- complete.cases(d[, c("idh3", "sex_use", "purity", "grade")])
counts <- c(paired = length(ids), IDH_recorded = sum(known), seven_probes = sum(all_probes),
            IDH_recorded_and_seven_probes = sum(known & covered),
            missing_IDH_only = sum(!known & covered), missing_cg09357232_only = sum(known & !covered),
            missing_both = sum(!known & !covered), molecular_subclass = sum(subclass),
            subclass_missing_grade = sum(subclass & is.na(d$grade)),
            subclass_missing_purity = sum(subclass & is.na(d$purity)),
            adjusted_analysis = sum(adjusted), adjusted_missing_cg09357232 = sum(adjusted & !covered))
stopifnot(all(counts == c(594L, 588L, 588L, 582L, 6L, 6L, 0L, 587L, 1L, 4L, 582L, 6L)))
## Reconstruct the two adult per-tumour medians from integer counts and verify Fig. 4A.
cells <- read.csv(path("verification", "smartseq", "smartseq_all_cells.csv"))
cells <- subset(cells, gene == "MAOB")
panel <- read.csv(path("source_data", "csv", "Figure4A.csv"))
stopifnot(!anyDuplicated(cells$tumour), !anyDuplicated(panel$tumour),
          setequal(cells$tumour, panel$tumour))
panel <- panel[match(cells$tumour, panel$tumour), ]
pct <- 100 * cells$positive_cells / cells$cells
stopifnot(identical(panel$group, cells$group), max(abs(pct - panel$pct_MAOB_positive)) < 1e-12)
wt <- cells$group == "IDHwt"
stopifnot(sum(wt) == 20L, sum(!wt) == 16L)
out <- rbind(data.frame(study = "TCGA", measure = names(counts), n = unname(counts), median_pct = NA_real_),
             data.frame(study = "Smart-seq2", measure = c("adult_IDHwt", "adult_IDHmut"),
                        n = c(sum(wt), sum(!wt)), median_pct = c(median(pct[wt]), median(pct[!wt]))))
print(out, digits = 13, row.names = FALSE)
write.csv(out, args[2], row.names = FALSE, na = "")
