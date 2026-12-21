# Rscript verification/prepare_state_sets.R PACKAGE_ROOT CACHE_DIR NEW_INPUT_DIR
# Build the archived gene sets from the released CRAN source tables and Cell
# supplement. A matching cache can be used offline. NEW_INPUT_DIR may contain GEO
# expression matrices. Its gene sets must not already exist.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
root <- normalizePath(args[1],mustWork=TRUE)
cache <- args[2]
dest <- args[3]
for (p in c(cache,file.path(dest,"ref"),file.path(dest,"data"))) dir.create(p,recursive=TRUE,showWarnings=FALSE)
nf <- file.path(dest,"ref","neftel_modules.csv")
ms <- file.path(dest,"data","msigdb_sets.rds")
if(file.exists(nf) || file.exists(ms)) stop("Use a fresh destination for the two gene-set files.")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
options(timeout=240)
sources <- data.table(
 source=c("msigdbr 7.5.1","Neftel et al. Table S2"),
 url=c("https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz",
       "https://ars.els-cdn.com/content/image/1-s2.0-S0092867419306877-mmc2.xlsx"),
 md5=c("3c4b7f8546f159363d4f95c9d170f09b","0727eb624b65125d0d9a73097ef483ac"),
 sha256=c("dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca",
          "208e73ab3d22c494caf85c867d69dc6be38df3fc62ab1f043d7fcc5441066277"))
src <- file.path(cache,basename(sources$url))
for(i in seq_along(src)) {
  if (!file.exists(src[i])) {
    if (nzchar(Sys.which("curl"))) {
      status <- system2("curl",c("-fsSL","--max-time","240","-o",shQuote(src[i]),shQuote(sources$url[i])))
      if(status!=0L)stop("Download failed. Copy the published file to ",src[i]," and try again.")
    } else download.file(sources$url[i],src[i],mode="wb")
  }
  if (unname(tools::md5sum(src[i]))!=sources$md5[i]) stop("Source checksum mismatch for ",src[i])
  if(nzchar(Sys.which("sha256sum"))) {
    digest <- substr(system2("sha256sum",shQuote(src[i]),stdout=TRUE),1,64)
    stopifnot(identical(digest,sources$sha256[i]))
  }
}
# The .rda file is data only. No package code is installed or sourced here.
folder <- tempfile("gene-sets-")
dir.create(folder)
tab <- "msigdbr/R/sysdata.rda"
untar(src[1],files=tab,exdir=folder)
db <- new.env(parent=emptyenv())
load(file.path(folder,tab),envir=db)
unlink(folder,recursive=TRUE)
setDT(db$msigdbr_genesets)
setDT(db$msigdbr_geneset_genes)
setDT(db$msigdbr_genes)
idx <- db$msigdbr_genesets[gs_cat=="H" | (gs_cat=="C2" & gs_subcat=="CGP" &
         grepl("^(LEIN_.*_MARKERS$|VERHAAK_GLIOBLASTOMA_|ZHONG_)",gs_name)),.(gs_name,gs_id)]
members <- merge(merge(idx,db$msigdbr_geneset_genes,by="gs_id"),db$msigdbr_genes,by="gene_id")
invisible(Sys.setlocale("LC_COLLATE","C"))
sets <- lapply(split(members$human_gene_symbol,members$gs_name),function(gs) sort(unique(gs)))
# Keep all 67 archived vectors. Only the 50 Hallmarks, 4 Verhaak and 3 Lein
# sets listed in scrna_maob_states.R enter the analysis.
used <- grepl("^(HALLMARK_|VERHAAK_GLIOBLASTOMA_|LEIN_(ASTROCYTE|NEURON|OLIGODENDROCYTE)_MARKERS$)",names(sets))
stopifnot(length(sets)==67L,sum(lengths(sets))==9179L,sum(used)==57L)
x <- readxl::read_excel(src[2],sheet="Table S2",skip=4)
modules <- rbindlist(lapply(names(x),function(m) data.table(module=m,gene=x[[m]][!is.na(x[[m]])])))
stopifnot(nrow(modules)==363L,uniqueN(modules$module)==8L)
# Compute memberships without requiring separate reference objects.
attr(sets,'source') <- 'msigdbr 7.5.1 (MSigDB H), Homo sapiens; Hallmark + selected C2 CGP'
saveRDS(sets,ms)
fwrite(modules,nf)
fwrite(sources,file.path(dest,'state_sets_sources.csv'))
cat('Reconstructed',length(sets),'sets and',nrow(modules),'module memberships.\n')
