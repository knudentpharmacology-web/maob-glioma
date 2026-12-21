# Rscript verification/bulk/build_tcga.R . work/gdc [all|annotations|meth|rna] [manifest_dir]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 2:4)
root <- normalizePath(args[1], mustWork=TRUE)
gdc <- normalizePath(args[2], mustWork=TRUE)
part <- if (length(args) >= 3) args[3] else "all"
stopifnot(part %in% c("all", "annotations", "meth", "rna"))
bulk <- if (length(args) == 4) args[4] else file.path(root, "verification", "bulk")
fp <- function(name) file.path(gdc, name)
dest <- function(name) file.path(root, "inputs", "data", "TCGA", name)
dir.create(dest(""), recursive=TRUE, showWarnings=FALSE)
files <- read.csv(file.path(bulk, "tcga_files.csv"))
files <- files[files$analysis_order > 0, ]
manifest <- files[files$assay == "rna", ]
stopifnot(identical(manifest$analysis_order, seq_len(886)), !anyDuplicated(files$aliquot))
if (part %in% c("all", "annotations")) {
  cn <- read.csv(fp("ascat.csv"))[, c("short", "MAOA_cn", "MAOB_cn", "AR_cn", "wf")]
  cn <- cn[order(cn$short), ]
  rownames(cn) <- NULL
  for (v in c("MAOA_cn", "MAOB_cn", "AR_cn")) cn[[v]] <- as.integer(cn[[v]])
  stopifnot(nrow(cn) == 783, !anyDuplicated(cn$short), all(cn$short %in% substr(manifest$aliquot, 1, 12)))
  path <- file.path(root, "inputs", "Figure", "figure_data.rds")
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
  fd <- if (file.exists(path)) readRDS(path) else list()
  fd$T_cn <- cn
  saveRDS(fd, path)
  rm(fd)
  cat("ASCAT patients", nrow(cn), "\n")
}
if (part %in% c("all", "meth")) {
  probes <- readLines(file.path(bulk, "tcga_probes.txt"))
  labels <- readLines(fp("meth_aliquots.txt"))
  stopifnot(length(probes) == 5028, !anyDuplicated(probes), length(labels) == 656,
            identical(labels, files$aliquot[files$assay == "meth"]))
  n <- length(probes) * length(labels)
  stopifnot(file.info(fp("meth.bin"))$size == n*8)
  beta <- matrix(readBin(fp("meth.bin"), "double", n=n, size=8, endian="little"),
                 nrow=length(probes), dimnames=list(probes, labels))
  # HM450 TSS1500, TSS200 and first exon probes. The final 5,000 IDs are background probes.
  mb <- c("cg07887243", "cg15874629", "cg02929371", "cg09357232", "cg00121904",
          "cg26000542", "cg07390373", "cg05605944", "cg04484695")
  ma <- c("cg04406445", "cg05443523", "cg14191108", "cg17788031", "cg20121427",
          "cg22366618", "cg03317455", "cg06558952", "cg15014034", "cg18138788",
          "cg19441691", "cg26741576")
  stopifnot(all(c(mb, ma) %in% probes[1:28]))
  retain <- function(ids) ids[rowMeans(is.na(beta[ids, , drop=FALSE])) < 0.5]
  pr <- list(want=probes, mb_prom=mb, ma_prom=ma, bg=tail(probes, 5000L),
             mb_prom_ok=retain(mb), ma_prom_ok=retain(ma))
  stopifnot(length(pr$mb_prom_ok) == 7, length(pr$ma_prom_ok) == 12)
  saveRDS(pr, dest("meth_probes.rds"))
  saveRDS(beta, dest("TCGA_meth_subset.rds"))
  write.csv(data.frame(probe=mb, used=mb %in% pr$mb_prom_ok),
            dest("MAOB_promoter_probes.csv"), row.names=FALSE)
  cat("Methylation probes and arrays", dim(beta), "\n")
  rm(beta)
}
if (part %in% c("all", "rna")) {
  e <- new.env(parent=emptyenv())
  load(fp("Tumor.purity.rda"),envir=e)
  load(fp("sysdata.rda"),envir=e)
  tp <- e$Tumor.purity
  tp <- tp[tp$Cancer.type %in% c("LGG","GBM") & substr(tp$Sample.ID,14,15)=="01",]
  tp$short <- substr(tp$Sample.ID,1,12)
  tp <- tp[order(tp$short,as.character(tp$Sample.ID)),]
  tp <- tp[!duplicated(tp$short),]
  pan <- as.data.frame(e$pancan2018)
  pan <- pan[pan$cancer.type %in% c("GBM","LGG"),]
  rm(e)
  short <- substr(manifest$aliquot,1,12)
  pan <- pan[match(short,pan$pan.samplesID),]
  tp <- tp[match(short,tp$short),]
  annot <- data.frame(barcode=manifest$aliquot,short=short,cancer=pan$cancer.type,
       subtype=sub("^GBM_LGG[.]","",pan$Subtype_Selected),stringsAsFactors=FALSE)
  for (v in c("CPE","ABSOLUTE","ESTIMATE")) {
    annot[[v]] <- suppressWarnings(as.numeric(gsub(",",".",as.character(tp[[v]]))))
  }
  annot$project <- manifest$project
  annot$sample_type <- "Primary Tumor"
  inferred <- ifelse(annot$subtype %in% c("Codel","G-CIMP-high","G-CIMP-low"),"mut",
               ifelse(annot$subtype %in% c("Classic-like","Mesenchymal-like","LGm6-GBM"),"wt",NA_character_))
  bc <- readLines(fp("rna_aliquots.txt"))
  gmap <- read.delim(fp("gene_map.tsv"),stringsAsFactors=FALSE,quote="",comment.char="",na.strings="")
  stopifnot(identical(bc,manifest$aliquot))
  n <- nrow(gmap)*length(bc)
  stopifnot(file.info(fp("rna.bin"))$size==n*4)
  counts <- matrix(readBin(fp("rna.bin"),"integer",n=n,size=4,endian="little"),nrow=nrow(gmap),dimnames=list(gmap$gene_id,bc))
  stopifnot(!anyNA(counts),all(counts>=0))
  keep <- rowSums(counts>=10L)>=50L
  counts <- counts[keep,,drop=FALSE]
  invisible(gc())
  cat("DESeq2",as.character(packageVersion("DESeq2")),"genes",nrow(counts),"aliquots",ncol(counts),"\n")
  genes <- c("MAOB","MAOA","AQP4","XIST","RPS4Y1")
  ids <- gmap$gene_id[match(genes,gmap$gene_name)]
  stopifnot(all(ids %in% rownames(counts)))
  vst <- DESeq2::vst(counts,blind=TRUE)
  panel <- t(vst[ids,,drop=FALSE])
  colnames(panel) <- genes
  rm(counts,vst)
  invisible(gc())
  meta <- annot
  meta$MAOB <- panel[,"MAOB"]
  meta$MAOA <- panel[,"MAOA"]
  meta$MAOB_expr <- meta$MAOB
  meta$MAOA_expr <- meta$MAOA
  for (gene in genes[3:5]) meta[[gene]] <- panel[,gene]
  meta$sex_rna <- ifelse(meta$RPS4Y1>meta$XIST,"male","female")
  meta$IDH <- inferred
  stopifnot(nrow(meta) == 886, length(unique(meta$short)) == 798,
            !anyNA(meta$MAOB_expr), !anyNA(meta$MAOA_expr))
  saveRDS(meta, dest("meta_annotated.rds"))
}
