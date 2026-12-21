# Run after geo_counts.py. Arguments: package root, extraction work directory,
# destination inputs directory. The non-cell slots of figure_data.rds are copied.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
root <- normalizePath(args[1]); work <- normalizePath(args[2]); target <- args[3]
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
report <- file.path(work,"validation")
dir.create(report,showWarnings=FALSE,recursive=TRUE)
for (x in c("Figure","recalc")) dir.create(file.path(target,x),recursive=TRUE,showWarnings=FALSE)
out <- function(x,n)fwrite(x,file.path(report,paste0(n,".csv")))
rec <- function(x,n)saveRDS(x,file.path(target,"recalc",paste0(n,".rds")))
A <- fread(file.path(work,"A_scored.csv"))
B <- fread(file.path(work,"B_scored.csv"))
B[ck=="",ck:=NA_character_]
stopifnot(nrow(A)==3534L,nrow(B)==201893L,!anyDuplicated(A$cell),!anyDuplicated(B$cell),
          !anyNA(B[,.(X,Y,patient,type,celltype,sex)]),!anyNA(A))
for(d in list(A,B)){
  stopifnot(max(abs(d$MAOB - log1p(d$cMAOB/d$nCount*1e6)))<1e-11,
            max(abs(d$MAOA - log1p(d$cMAOA/d$nCount*1e6)))<1e-11)
}
FDpath <- file.path(root,"inputs/Figure/figure_data.rds")
FD <- if(file.exists(FDpath)) readRDS(FDpath) else list()
FD$A_cells <- as.data.frame(A[,.(cell,celltype,tissue,patient,selection,nFeature,MAOB,MAOA)])
FD$B_cells <- as.data.frame(B[,.(cell,celltype,ck,patient,type,sex,nFeature,nCount,X,Y,MAOB,MAOA)])
FD$A_cc <- FD$B_cc <- NULL
A[,g:=fifelse(celltype=="Neoplastic","Tumour",fifelse(celltype=="Immune","Myeloid/lymphoid",celltype))]
B[,g:=fcase(celltype=="Glioma"&ck%in%"aneuploid","Tumour",celltype%in%c("Myeloid","TCells","BCells"),"Myeloid/lymphoid",celltype=="Endo","Endothelial",celltype=="Oligo","Oligodendrocyte",celltype=="Pericytes","Pericyte",default=NA_character_)]
N <- B[type=="GBM"]
sumdet <- function(d,cols)d[,.(n=.N,MAOB_positive=sum(MAOB>0),MAOB_pct=100*mean(MAOB>0),MAOA_positive=sum(MAOA>0),MAOA_pct=100*mean(MAOA>0)),by=cols]
out(sumdet(A,c("tissue","celltype")),"GSE84465_groups")
out(sumdet(N,c("celltype","ck")),"GSE182109_ndGBM_groups")
out(sumdet(B,c("patient","celltype","ck")),"GSE182109_patient_groups")
Acore <- A[!(celltype=="Neoplastic"&tissue=="Periphery")]
ra <- Acore[,.(ds="GSE84465",grp=g,patient,cMAOB,cMAOA,nCount)]
rb <- N[!is.na(g),.(ds="GSE182109",grp=g,patient,cMAOB,cMAOA,nCount)]
r <- rbind(ra,rb)
rp <- r[,.(n=.N,cpmB=1e6*sum(cMAOB)/sum(nCount),cpmA=1e6*sum(cMAOA)/sum(nCount)),by=.(grp,ds)]
rp[,ratio:=cpmB/cpmA][,log2r:=log2(ratio)]
rt <- r[,.(n=.N,cpmB=1e6*sum(cMAOB)/sum(nCount),cpmA=1e6*sum(cMAOA)/sum(nCount)),by=.(grp,patient,ds)][n>=20]
rt[,log2r:=log2((cpmB+1)/(cpmA+1))]
rp <- rp[order(ds!="GSE84465",grp),.(grp,n,cpmB,cpmA,ratio,log2r,ds)]
rt <- rt[order(ds!="GSE84465",grp,patient),.(grp,patient,n,cpmB,cpmA,log2r,ds)]
out(rp,"pooled_ratios");out(rt,"patient_ratios")
rec(list(pooled=as.data.frame(rp),patient=as.data.frame(rt)),"ratio_linear")
m <- N[celltype=="Myeloid"|g%in%"Tumour"]
m[,kind:=ifelse(celltype=="Myeloid","Myeloid","Tumour")]
cmp <- dcast(m[,.(n=.N,pct=100*mean(MAOB>0)),by=.(patient,kind)],patient~kind,value.var=c("n","pct"))
cmp <- cmp[n_Tumour>=30 & n_Myeloid>=30][,diff:=pct_Tumour-pct_Myeloid]
rec(as.data.frame(cmp),"direction_patient");out(cmp,"paired_detection")
ck <- N[celltype%in%c("Myeloid","Glioma"),.(n=.N,nFeat=as.numeric(median(nFeature)),pct=round(100*mean(MAOB>0),2)),
        by=.(g=fcase(celltype=="Myeloid","Myeloid",ck%in%"aneuploid","Glioma (aneuploid)",ck%in%"diploid","Glioma (diploid)",default="Glioma (CopyKat NA)"))][order(g)]
rec(as.data.frame(ck),"copykat_sens");out(ck,"copykat_groups")
db <- B[celltype%in%c("Oligo","Pericytes","Myeloid","TCells","Endo"),
        .(n=.N,nFeat=as.numeric(median(nFeature)),PTPRZ1=mean(PTPRZ1),GFAP=mean(GFAP),PTPRC=mean(PTPRC)),
        by=.(Assignment=celltype,pos=MAOB>0)][order(Assignment,pos)]
FD$B_doublet <- as.data.frame(db);out(db,"GSE182109_markers")
M <- B[g%in%"Tumour"][,if(.N>=100).SD,by=patient]
P <- M[,.(n=.N,nFeat=as.numeric(median(nFeature)),MAOB_pct=100*mean(MAOB>0),
          MAOA_pct=100*mean(MAOA>0),MAOB_med_pos=median(MAOB[MAOB>0])),
       by=.(Patient=patient,Type=type,sex)][order(MAOB_pct)]
FD$B_patient <- as.data.frame(P);out(P,"GSE182109_malignant")
fit <- glm(I(MAOB>0)~log(nFeature)+factor(patient),family=binomial,data=M)
pred <- data.table(patient=sort(unique(M$patient)),nFeature=median(M$nFeature))
pred[,pred_pct:=round(100*predict(fit,newdata=pred,type="response"),1)]
depth <- merge(pred[,.(Patient=patient,nFeature_RNA=nFeature,pred_pct)],P[,.(Patient,Type,sex)],by="Patient")[order(pred_pct)]
FD$B_depth <- as.data.frame(depth);out(depth,"GSE182109_depth")
# Partial Spearman correlations are correlations of residuals after least squares on midranks.
states <- c("AC","MES1","MES2","OPC","NPC1","NPC2")
pathways <- c("NRF2","Hypoxia","Polyamine")
pcor <- function(x,y,z) {
    q <- qr(cbind(1,z))
    stopifnot(q$rank==ncol(z)+1L)
    cor(qr.resid(q,x),qr.resid(q,y))
}
by_patient <- function(df) {
    df[,{
        y <- rank(MAOB)
        dep <- rank(log(nFeature))
        s <- sapply(.SD[,states,with=FALSE],rank)
        data.table(module=states,n=.N,unadj=as.numeric(cor(s,y)),
            adj=vapply(states,function(k)pcor(s[,k],y,s[,states!=k,drop=FALSE]),numeric(1)),
            depth=vapply(states,function(k)pcor(s[,k],y,cbind(s[,states!=k,drop=FALSE],dep)),numeric(1)))
    },by=.(Patient=patient)]
}
sa <- by_patient(A[celltype=="Neoplastic"&tissue=="Core"])
sb <- by_patient(M)
out(sa,"GSE84465_states");out(sb,"GSE182109_states")
small <- function(d)as.data.frame(d[order(match(module,states)),.(module,Patient,n,unadj=round(unadj,3),adj=round(adj,3))])
FD$A_neftel <- small(sa);FD$B_neftel <- small(sb)
sign_summary <- function(x)data.table(k=length(x),pos=sum(x>0),med=round(median(x),3),p=signif(binom.test(sum(x>0),length(x))$p.value,3))
summary_list <- list(depth=as.data.frame(sb[,sign_summary(depth),by=module]),
                     nodepth=as.data.frame(sb[,sign_summary(adj),by=module]),
                     unadj=as.data.frame(sb[,sign_summary(unadj),by=module]))
rec(summary_list,"neftel_depth")
sm <- rbindlist(summary_list,idcol="analysis")
out(sm,"GSE182109_state_summary")
pw <- M[,data.table(module=pathways,rho=vapply(.SD,function(x)cor(x,MAOB,method="spearman"),numeric(1))),by=.(Patient=patient),.SDcols=pathways]
out(pw,"GSE182109_pathway_patients")
pw <- pw[,sign_summary(rho),by=module]
rec(as.data.frame(pw),"pathway_patient");out(pw,"GSE182109_pathways")
saveRDS(FD,file.path(target,"Figure/figure_data.rds"))
tops <- m[kind=="Tumour",.(pos=sum(MAOB>0)),by=patient][order(-pos)][1:2]
sel <- rbindlist(list(all=sumdet(m,"kind"),without_top_two=sumdet(m[!patient%in%tops$patient],"kind"),
              depth_2000_to_2999=sumdet(m[nFeature>=2000&nFeature<3000],"kind"),
              depth_2000_to_3000=sumdet(m[nFeature>=2000&nFeature<=3000],"kind")),idcol="analysis")
out(sel,"GSE182109_contrasts")
print(tops);print(sel);print(db);print(ck);print(sa);print(sm);print(pw);print(rp);print(P);print(depth)
# Regression check. Use the same patient-clustered sandwich correction as paper_figures.R.
m[,kind:=factor(kind,levels=c("Tumour","Myeloid"))]
glmfit <- glm(I(MAOB>0)~kind+log(nFeature)+factor(patient),family=binomial,data=m)
vc <- sandwich::vcovCL(glmfit,cluster=m$patient,type="HC0",cadjust=TRUE)
z <- coef(glmfit)[2]/sqrt(vc[2,2])
p <- 2*pnorm(-abs(z))
out(data.frame(n=nrow(m),patients=uniqueN(m$patient),myeloid_vs_tumour_log_odds=coef(glmfit)[2],se=sqrt(vc[2,2]),z,p),"GSE182109_logistic")
cat("Cell-level model log odds, SE, z, P",coef(glmfit)[2],sqrt(vc[2,2]),z,p,"\n")
