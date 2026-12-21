## Run a single MAOB analysis in an isolated R process.
## Arguments are the staged inputs, location of R sources and file to run.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
PROJ_DIR <- normalizePath(args[1],mustWork=TRUE)
SCRIPT_DIR <- normalizePath(args[2],mustWork=TRUE)
options(warn=1,width=140)
data.table::setDTthreads(2)
if (args[3]=='idh_scrna_maob.R' && !requireNamespace('lme4',quietly=TRUE)) stop("lme4 is required for the two mixed models.")
if (args[3]=='scrna_maob_states.R') stopifnot(file.exists(file.path(PROJ_DIR,'data','msigdb_sets.rds')))
cat("BEGIN",args[3],"\n")
source(file.path(SCRIPT_DIR,args[3]), local=new.env(parent=globalenv()))
cat("END",args[3],"\n")
print(sessionInfo())
