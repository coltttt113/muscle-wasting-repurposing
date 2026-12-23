# Run from repository root after installing the listed R packages.
# Offline: no API, no downloads, no source analysis on raw data.
out <- "reproduced"
dir.create(out,showWarnings=FALSE)
dir.create(file.path(out,"evidence"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"logs"),recursive=TRUE,showWarnings=FALSE)
required<-c("data.table","ggplot2","ggrepel","patchwork","pROC","scales","igraph")
missing<-required[!vapply(required,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing)) stop("Missing packages: ",paste(missing,collapse=", "),". See environment/install_offline_dependencies.R.")
if(!capabilities("cairo"))stop("Cairo PDF device unavailable.")
rs <- file.path(R.home("bin"),"Rscript")
run <- function(script,args=character()){
  s <- system2(rs,c("--vanilla",shQuote(script),shQuote(args)))
  if(s!=0L)stop("Failed: ",script," (code ",s,"). Inspect logs/output.")
}
run("reproduce/00_check_frozen.R")
run("analysis/02_connectivity/02e_module2_selection_audit.R",c("data/plot_inputs/CMap_S1_S2_S3_merged_fixed.tsv","data/module2_audit/Table1_NonCytotoxic_DualPathway_Pool.tsv","data/module2_audit/Table1_Top12_Star_Candidates.tsv","reproduced/module2"))
run("reproduce/03_figure3.R")
run("reproduce/04_figure4_5.R")
run("reproduce/06_final_figures.R")
# Compare numeric output with frozen reference tables, independent of file serialization.
suppressPackageStartupMessages(library(data.table))
compare <- function(x,y){
  a<-fread(x);b<-fread(y)
  identical(names(a),names(b))&&isTRUE(all.equal(as.data.frame(a),as.data.frame(b),tolerance=1e-12,check.attributes=FALSE))
}
ref <- list.files("data/reference_outputs",pattern="\\.tsv$",full.names=TRUE)
ref2 <- list.files("data/evidence/module2",pattern="\\.tsv$",full.names=TRUE)
pairs <- rbind(data.table(Reference=ref,Replayed=file.path("reproduced/evidence",basename(ref))),data.table(Reference=ref2,Replayed=file.path("reproduced/module2",basename(ref2))))
pairs[,Pass:=mapply(compare,Reference,Replayed)]
fwrite(pairs,"reproduced/evidence/replay_table_comparison.tsv",sep="\t")
if(!all(pairs$Pass))stop("One or more replayed tables differ; see replay_table_comparison.tsv.")
figs<-file.path("reproduced","figures",paste0("Figure",1:8))
stopifnot(all(file.exists(paste0(figs,".png"))),all(file.exists(paste0(figs,".pdf"))))
writeLines(capture.output(sessionInfo()),"reproduced/evidence/offline_replay_sessionInfo.txt")
cat("PASS: all 8 figures generated, and",nrow(pairs),"reference table comparisons passed. Not a raw-data rerun.\n")
