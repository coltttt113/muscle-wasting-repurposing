# Targeted raw-count re-run of the original GSE97084 resistance DESeq2.
# Historical script from the local GitHub package. No downloads or source overwrites.
args<-commandArgs(trailingOnly=TRUE)
root<-if(length(args))args[1]else "."
dir.create("deg_S12/resistance",recursive=TRUE,showWarnings=FALSE)
src<-Sys.getenv("MUSCLE_RNASEQ_SCRIPT", file.path(root,"GitHub_Release_Package/scripts/01b_module1_rnaseq_deg_GSE97084.R"))
stopifnot(file.exists(src))
code<-readLines(src,warn=FALSE)
code<-gsub("./geo_cache/GSE97084/",paste0(root,"/geo_cache/GSE97084/"),code,fixed=TRUE)
idx<-grep("^out <- capture.output",code)[1];stopifnot(!is.na(idx))
eval(parse(text=code[seq_len(idx-1)]))
getGEO <- function(GEO,...){
  stopifnot(identical(GEO,"GSE97084"))
  g<-GEOquery::getGEO(filename=file.path(root,"geo_cache","GSE97084_series_matrix.txt.gz"),getGPL=FALSE,returnType="ExpressionSet")
  if(is.list(g))g else list(g)
}
# Preserve original run logic, but use an explicit local file instead of downloading.
run_97084()
suppressPackageStartupMessages(library(data.table))
replay<-fread("deg_S12/resistance/GSE97084_Resistance_full.tsv")
archive<-fread(file.path(root,"deg_S12/resistance/GSE97084_Resistance_full.tsv"))
z<-merge(replay,archive,by="gene",suffixes=c("_replay","_archive"))
summary<-data.table(replay_n=nrow(replay),archive_n=nrow(archive),shared_n=nrow(z),logFC_cor=cor(z$logFC_replay,z$logFC_archive,use="complete.obs"),max_abs_logFC_diff=max(abs(z$logFC_replay-z$logFC_archive),na.rm=T),max_abs_P_diff=max(abs(z$P.Value_replay-z$P.Value_archive),na.rm=T),FDR05_replay=sum(replay$adj.P.Val<.05,na.rm=T),FDR05_archive=sum(archive$adj.P.Val<.05,na.rm=T))
fwrite(summary,"results/GSE97084_raw_replay.tsv",sep="\t");print(summary)
capture.output(sessionInfo(),file="results/GSE97084_sessionInfo.txt")

