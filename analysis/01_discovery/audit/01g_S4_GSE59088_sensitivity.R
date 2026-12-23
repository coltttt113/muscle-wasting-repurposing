# Post hoc sensitivity: exclude both GSE59088 contrasts (baseline before 10 weeks, endpoint 2.5h post final session).
# Do not change main queries, fixed historical thresholds.
suppressPackageStartupMessages({library(data.table);library(RobustRankAggreg)})
args<-commandArgs(trailingOnly=TRUE); root<-if(length(args))args[1]else "."
files<-list.files(file.path(root,"deg_S4"),pattern="_full\\.tsv$",full.names=TRUE); stopifnot(length(files)==11)
files<-files[!grepl("GSE59088",basename(files))]; stopifnot(length(files)==9)
full<-lapply(files,function(f){d<-fread(f);d[,gene:=toupper(trimws(as.character(gene)))];d<-d[!is.na(gene)&nzchar(gene)&!is.na(logFC)&!is.na(P.Value)];setorder(d,P.Value);d[!duplicated(gene)]})
z<-rbindlist(full,fill=TRUE)
sm<-z[,.(n_present=.N,up_prop=mean(logFC>0),dn_prop=mean(logFC<0),n_up_p05=sum(logFC>0&P.Value<.05),n_dn_p05=sum(logFC<0&P.Value<.05),mean_logFC=mean(logFC)),by=gene]
out<-list()
for(dr in c("up","down")){
 li<-lapply(full,function(d)if(dr=="up")d[logFC>0][order(P.Value)]$gene else d[logFC<0][order(P.Value)]$gene)
 r<-as.data.table(aggregateRanks(glist=li,method="RRA"));setnames(r,c("gene","RRA"))
 m<-merge(sm,r,by="gene")
 q<-if(dr=="up")m[n_present>=7 & up_prop>=.6 & n_up_p05>=4][order(RRA,-mean_logFC)]else m[n_present>=7 & dn_prop>=.6 & n_dn_p05>=4][order(RRA,mean_logFC)]
 sig<-head(q$gene,100L);ref<-readLines(file.path(root,"signatures",paste0("signature_S4_",dr,".txt")))
 out[[dr]]<-data.table(direction=dr,original_n=length(ref),sensitivity_n=length(sig),overlap=length(intersect(sig,ref)),retention=length(intersect(sig,ref))/length(ref),eligible=nrow(q))
 fwrite(data.table(gene=sig,rank=seq_along(sig),original=sig%in%ref),file.path("results",paste0("S4_without_GSE59088_",dr,".tsv")),sep="\t")
}
summary<-rbindlist(out);fwrite(summary,"results/S4_without_GSE59088_summary.tsv",sep="\t");print(summary)
