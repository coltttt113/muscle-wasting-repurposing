# Read-only audit of historical DEG tables and directional RRA signatures.
# Rscript 01b_replay_signatures.R <old analysis folder>
suppressPackageStartupMessages({library(data.table);library(RobustRankAggreg)})
args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args))args[1] else "."
dir.create("results",showWarnings=FALSE)
write <- function(x,n) fwrite(x,file.path("results",n),sep="\t",na="NA")
end<-list.files(file.path(root,"deg_S12/endurance"),"_full\\.tsv$",full.names=TRUE)
res<-list.files(file.path(root,"deg_S12/resistance"),"_full\\.tsv$",full.names=TRUE)
s3<-list.files(file.path(root,"deg_S3"),"_full\\.tsv$",full.names=TRUE)
s4<-list.files(file.path(root,"deg_S4"),"_full\\.tsv$",full.names=TRUE)
layers <- list(S1=c(end,res),S2=res,S3=s3,S4=s4)
stopifnot(identical(lengths(layers),c(S1=18L,S2=9L,S3=6L,S4=11L)))
allfiles <- unique(c(end,res,s3,s4))
getname <- function(f)sub("_full\\.tsv$","",basename(f))
inventory <- rbindlist(lapply(allfiles,function(f){
 d<-fread(f);stopifnot(all(c("gene","logFC","P.Value","adj.P.Val")%in%names(d)))
 layer<-if(f%in%end)"S1_endurance" else if(f%in%res)"S1_S2_resistance" else if(f%in%s3)"S3_disuse" else "S4_acute"
 b <- d[!is.na(P.Value)]; q<-p.adjust(b$P.Value,"BH")
 data.table(layer,contrast=getname(f),accession=sub("_.*","",getname(f)),rows=nrow(d),unique_symbols=uniqueN(toupper(trimws(d$gene))),missing_P=sum(is.na(d$P.Value)),invalid_P=sum(d$P.Value<0|d$P.Value>1,na.rm=TRUE),duplicate_symbols=sum(duplicated(toupper(trimws(d$gene)))),missing_FDR=sum(is.na(d$adj.P.Val)),FDR05=sum(d$adj.P.Val<.05,na.rm=TRUE),FDR05_FC058=sum(d$adj.P.Val<.05 & abs(d$logFC)>.58,na.rm=TRUE),BH_max_abs_difference=max(abs(q-b$adj.P.Val),na.rm=TRUE))
}))
write(inventory,"contrast_inventory.tsv")
cat("Unique GEO accessions",uniqueN(inventory$accession),"contrasts",nrow(inventory),"\n");print(inventory)
prepare <- function(f){
 d<-fread(f);d[,gene:=toupper(trimws(as.character(gene)))];d<-d[!is.na(gene)&nzchar(gene)&!is.na(logFC)&!is.na(P.Value)];setorder(d,P.Value);d[!duplicated(gene)]
}
replay <- function(files){
 a<-lapply(files,prepare);names(a)<-getname(files)
 z<-rbindlist(a,idcol="dataset",fill=TRUE)
 sm<-z[,.(n_present=.N,n_up=sum(logFC>0),n_dn=sum(logFC<0),n_up_p05=sum(logFC>0&P.Value<.05),n_dn_p05=sum(logFC<0&P.Value<.05),n_up_fdr05=sum(logFC>0&!is.na(adj.P.Val)&adj.P.Val<.05),n_dn_fdr05=sum(logFC<0&!is.na(adj.P.Val)&adj.P.Val<.05),mean_logFC=mean(logFC),median_logFC=median(logFC)),by=gene]
 sm[, `:=`(up_prop=n_up/n_present,dn_prop=n_dn/n_present)]
 for(dr in c("up","dn")){
   li<-lapply(a,function(d) if(dr=="up")d[logFC>0][order(P.Value)]$gene else d[logFC<0][order(P.Value)]$gene)
   r<-as.data.table(aggregateRanks(glist=li,method="RRA"))
   setnames(r,c("gene",paste0("RRA_",dr,"_score")));sm<-merge(sm,r,by="gene",all=TRUE)
 }
 sm
}
candidate <- function(x,dir,present,p05,prop=.6){
 if(dir=="up")x[n_present>=present & n_up_p05>=p05 & up_prop>=prop & !is.na(RRA_up_score)][order(RRA_up_score,-mean_logFC)] else x[n_present>=present & n_dn_p05>=p05 & dn_prop>=prop & !is.na(RRA_dn_score)][order(RRA_dn_score,mean_logFC)]
}
old <- lapply(names(layers),function(n)fread(file.path(root,"signatures",paste0(n,"_meta_full_table.tsv"))));names(old)<-names(layers)
# compare archived RRA table independently of signature membership thresholds.
comparison<-list();signatures<-list(); infer<-list(); baselines<-list()
for(n in names(layers)){
 cat("Replaying",n,"\n");flush.console()
 a<-replay(layers[[n]]);baselines[[n]]<-a
 b<-old[[n]]
 cc<-intersect(names(a),names(b))
 m<-merge(a,b,by="gene",suffixes=c("_replay","_archive"))
 comparison[[n]]<-rbindlist(lapply(setdiff(cc,"gene"),function(col){x<-m[[paste0(col,"_replay")]];y<-m[[paste0(col,"_archive")]];data.table(layer=n,field=col,replay_genes=nrow(a),archived_genes=nrow(b),shared=nrow(m),NA_pattern_agreement=sum(is.na(x)==is.na(y)),max_abs_difference=if(any(!is.na(x)&!is.na(y)))max(abs(x-y),na.rm=TRUE)else NA_real_)}))
 # Exhaustively identify historical thresholds on archived tables by published candidate counts and signature identity.
 n_top<-if(n=="S4")100 else 150
 expected<-switch(n,S1=c(1580,1512),S2=c(NA,NA),S3=c(1405,1711),S4=c(1201,1130))
 sig<-lapply(c("up","down"),function(dr)readLines(file.path(root,"signatures",paste0("signature_",n,"_",dr,".txt"))))
 grid<-if(n=="S1")data.table(min_present=10,min_p05=4,prop=.6) else if(n=="S2")data.table(min_present=6,min_p05=3,prop=.6) else CJ(min_present=2:length(layers[[n]]),min_p05=1:length(layers[[n]]),prop=c(.6,.65,2/3,.7,.75,.8))
 grid<-grid[min_p05<=min_present]
 g<-rbindlist(lapply(seq_len(nrow(grid)),function(i){
   x<-grid[i]; u<-candidate(b,"up",x$min_present,x$min_p05,x$prop);v<-candidate(b,"dn",x$min_present,x$min_p05,x$prop)
   data.table(layer=n,x,up_candidates=nrow(u),dn_candidates=nrow(v),up_overlap=length(intersect(head(u$gene,n_top),sig[[1]])),dn_overlap=length(intersect(head(v$gene,n_top),sig[[2]])),count_match=(is.na(expected[1])|nrow(u)==expected[1]) & (is.na(expected[2])|nrow(v)==expected[2]))
 }))
 setorder(g,-count_match,-up_overlap,-dn_overlap,min_present,min_p05,prop)
 infer[[n]]<-g[1:min(.N,10)]
 best<-g[1]; cat("Threshold match",n,"\n");print(best)
 for(dr in c("up","dn")){
   ss<-head(candidate(a,dr,best$min_present,best$min_p05,best$prop)$gene,n_top)
   archived<-sig[[if(dr=="up")1 else 2]]
   signatures[[paste(n,dr)]]<-data.table(layer=n,direction=dr,archived_n=length(archived),replay_n=length(ss),overlap=length(intersect(ss,archived)),exact_order=identical(ss,archived),min_present=best$min_present,min_p05=best$min_p05,prop=best$prop,archived_threshold_count_match=best$count_match)
 }
}
write(rbindlist(comparison),"rra_table_comparison.tsv");write(rbindlist(infer),"threshold_reconstruction.tsv");write(rbindlist(signatures),"signature_replay.tsv")
print(rbindlist(signatures))
capture.output(sessionInfo(),file="results/sessionInfo.txt")
