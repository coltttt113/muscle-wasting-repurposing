# Sensitivity analysis (retrospective; not used for replacing LINCS queries).
# Reuse definitions only; the source contains a command section starting "old <-".
lines<-readLines("01b_replay_signatures.R",warn=FALSE,encoding="UTF-8")
stopifnot(sum(grepl("^old <-",lines))==1)
eval(parse(text=lines[seq_len(which(grepl("^old <-",lines))-1)]))
cfg<-list(S1=c(10,4,.6,150),S2=c(6,3,.6,150),S3=c(4,2,.6,150),S4=c(7,4,.6,100))
runs<-list(
 list(layer="S1",scenario="drop_cross_sectional",exclude=c("GSE20319","GSE9103")),
 list(layer="S1",scenario="drop_GSE58249_diabetic_obesity",exclude="GSE58249"),
 list(layer="S1",scenario="drop_cross_sectional_and_GSE58249",exclude=c("GSE20319","GSE9103","GSE58249")),
 list(layer="S2",scenario="drop_GSE58249_diabetic_obesity",exclude="GSE58249"),
 list(layer="S1",scenario="drop_GSE28422_unpaired_analysis",exclude="GSE28422"),
 list(layer="S2",scenario="drop_GSE28422_unpaired_analysis",exclude="GSE28422"),
 list(layer="S4",scenario="drop_GSE28422_unpaired_analysis",exclude="GSE28422")
)
for(f in s3)runs[[length(runs)+1]]<-list(layer="S3",scenario=paste0("drop_",getname(f)),exclude=getname(f))
out<-list(); members<-list()
for(r in runs){
 n<-r$layer;c0<-cfg[[n]]
 files<-layers[[n]];acc<-sub("_.*","",getname(files));f<-files[!acc%in%r$exclude]
 cat("Sensitivity:",n,r$scenario,"contrasts:",length(f),"\n");flush.console()
 a<-replay(f)
 for(dr in c("up","dn")){
   # Keep historical absolute count threshold, avoiding post hoc optimization.
   x<-head(candidate(a,dr,c0[1],c0[2],c0[3])$gene,c0[4])
   o<-readLines(file.path(root,"signatures",paste0("signature_",n,"_",if(dr=="up")"up"else"down",".txt")))
   j<-length(intersect(x,o)); out[[length(out)+1]]<-data.table(layer=n,scenario=r$scenario,excluded=paste(r$exclude,collapse=";"),contrasts=length(f),direction=dr,archived_n=length(o),sensitivity_n=length(x),shared=j,retention=j/length(o),jaccard=j/length(union(x,o)))
   members[[length(members)+1]]<-data.table(layer=n,scenario=r$scenario,direction=dr,gene=x,rank=seq_along(x),in_archived=x%in%o)
 }
}
write(rbindlist(out),"signature_sensitivity.tsv")
write(rbindlist(members),"signature_sensitivity_members.tsv")
print(rbindlist(out))
