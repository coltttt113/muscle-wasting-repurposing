suppressPackageStartupMessages(library(data.table))
root<-"."
sg<-function(layer,dir)readLines(file.path(root,"signatures",paste0("signature_",layer,"_",dir,".txt")))
pairs<-rbindlist(lapply(list(c("S1","S2"),c("S1","S3"),c("S4","S1")),function(z)rbindlist(lapply(c("up","down"),function(d1)rbindlist(lapply(c("up","down"),function(d2){a<-sg(z[1],d1);b<-sg(z[2],d2);data.table(layer1=z[1],direction1=d1,layer2=z[2],direction2=d2,n1=length(a),n2=length(b),overlap=length(intersect(a,b)),genes=paste(intersect(a,b),collapse=";"))}))))))
a<-fread(file.path(root,"signatures/S1_meta_full_table.tsv"));b<-fread(file.path(root,"signatures/S3_meta_full_table.tsv"));m<-merge(a[n_present>=10,.(gene,fc_S1=mean_logFC)],b[n_present>=4,.(gene,fc_S3=mean_logFC)],by="gene");ct<-suppressWarnings(cor.test(m$fc_S1,m$fc_S3,method="spearman"))
fwrite(pairs,"results/signature_overlap.tsv",sep="\t")
fwrite(data.table(n=nrow(m),rho=unname(ct$estimate),P=ct$p.value),"results/S1_S3_global_correlation.tsv",sep="\t")
print(pairs[,!"genes"]);print(ct)
# Verify all 31 accessions have human samples in archived headers.
inv<-fread("results/contrast_inventory.tsv")
hdr<-fread("results/geo_header_inventory.csv")
hdr[,accession:=sub("[-_].*","",File)]
x<-merge(unique(inv[,.(accession)]),hdr[,.(accession,Title,Species,Samples)],by="accession",all.x=TRUE)
stopifnot(uniqueN(x$accession)==31,all(grepl("Homo sapiens",x$Species)),!anyNA(x$Species))
fwrite(x,"results/included_GEO_metadata.tsv",sep="\t")
