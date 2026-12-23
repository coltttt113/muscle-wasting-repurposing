suppressPackageStartupMessages(library(data.table))
d <- "."
files <- list.files(file.path(d,"geo_cache"),pattern="series_matrix.*gz$",full.names=TRUE)
meta <- function(f){
  con<-gzfile(f); on.exit(close(con)); l<-character()
  repeat { a<-readLines(con,n=1,warn=FALSE); if(!length(a)||startsWith(a,"!series_matrix_table_begin"))break; l<-c(l,a) }
  list(lines=l, fields=l[grepl("^!Sample_",l)])
}
sel <- unique(sub("[-_].*","",basename(files)))
res <- lapply(files,function(f){
  l<-meta(f)$lines
  field <- function(key) {line<-l[startsWith(l,paste0(key,"\t"))];if(!length(line))return(character());gsub('^"|"$',"",unlist(strsplit(line,"\t",fixed=TRUE))[-1])}
  data.table(file=basename(f),title=paste(field("!Series_title"),collapse=";"),species=paste(unique(field("!Sample_organism_ch1")),collapse=";"),samples=length(field("!Sample_title")))
})
fwrite(rbindlist(res),"results/geo_header_inventory.tsv",sep="\t")
for(g in c("GSE14798","GSE9103","GSE1786","GSE20319","GSE27536","GSE58249","GSE28422","GSE97084","GSE113165")){
 f <- files[startsWith(basename(files),g)][1]; l<-meta(f)$lines; cat("\n",g,"\n")
 for(x in l[grepl("^!Series_title|^!Sample_(title|source_name_ch1|organism_ch1|characteristics_ch1)",l)]) {v<-strsplit(x,"\t",fixed=T)[[1]];y<-unique(v[-1]);cat(v[1],":",paste(head(y,12),collapse=" | ")," [nunique=",length(y),"]\n")}
}
