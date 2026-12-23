args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
source_dir <- args[1]; dest_dir <- args[2]
dir.create(dest_dir,recursive=TRUE,showWarnings=FALSE)
sig_dir<-file.path(dirname(source_dir),"signatures")
sig <- function(d) readLines(file.path(sig_dir,paste0("signature_S3_",d,".txt")),warn=FALSE)
ids <- c("GSE111016","GSE111006","GSE111010")
for(id in ids){
 fn <- paste0(id,"_clean_v3.rds")
 x <- readRDS(file.path(source_dir,fn))
 stopifnot(is.matrix(x$expr),ncol(x$expr)==length(x$grp),length(x$grp)==length(x$score_s3),length(x$grp)==length(x$score_s1))
 if(id=="GSE111016"){
   g <- c(head(intersect(sig("up"),rownames(x$expr)),12L),head(intersect(sig("down"),rownames(x$expr)),12L))
   stopifnot(length(g)==24L,!anyDuplicated(g))
 } else g<-character()
 # Remove all unneeded expression rows, all additional metadata, raw sample identifiers.
 y<-list(expr=x$expr[g,,drop=FALSE],grp=unname(x$grp),score_s3=unname(x$score_s3),score_s1=unname(x$score_s1))
 colnames(y$expr)<-sprintf("Sample%03d",seq_len(ncol(y$expr)))
 # Plot 6 uses the same 24 genes, column ordering, group, and signature scores.
 stopifnot(identical(unname(y$expr),unname(x$expr[g,,drop=FALSE])))
 saveRDS(y,file.path(dest_dir,fn),version=3)
 cat(id,": retained",nrow(y$expr),"plot genes and",ncol(y$expr),"coded samples; original scores preserved\n")
}
