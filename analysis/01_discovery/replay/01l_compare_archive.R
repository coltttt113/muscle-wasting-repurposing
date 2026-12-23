library(data.table)
root <- Sys.getenv("BIOINFO_ARCHIVE_ROOT", ".")
dirs <- c("deg_S3","deg_S4","deg_S12","deg_S12_history")
res <- list()
for (d in dirs) for (f in list.files(d, pattern="_full.tsv$", full.names=TRUE, recursive=TRUE)) {
  rel <- sub(paste0("^",d,"/"), "", f)
  old <- file.path(root, if(d=="deg_S12_history") "deg_S12" else d, rel)
  if (!file.exists(old)) next
  a <- fread(f); b <- fread(old)
  stopifnot(!anyDuplicated(a$gene), !anyDuplicated(b$gene))
  m <- merge(a,b,by="gene")
  md <- function(x,y) if(length(x)==0 || all(is.na(x-y))) NA_real_ else max(abs(x-y),na.rm=TRUE)
  d1 <- a[!is.na(adj.P.Val) & adj.P.Val<.05 & abs(logFC)>.58,gene]
  d2 <- b[!is.na(adj.P.Val) & adj.P.Val<.05 & abs(logFC)>.58,gene]
  res[[length(res)+1]] <- data.table(layer=d, contrast=sub("_full.tsv$","",basename(f)),
    n_replay=nrow(a),n_archive=nrow(b),n_shared=nrow(m),
    logFC_max_abs_diff=md(m$logFC.x,m$logFC.y),
    p_max_abs_diff=md(m$P.Value.x,m$P.Value.y),
    fdr_max_abs_diff=md(m$adj.P.Val.x,m$adj.P.Val.y),
    t_max_abs_diff=md(m$t.x,m$t.y),
    missingness_identical=all(is.na(m$logFC.x)==is.na(m$logFC.y)) &
      all(is.na(m$P.Value.x)==is.na(m$P.Value.y)) &
      all(is.na(m$adj.P.Val.x)==is.na(m$adj.P.Val.y)),
    deg_replay=length(d1),deg_archive=length(d2),deg_shared=length(intersect(d1,d2)))
}
x <- rbindlist(res)
x[, exact_primary:=n_replay==n_archive & n_shared==n_replay & logFC_max_abs_diff==0 &
    p_max_abs_diff==0 & fdr_max_abs_diff==0 & missingness_identical]
fwrite(x, "archive_comparison.tsv", sep="\t")
print(x)

maps <- list()
for (f in list.files("metadata",pattern="_selected.tsv$",full.names=TRUE)) {
  a <- fread(f)
  id <- sub("_selected.tsv$","",basename(f))
  k <- a[included==TRUE]
  paired <- any(!is.na(k$subject) & nzchar(k$subject))
  np <- if(paired) uniqueN(k$subject) else NA_integer_
  nrep <- if(paired) nrow(k)-uniqueN(k[,.(subject,group)]) else NA_integer_
  maps[[length(maps)+1]] <- data.table(contrast=id, selected=nrow(a), included=nrow(k),
                                       pre=sum(k$group=="Pre"),post=sum(k$group=="Post"),
                                       paired=paired,pairs=np,extra_replicates=nrep)
}
fwrite(rbindlist(maps), "sample_selection_summary.tsv", sep="\t")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
