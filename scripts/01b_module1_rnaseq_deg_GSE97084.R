library(GEOquery)
library(DESeq2)
library(data.table)

run_97084 <- function() {
  c1 <- fread("./geo_cache/GSE97084/GSE97084_GeneCount_raw.tsv.gz", fill = TRUE)
  c2 <- fread("./geo_cache/GSE97084/GSE97084_GeneCount_raw_2.tsv.gz", fill = TRUE)
  stopifnot(all(c1$GeneID == c2$GeneID))
  
  gene_names <- toupper(trimws(as.character(c1$GeneName)))
  cnt_df <- cbind(c1[, -(1:6), with = FALSE], c2[, -(1:6), with = FALSE])
  cnt_mat <- as.matrix(cnt_df)
  rownames(cnt_mat) <- c1$GeneID
  # 剔除表头多余制表符产生的全 NA 列
  cnt_mat <- cnt_mat[, colSums(!is.na(cnt_mat)) > 0, drop = FALSE]
  
  g97 <- getGEO("GSE97084", GSEMatrix = TRUE, getGPL = FALSE,
                destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
  pd97 <- pData(g97)
  keep_r <- grepl("Resistance", pd97$characteristics_ch1.1, ignore.case = TRUE)
  pd_r <- pd97[keep_r, , drop = FALSE]
  
  sample_code <- sub(" .*", "", as.character(pd_r$title))
  subj_id     <- sub("[A-Za-z]+$", "", sample_code)
  grp_r       <- ifelse(grepl("PreTraining", pd_r$characteristics_ch1.2, ignore.case = TRUE), "Pre", "Post")
  
  cn_clean  <- sub("^s_([^-_]+).*", "\\1", colnames(cnt_mat))
  idx_match <- match(sample_code, cn_clean)
  cat("Matched Resistance samples:", sum(!is.na(idx_match)), "/", nrow(pd_r), "\n")
  stopifnot(all(!is.na(idx_match)))
  
  cnt_r <- cnt_mat[, idx_match, drop = FALSE]
  meta_r <- data.frame(
    sample  = colnames(cnt_r),
    subject = factor(subj_id),
    group   = factor(grp_r, levels = c("Pre", "Post")),
    stringsAsFactors = FALSE
  )
  rownames(meta_r) <- meta_r$sample
  
  tab <- table(meta_r$subject, meta_r$group)
  valid_s <- rownames(tab)[tab[, "Pre"] == 1 & tab[, "Post"] == 1]
  keep_p <- meta_r$subject %in% valid_s
  cnt_r  <- cnt_r[, keep_p, drop = FALSE]
  meta_r <- droplevels(meta_r[keep_p, , drop = FALSE])
  cat("Complete Resistance pairs verified:", length(valid_s), "pairs (", ncol(cnt_r), "samples)\n")
  
  keep_gene <- rowSums(cnt_r >= 10, na.rm = TRUE) >= 8 & !is.na(gene_names) & nzchar(gene_names)
  cnt_r <- cnt_r[keep_gene, , drop = FALSE]
  gnames_keep <- gene_names[keep_gene]
  
  dds <- DESeqDataSetFromMatrix(countData = round(cnt_r), colData = meta_r, design = ~ subject + group)
  dds <- DESeq(dds)
  res <- as.data.frame(results(dds, contrast = c("group", "Post", "Pre")))
  res$gene <- gnames_keep
  res <- res[!is.na(res$pvalue), ]
  res <- res[order(res$gene, -res$baseMean), ]
  res <- res[!duplicated(res$gene), ]
  res <- res[order(res$pvalue), ]
  
  out_df <- data.frame(
    gene      = res$gene,
    logFC     = res$log2FoldChange,
    AveExpr   = log2(res$baseMean + 1),
    t         = res$stat,
    P.Value   = res$pvalue,
    adj.P.Val = res$padj,
    stringsAsFactors = FALSE
  )
  
  fwrite(out_df, file.path("deg_S12", "resistance", "GSE97084_Resistance_full.tsv"), sep = "\t")
  deg <- subset(out_df, !is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) > 0.58)
  fwrite(deg, file.path("deg_S12", "resistance", "GSE97084_Resistance_deg.tsv"), sep = "\t")
  
  cat(sprintf("\n[resistance | GSE97084_Resistance] Pairs=%d | Genes=%d | DEGs(FDR<.05 & |FC|>.58)=%d (Up:%d, Dn:%d) | FDR<.05=%d\n",
              length(valid_s), nrow(out_df), nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0),
              sum(out_df$adj.P.Val < 0.05, na.rm = TRUE)))
  up5 <- head(out_df[out_df$logFC > 0, ], 5); dn5 <- head(out_df[out_df$logFC < 0, ], 5)
  cat("  Top5 Up:", paste0(up5$gene, "(", round(up5$logFC, 2), ")", collapse = ", "), "\n")
  cat("  Top5 Dn:", paste0(dn5$gene, "(", round(dn5$logFC, 2), ")", collapse = ", "), "\n")
  
  markers <- c("COL4A1", "SPARC", "VEGFA", "PPARGC1A", "CKMT2", "MSTN")
  mk <- out_df[out_df$gene %in% markers, ]
  cat("  Markers:", paste0(mk$gene, "=", round(mk$logFC, 2), "(P=", signif(mk$P.Value, 2), ")", collapse = "; "), "\n")
}

out <- capture.output(run_97084())
writeLines(out, "step1_GSE97084_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
