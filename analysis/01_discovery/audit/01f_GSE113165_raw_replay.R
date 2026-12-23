# Replay the archived GSE113165 DESeq2 analysis using local inputs and a separate output directory.
args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args)) args[1] else "."
dir.create("results",showWarnings=FALSE)
library(GEOquery)
library(DESeq2)
library(data.table)
library(AnnotationDbi)
library(org.Hs.eg.db)
dir.create("./deg_S3", showWarnings = FALSE)
run_113165 <- function() {
# 1. 读取表型并提取 hci_id、subject、group
g <- GEOquery::getGEO(filename=file.path(root,"geo_cache","GSE113165_series_matrix.txt.gz"), getGPL=FALSE, returnType="ExpressionSet")
pd <- pData(g)
meta <- data.frame(
gsm     = pd$geo_accession,
hci_id  = trimws(sub("^hci_id:\\s*", "", as.character(pd$characteristics_ch1.6))),
subject = factor(trimws(sub("^subject:\\s*", "", as.character(pd$characteristics_ch1)))),
group   = factor(ifelse(grepl("pre", pd$characteristics_ch1.1, ignore.case = TRUE), "Pre", "Post"),
levels = c("Pre", "Post")),
stringsAsFactors = FALSE
)
# 2. 读取整数 RAW counts 并严格按 hci_id 对齐样本列顺序
cnt_dt <- fread(file.path(root,"geo_cache","GSE113165","GSE113165_counts.txt.gz"))
gene_ids <- cnt_dt[[1]]
cnt_mat <- as.matrix(cnt_dt[, -1, with = FALSE])
rownames(cnt_mat) <- gene_ids
common_ids <- intersect(meta$hci_id, colnames(cnt_mat))
cat("Matched samples by hci_id:", length(common_ids), "/", nrow(meta), "\n")
if (length(common_ids) != nrow(meta)) stop("Sample ID mismatch between pData and counts!")
meta <- meta[match(common_ids, meta$hci_id), ]
cnt_mat <- cnt_mat[, common_ids, drop = FALSE]
stopifnot(all(colnames(cnt_mat) == meta$hci_id))
rownames(meta) <- meta$hci_id
# 确认 28 对完整配对
tab <- table(meta$subject, meta$group)
stopifnot(all(tab[, "Pre"] == 1 & tab[, "Post"] == 1))
cat("Complete pairs verified:", nrow(tab), "pairs (", ncol(cnt_mat), "samples)\n")
# 3. 过滤极低表达基因（至少 10 个样本 count >= 10）
keep_gene <- rowSums(cnt_mat >= 10) >= 10
cnt_mat <- cnt_mat[keep_gene, ]
cat("Genes after low-count filter:", nrow(cnt_mat), "\n")
# 4. 配对 DESeq2 (~ subject + group)，严格 Post vs Pre
dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = meta, design = ~ subject + group)
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "Post", "Pre"))
res_df <- as.data.frame(res)
res_df$ensembl <- rownames(res_df)
# 5. Ensembl ID -> 官方 Gene Symbol（同 Symbol 保留平均表达量 baseMean 最高者）
res_df$gene <- mapIds(org.Hs.eg.db, keys = res_df$ensembl,
keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
res_df <- res_df[!is.na(res_df$gene) & nzchar(res_df$gene) & !is.na(res_df$pvalue), ]
res_df <- res_df[order(res_df$gene, -res_df$baseMean), ]
res_df <- res_df[!duplicated(res_df$gene), ]
res_df <- res_df[order(res_df$pvalue), ]
# 统一列格式，与芯片结果完全一致
out_df <- data.frame(
gene      = res_df$gene,
logFC     = res_df$log2FoldChange,
AveExpr   = log2(res_df$baseMean + 1),
t         = res_df$stat,
P.Value   = res_df$pvalue,
adj.P.Val = res_df$padj,
stringsAsFactors = FALSE
)
fwrite(out_df, file.path("deg_S3", "GSE113165_full.tsv"), sep = "\t")
deg <- subset(out_df, !is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) > 0.58)
fwrite(deg, file.path("deg_S3", "GSE113165_deg.tsv"), sep = "\t")
# 6. 打印审计信息
cat("\n==================================================\n")
cat("GSE113165 (DESeq2) | Pairs:", nrow(tab), "| Mapped Genes:", nrow(out_df), "\n")
cat("DEGs (FDR<0.05 & |logFC|>0.58):", nrow(deg),
"(Up:", sum(deg$logFC > 0), ", Down:", sum(deg$logFC < 0), ")\n")
cat("DEGs (FDR<0.05, any FC):", sum(out_df$adj.P.Val < 0.05, na.rm = TRUE),
"| Raw P<0.05:", sum(out_df$P.Value < 0.05, na.rm = TRUE), "\n")
up8 <- head(out_df[out_df$logFC > 0, ], 8)
dn8 <- head(out_df[out_df$logFC < 0, ], 8)
cat("Top 8 Up  :", paste0(up8$gene, "(", round(up8$logFC, 2), ")", collapse = ", "), "\n")
cat("Top 8 Down:", paste0(dn8$gene, "(", round(dn8$logFC, 2), ")", collapse = ", "), "\n")
markers <- c("PPARGC1A", "CKMT2", "PDK4", "FBXO32", "TRIM63", "CDKN1A", "GADD45A")
mk <- out_df[out_df$gene %in% markers, c("gene", "logFC", "P.Value", "adj.P.Val")]
cat("Markers check (Post vs Pre):\n")
print(mk, row.names = FALSE)
}
out <- capture.output(run_113165())
writeLines(out, "step1_GSE113165_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
replay<-fread("deg_S3/GSE113165_full.tsv")
archive<-fread(file.path(root,"deg_S3","GSE113165_full.tsv"))
z<-merge(replay,archive,by="gene",suffixes=c("_replay","_archive"))
s<-data.table(replay_n=nrow(replay),archive_n=nrow(archive),shared=nrow(z),max_abs_logFC_diff=max(abs(z$logFC_replay-z$logFC_archive),na.rm=TRUE),max_abs_P_diff=max(abs(z$P.Value_replay-z$P.Value_archive),na.rm=TRUE),max_abs_FDR_diff=max(abs(z$adj.P.Val_replay-z$adj.P.Val_archive),na.rm=TRUE),replay_FDR05=sum(replay$adj.P.Val<.05,na.rm=TRUE),archive_FDR05=sum(archive$adj.P.Val<.05,na.rm=TRUE))
fwrite(s,"results/GSE113165_raw_replay.tsv",sep="\t");print(s)
capture.output(sessionInfo(),file="results/GSE113165_sessionInfo.txt")

