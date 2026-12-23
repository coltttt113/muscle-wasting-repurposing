if (!requireNamespace("RobustRankAggreg", quietly = TRUE)) {
install.packages("RobustRankAggreg")
}
library(data.table)
library(RobustRankAggreg)
dir.create("./signatures", showWarnings = FALSE)
# 1. 读取 deg_S3 下的 6 套全基因结果并统一大写基因名
files <- list.files("./deg_S3", pattern = "_full\\.tsv$", full.names = TRUE)
names(files) <- sub("_full\\.tsv$", "", basename(files))
cat("读取到 S3 数据集共", length(files), "套:", paste(names(files), collapse = ", "), "\n")
full_list <- lapply(files, function(f) {
d <- fread(f)
d[, gene := toupper(trimws(as.character(gene)))]
d <- d[!is.na(gene) & nzchar(gene) & !is.na(logFC) & !is.na(P.Value)]
setorder(d, P.Value)
d <- d[!duplicated(gene)]
d
})
# 2. 跨数据集方向投票与显著性统计
all_dt <- rbindlist(full_list, idcol = "dataset")
summary_dt <- all_dt[, .(
n_present    = .N,
n_up         = sum(logFC > 0),
n_dn         = sum(logFC < 0),
n_up_p05     = sum(logFC > 0 & P.Value < 0.05),
n_dn_p05     = sum(logFC < 0 & P.Value < 0.05),
n_up_fdr05   = sum(logFC > 0 & !is.na(adj.P.Val) & adj.P.Val < 0.05),
n_dn_fdr05   = sum(logFC < 0 & !is.na(adj.P.Val) & adj.P.Val < 0.05),
mean_logFC   = mean(logFC, na.rm = TRUE),
median_logFC = median(logFC, na.rm = TRUE)
), by = gene]
summary_dt[, `:=`(
up_prop = n_up / n_present,
dn_prop = n_dn / n_present
)]
# 3. RobustRankAggreg (RRA) 全基因排序（按 P 值从小到大）
glist_up <- lapply(full_list, function(d) d[logFC > 0][order(P.Value)]$gene)
glist_dn <- lapply(full_list, function(d) d[logFC < 0][order(P.Value)]$gene)
rra_up <- aggregateRanks(glist = glist_up, method = "RRA")
rra_dn <- aggregateRanks(glist = glist_dn, method = "RRA")
setDT(rra_up); setnames(rra_up, c("gene", "RRA_up_score"))
setDT(rra_dn); setnames(rra_dn, c("gene", "RRA_dn_score"))
res_dt <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE),
list(summary_dt, rra_up, rra_dn))
# 4. 筛选 S3 核心基因集（≥4 套检出、≥60% 同向、≥2 套 P<0.05，按 RRA 取 Top 150）
cand_up <- res_dt[n_present >= 4 & up_prop >= 0.60 & n_up_p05 >= 2 & !is.na(RRA_up_score)][
order(RRA_up_score, -mean_logFC)
]
cand_dn <- res_dt[n_present >= 4 & dn_prop >= 0.60 & n_dn_p05 >= 2 & !is.na(RRA_dn_score)][
order(RRA_dn_score, mean_logFC)
]
sig_up <- head(cand_up$gene, 150)
sig_dn <- head(cand_dn$gene, 150)
# 5. 保存 CMap Query 文件与完整明细表
writeLines(sig_up, "./signatures/signature_S3_up.txt")
writeLines(sig_dn, "./signatures/signature_S3_down.txt")
fwrite(res_dt, "./signatures/S3_meta_full_table.tsv", sep = "\t")
fwrite(head(cand_up, 150), "./signatures/S3_top150_up_detail.tsv", sep = "\t")
fwrite(head(cand_dn, 150), "./signatures/S3_top150_down_detail.tsv", sep = "\t")
# 6. 生成审计报告
run_audit <- function() {
cat("================== S3 Step 2 整合审计 ==================\n")
cat("纳入数据集 (", length(full_list), "套):", paste(names(full_list), collapse = ", "), "\n")
cat("满足一致性标准的候选池: Up =", nrow(cand_up), "| Down =", nrow(cand_dn), "\n")
cat("最终输出 CMap Query: Up =", length(sig_up), "| Down =", length(sig_dn), "\n")
cat("候选池内 RRA < 0.05 基因数: Up =", sum(cand_up$RRA_up_score < 0.05),
"| Down =", sum(cand_dn$RRA_dn_score < 0.05), "\n\n")
cat("--- Top 20 S3 Up (废用萎缩上调) ---\n")
print(head(cand_up[, .(gene, n_present, n_up, n_up_p05,
mean_logFC = round(mean_logFC, 2),
RRA = signif(RRA_up_score, 3))], 20))
cat("\n--- Top 20 S3 Down (废用萎缩下调) ---\n")
print(head(cand_dn[, .(gene, n_present, n_dn, n_dn_p05,
mean_logFC = round(mean_logFC, 2),
RRA = signif(RRA_dn_score, 3))], 20))
cat("\n--- 经典废用萎缩标志基因在 S3 整合结果中的表现 ---\n")
markers <- c("PPARGC1A", "CKMT2", "PDK4", "FBXO32", "TRIM63", "CDKN1A", "GADD45A", "MSTN", "CSRP3")
mk <- res_dt[gene %in% markers, .(gene, n_present, n_up, n_dn, n_up_p05, n_dn_p05,
mean_logFC = round(mean_logFC, 2),
RRA_up = signif(RRA_up_score, 3),
RRA_dn = signif(RRA_dn_score, 3))]
print(mk[order(mean_logFC)])
}
out <- capture.output(run_audit())
writeLines(out, "step2_S3_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
