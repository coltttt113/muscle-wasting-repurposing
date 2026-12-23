# ==============================================================================
# Module 5 · Step 1: 外部独立队列 (GSE111016 / GSE111006 / GSE111010) 表达复现
# ==============================================================================
suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(pROC); library(GSVA)
  library(data.table); library(org.Hs.eg.db); library(AnnotationDbi)
})

dir.create("./module5_results", showWarnings = FALSE)
dir.create("./geo_cache/module5_ext", recursive = TRUE, showWarnings = FALSE)

# 1. 自动读取模块 1 特征基因 (S3 废用萎缩 & S1 慢性训练)
sig_files <- list.files("./signatures", full.names = TRUE)
cat("检测到 ./signatures 文件:\n"); print(basename(sig_files))

read_sig <- function(pattern) {
  f <- grep(pattern, sig_files, value = TRUE, ignore.case = TRUE)
  if (length(f) == 0) return(character(0))
  dt <- fread(f[1])
  if (ncol(dt) == 1) return(unique(na.omit(as.character(dt[[1]]))))
  gcol <- intersect(c("Gene", "gene", "Symbol", "symbol", "HGNC", "V1"), names(dt))[1]
  if (is.na(gcol)) gcol <- names(dt)[1]
  unique(na.omit(as.character(dt[[gcol]])))
}

s3_up <- read_sig("S3.*up");   s3_dn <- read_sig("S3.*down|S3.*dn")
s1_up <- read_sig("S1.*up");   s1_dn <- read_sig("S1.*down|S1.*dn")

targets_15 <- c("RYR1","HDAC4","IKBKB","GSK3B","HDAC5","HDAC6","HDAC3","ESR1",
                "HDAC2","HDAC1","RARA","PPARG","RARG","PPARD","CHUK")

# 2. 兼容新旧版 GSVA 的 ssGSEA 封装
run_ssgsea <- function(mat, gset_list) {
  gset_list <- lapply(gset_list, function(g) intersect(g, rownames(mat)))
  gset_list <- gset_list[sapply(gset_list, length) >= 5]
  if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) {
    param <- GSVA::ssgseaParam(exprData = mat, geneSets = gset_list, normalize = TRUE)
    return(GSVA::gsva(param, verbose = FALSE))
  } else {
    return(GSVA::gsva(mat, gset_list, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE))
  }
}

# 3. 逐个下载并分析 3 套独立 RNA-seq 肌少症队列
cohorts <- list(
  GSE111016 = list(name = "Singapore (SSS)",     url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111016/suppl/GSE111016_lcpmy1_sss_forGEO.csv.gz"),
  GSE111006 = list(name = "Hertfordshire (HSS)", url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111006/suppl/GSE111006_lcpmy1_hss_forGEO.csv.gz"),
  GSE111010 = list(name = "Jamaica (JSS)",       url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111010/suppl/GSE111010_lcpmy1_jss_forGEO.csv.gz")
)

audit_lines <- c("================ Module 5 · Step 1 外部独立队列复现审计 ================",
                 sprintf("S3_up=%d | S3_dn=%d | S1_up=%d | S1_dn=%d",
                         length(s3_up), length(s3_dn), length(s1_up), length(s1_dn)))

for (gse in names(cohorts)) {
  info <- cohorts[[gse]]
  message("\n>>> 正在处理外部队列: ", gse, " (", info$name, ")")
  eset <- getGEO(gse, destdir = "./geo_cache/module5_ext", GSEMatrix = TRUE,
                 getGPL = FALSE, returnType = "ExpressionSet")[[1]]
  pd <- pData(eset)
  
  # 提取 sarcopenia status
  char_cols <- grep("characteristics_ch1", names(pd), value = TRUE)
  sarc_col <- char_cols[sapply(char_cols, function(cc) any(grepl("sarcopenia status", pd[[cc]], ignore.case = TRUE)))][1]
  grp_raw <- tolower(trimws(sub(".*:", "", pd[[sarc_col]])))
  grp <- factor(ifelse(grp_raw == "yes", "Sarcopenia", "Control"), levels = c("Control", "Sarcopenia"))
  
  # 下载官方 log2-CPM 矩阵
  dest_f <- file.path("./geo_cache/module5_ext", basename(info$url))
  if (!file.exists(dest_f)) download.file(info$url, dest_f, mode = "wb", quiet = TRUE)
  dt_expr <- fread(dest_f)
  gene_ids <- as.character(dt_expr[[1]])
  mat_raw <- as.matrix(dt_expr[, -1, with = FALSE])
  rownames(mat_raw) <- gene_ids
  
  # 样本对齐（按 title 中的样本序号或列顺序与 pData 对齐）
  if (ncol(mat_raw) == nrow(pd)) {
    # 尝试按数字编号匹配，否则核对 colnames 与 title
    t_num <- regmatches(pd$title, regexpr("[0-9]+", pd$title))
    c_num <- regmatches(colnames(mat_raw), regexpr("[0-9]+", colnames(mat_raw)))
    if (length(t_num) == nrow(pd) && length(c_num) == ncol(mat_raw) && setequal(t_num, c_num)) {
      mat_raw <- mat_raw[, match(t_num, c_num), drop = FALSE]
    }
    colnames(mat_raw) <- rownames(pd)
  }
  
  # Ensembl -> HGNC Symbol（多探针/转录本保留平均表达最高者）
  if (mean(grepl("^ENSG", rownames(mat_raw))) > 0.5) {
    ens_clean <- sub("\\..*", "", rownames(mat_raw))
    syms <- mapIds(org.Hs.eg.db, keys = ens_clean, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
    keep <- !is.na(syms) & syms != ""
    mat_k <- mat_raw[keep, , drop = FALSE]
    sym_k <- unname(syms[keep])
    ord <- order(rowMeans(mat_k, na.rm = TRUE), decreasing = TRUE)
    mat_k <- mat_k[ord, , drop = FALSE]; sym_k <- sym_k[ord]
    dedup <- !duplicated(sym_k)
    expr <- mat_k[dedup, , drop = FALSE]
    rownames(expr) <- sym_k[dedup]
  } else {
    expr <- mat_raw
  }
  
  # limma 组间差异 (Sarcopenia vs Control)
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(expr, design))
  tt <- topTable(fit, coef = "grpSarcopenia", number = Inf, sort.by = "P")
  tt$Gene <- rownames(tt)
  fwrite(tt, sprintf("./module5_results/%s_limma_all.tsv", gse), sep = "\t")
  
  # 方向一致率
  c_s3u <- intersect(s3_up, rownames(tt)); dir_s3u <- if (length(c_s3u)>0) mean(tt[c_s3u, "logFC"] > 0) else NA
  c_s3d <- intersect(s3_dn, rownames(tt)); dir_s3d <- if (length(c_s3d)>0) mean(tt[c_s3d, "logFC"] < 0) else NA
  dir_s3_all <- mean(c(tt[c_s3u, "logFC"] > 0, tt[c_s3d, "logFC"] < 0), na.rm = TRUE)
  
  # S1 慢性训练在肌少症中应呈反向（S1_up 下调、S1_dn 上调）
  c_s1u <- intersect(s1_up, rownames(tt)); dir_s1u_inv <- if (length(c_s1u)>0) mean(tt[c_s1u, "logFC"] < 0) else NA
  c_s1d <- intersect(s1_dn, rownames(tt)); dir_s1d_inv <- if (length(c_s1d)>0) mean(tt[c_s1d, "logFC"] > 0) else NA
  dir_s1_inv <- mean(c(tt[c_s1u, "logFC"] < 0, tt[c_s1d, "logFC"] > 0), na.rm = TRUE)
  
  # ssGSEA 复合打分 + ROC/AUC
  ss <- run_ssgsea(expr, list(S3_up = s3_up, S3_dn = s3_dn, S1_up = s1_up, S1_dn = s1_dn))
  score_s3 <- as.numeric(ss["S3_up", ] - ss["S3_dn", ])
  score_s1 <- as.numeric(ss["S1_dn", ] - ss["S1_up", ])
  roc_s3 <- roc(grp, score_s3, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
  roc_s1 <- roc(grp, score_s1, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
  ci_s3  <- as.numeric(ci.auc(roc_s3))
  ci_s1  <- as.numeric(ci.auc(roc_s1))
  
  # 15 个 A 级靶基因表
  t_sub <- tt[intersect(targets_15, rownames(tt)), c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  fwrite(t_sub, sprintf("./module5_results/%s_targets15.tsv", gse), sep = "\t")
  saveRDS(list(expr = expr, grp = grp, pd = pd, ss = ss, score_s3 = score_s3, score_s1 = score_s1),
          sprintf("./module5_results/%s_clean.rds", gse))
  
  audit_lines <- c(audit_lines,
                   sprintf("\n--- [%s · %s] Control=%d vs Sarcopenia=%d | 注释基因数=%d ---",
                           gse, info$name, sum(grp=="Control"), sum(grp=="Sarcopenia"), nrow(expr)),
                   sprintf("S3(萎缩) 方向一致率: 总=%.1f%% (Up=%.1f%% [n=%d], Down=%.1f%% [n=%d])",
                           100*dir_s3_all, 100*dir_s3u, length(c_s3u), 100*dir_s3d, length(c_s3d)),
                   sprintf("S1(训练反向) 方向一致率: 总=%.1f%% (Up下调=%.1f%% [n=%d], Down上调=%.1f%% [n=%d])",
                           100*dir_s1_inv, 100*dir_s1u_inv, length(c_s1u), 100*dir_s1d_inv, length(c_s1d)),
                   sprintf("ssGSEA ROC AUC: S3 = %.3f (95%%CI %.3f–%.3f) | S1_inv = %.3f (95%%CI %.3f–%.3f)",
                           as.numeric(auc(roc_s3)), ci_s3[1], ci_s3[3], as.numeric(auc(roc_s1)), ci_s1[1], ci_s1[3]),
                   "15 个 A 级靶基因差异 (按 P 值排序):",
                   capture.output(print(t_sub[order(t_sub$P.Value), ], row.names = FALSE))
  )
}

writeLines(audit_lines, "./step5_1_audit.txt")
cat("\nStep 5.1 完成！请把 ./step5_1_audit.txt 发给我审查。\n")
