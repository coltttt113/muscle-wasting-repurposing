suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(dplyr)
})

sink("step6_c_tier_audit.txt", split = TRUE)
cat("=== STEP 6 C-TIER AUDIT STARTED ===\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

core_targets <- c("RYR1", "HDAC4", "HDAC6", "HDAC3", "HDAC2", "HDAC1",
                  "HDAC5", "GSK3B", "IKBKB", "CHUK", "ESR1", "PPARG",
                  "RARG", "RARA", "PPARD")

# -----------------------------------------------------------------------------
# PART A: 独立外部队列 GSE1428 (年轻 vs 老年股外侧肌, 与模块1零重叠)
# -----------------------------------------------------------------------------
cat("--- PART A: GSE1428 Independent Human Vastus Lateralis Aging Cohort ---\n")
tryCatch({
  gse1428 <- getGEO("GSE1428", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
  expr <- exprs(gse1428)
  if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)
  pd <- pData(gse1428)
  fd <- fData(gse1428)
  
  txt <- apply(pd[, intersect(c("title", "source_name_ch1", "characteristics_ch1"), colnames(pd)), drop = FALSE],
               1, paste, collapse = " ")
  grp <- ifelse(grepl("old|elderly|70|71|72|73|74|75|76|77|78|79|80", txt, ignore.case = TRUE), "Old",
                ifelse(grepl("young|19|20|21|22|23|24|25", txt, ignore.case = TRUE), "Young", NA))
  keep <- !is.na(grp)
  cat("GSE1428 group counts:\n")
  print(table(grp[keep]))
  
  sym_col <- grep("Gene Symbol|SYMBOL", colnames(fd), ignore.case = TRUE, value = TRUE)[1]
  syms <- sapply(strsplit(as.character(fd[[sym_col]]), " /// |;"), `[`, 1)
  valid <- !is.na(syms) & syms != ""
  expr_sub <- expr[valid, keep, drop = FALSE]
  syms_sub <- syms[valid]
  ord <- order(rowMeans(expr_sub, na.rm = TRUE), decreasing = TRUE)
  expr_sub <- expr_sub[ord, , drop = FALSE]
  syms_sub <- syms_sub[ord]
  dedup <- !duplicated(syms_sub)
  expr_gene <- expr_sub[dedup, , drop = FALSE]
  rownames(expr_gene) <- syms_sub[dedup]
  
  design <- model.matrix(~ factor(grp[keep], levels = c("Young", "Old")))
  fit <- eBayes(lmFit(expr_gene, design))
  tt <- topTable(fit, coef = 2, number = Inf, confint = TRUE)
  tt$Gene <- rownames(tt)
  
  cat("\nCore 15 Accessible Targets in GSE1428 (Old vs Young, log2FC & 95% CI):\n")
  print(tt %>% filter(Gene %in% core_targets) %>%
          select(Gene, logFC, CI.L, CI.R, t, P.Value, adj.P.Val) %>%
          arrange(P.Value), row.names = FALSE)
  
  # 读取你本地 ./signatures/ 里的 S3 上下调基因列表（自动取第一列基因名）
  read_sig <- function(pat) {
    f <- list.files("./signatures", pattern = pat, full.names = TRUE)[1]
    if (is.na(f)) return(character(0))
    df <- tryCatch(read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(df) && ncol(df) >= 1) unique(as.character(df[[1]])) else character(0)
  }
  s3_up_g <- read_sig("S3.*up")
  s3_dn_g <- read_sig("S3.*dn|S3.*down")
  if (length(s3_up_g) > 10 && length(s3_dn_g) > 10) {
    m_up <- tt %>% filter(Gene %in% s3_up_g)
    m_dn <- tt %>% filter(Gene %in% s3_dn_g)
    conc_up <- mean(m_up$logFC > 0) * 100
    conc_dn <- mean(m_dn$logFC < 0) * 100
    conc_all <- (sum(m_up$logFC > 0) + sum(m_dn$logFC < 0)) / (nrow(m_up) + nrow(m_dn)) * 100
    cat(sprintf("\nGSE1428 S3 Directional Concordance: Overall=%.1f%% (Up=%.1f%% [n=%d], Dn=%.1f%% [n=%d])\n",
                conc_all, conc_up, nrow(m_up), conc_dn, nrow(m_dn)))
  }
}, error = function(e) cat("GSE1428 error:", conditionMessage(e), "\n"))

# -----------------------------------------------------------------------------
# PART B: GSE113165 去卷积 Marker 基因相关性自查 (P0-5)
# -----------------------------------------------------------------------------
cat("\n--- PART B: Workspace Deconvolution Objects & Marker Audit (P0-5) ---\n")
cat("Local files matching music/deconv/113165:\n")
print(list.files(".", pattern = "music|deconv|113165", ignore.case = TRUE, recursive = TRUE))

markers <- list(
  Type_I_Myofiber  = c("MYH7", "TNNT1", "TNNC1", "MYL3", "ATP2A2"),
  Type_II_Myofiber = c("MYH2", "MYH1", "TNNT3", "TNNC2", "ATP2A1"),
  Endothelial      = c("PECAM1", "VWF", "CDH5", "KDR", "CLDN5"),
  FAPs             = c("PDGFRA", "DCN", "COL1A1", "COL3A1", "LUM"),
  Satellite_Cells  = c("PAX7", "MYF5", "VCAM1", "NCAM1"),
  Immune_Cells     = c("PTPRC", "CD68", "CD163", "LYZ", "C1QA")
)

# 自动寻找内存中的 MuSiC 比例矩阵与 GSE113165 表达矩阵
prop_candidates <- ls(envir = .GlobalEnv)[sapply(ls(envir = .GlobalEnv), function(x) {
  obj <- get(x, envir = .GlobalEnv)
  (is.matrix(obj) || is.data.frame(obj)) && any(grepl("Type_I|Endothelial", colnames(obj), ignore.case = TRUE))
})]
expr_candidates <- ls(envir = .GlobalEnv)[sapply(ls(envir = .GlobalEnv), function(x) {
  obj <- get(x, envir = .GlobalEnv)
  (is.matrix(obj) || is.data.frame(obj)) && nrow(obj) > 5000 && ncol(obj) == 56
})]
cat("Detected prop matrices:", paste(prop_candidates, collapse = ", "), "\n")
cat("Detected 56-sample expr matrices:", paste(expr_candidates, collapse = ", "), "\n")

if (length(prop_candidates) > 0 && length(expr_candidates) > 0) {
  pm <- as.matrix(get(prop_candidates[1], envir = .GlobalEnv))
  em <- as.matrix(get(expr_candidates[1], envir = .GlobalEnv))
  common_s <- intersect(rownames(pm), colnames(em))
  cat("Matched samples:", length(common_s), "\n")
  if (length(common_s) >= 20) {
    for (ct in names(markers)) {
      ct_col <- grep(gsub("_", ".*", ct), colnames(pm), ignore.case = TRUE, value = TRUE)[1]
      g_avail <- intersect(markers[[ct]], rownames(em))
      if (!is.na(ct_col) && length(g_avail) >= 2) {
        m_score <- colMeans(log2(em[g_avail, common_s, drop = FALSE] + 1), na.rm = TRUE)
        tst <- cor.test(pm[common_s, ct_col], m_score, method = "spearman")
        cat(sprintf("  %-18s (%s) | Markers (%d): %-28s | rho = %+.3f (P = %.2e)\n",
                    ct, ct_col, length(g_avail), paste(g_avail, collapse = ","), tst$estimate, tst$p.value))
      }
    }
  }
}
cat("\n=== STEP 6 C-TIER AUDIT COMPLETED ===\n")
sink()
cat("Step 6 完成！请把 ./step6_c_tier_audit.txt 发给我。\n")
