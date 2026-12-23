# ==============================================================================
# Module 3 - Step 2 & 3: MuSiC + NNLS 去卷积、配对差异分析与 20 靶点可达性门控
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(MuSiC)
  library(Matrix)
  library(data.table)
  library(GEOquery)
  library(Biobase)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

dir.create("./module3_results", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. 载入 Step 1 单核对象并赋予定稿细胞类型标签
# ------------------------------------------------------------------------------
seu <- readRDS("./sc_ref/GSE167186/GSE167186_young_clustered.rds")

cl_map <- c(
  "0"  = "Type_II_Myofiber",
  "1"  = "Type_II_Myofiber",
  "4"  = "Type_II_Myofiber",
  "2"  = "Type_I_Myofiber",
  "3"  = "Type_I_Myofiber",
  "14" = "Type_I_Myofiber",
  "5"  = "FAPs",
  "6"  = "Endothelial",
  "8"  = "Satellite_Cells",
  "9"  = "Pericytes_SMCs",
  "11" = "Immune_Cells"
)

cl_char <- as.character(Idents(seu))
seu$cell_type <- unname(cl_map[cl_char])
seu_ref <- subset(seu, cells = colnames(seu)[!is.na(seu$cell_type)])

ct_order <- c("Type_I_Myofiber", "Type_II_Myofiber", "Satellite_Cells",
              "FAPs", "Endothelial", "Pericytes_SMCs", "Immune_Cells")
seu_ref$cell_type <- factor(seu_ref$cell_type, levels = ct_order)
saveRDS(seu_ref, "./sc_ref/GSE167186/sc_ref_annotated.rds")

# 构建 SingleCellExperiment 供 MuSiC 1.0.0 使用
sc_counts <- GetAssayData(seu_ref, layer = "counts")
sc_sce <- SingleCellExperiment(
  assays  = list(counts = as.matrix(sc_counts)),
  colData = data.frame(
    cell_type = as.character(seu_ref$cell_type),
    donor     = as.character(seu_ref$donor),
    row.names = colnames(seu_ref)
  )
)

# ------------------------------------------------------------------------------
# 2. 准备 GSE113165 原始线性尺度 Bulk 矩阵 (Ensembl -> HGNC 合并求和)
# ------------------------------------------------------------------------------
gset_b <- getGEO("GSE113165", GSEMatrix = TRUE, getGPL = FALSE,
                 destdir = "./geo_cache", returnType = "ExpressionSet")
if (is.list(gset_b)) gset_b <- gset_b[[1]]
pd_b <- pData(gset_b)
pd_b$sample_id <- sub("_.*", "", pd_b$title)
pd_b$subject   <- trimws(sub("subject:\\s*", "", pd_b$characteristics_ch1))
pd_b$time      <- trimws(sub("time:\\s*", "", pd_b$characteristics_ch1.1))
pd_b$group     <- ifelse(grepl("post", pd_b$time, ignore.case = TRUE), "Disuse_Post", "Baseline_Pre")
pd_b$age_grp   <- trimws(sub("age:\\s*", "", pd_b$characteristics_ch1.2))

dt_bulk <- fread("./geo_cache/GSE113165/GSE113165_counts.txt.gz")
ens_ids <- sub("\\..*$", "", dt_bulk[[1]])
sym_map <- mapIds(org.Hs.eg.db, keys = ens_ids, column = "SYMBOL",
                  keytype = "ENSEMBL", multiVals = "first")
dt_bulk[, symbol := unname(sym_map)]
dt_bulk <- dt_bulk[!is.na(symbol) & symbol != ""]

sample_cols <- setdiff(colnames(dt_bulk), c("geneid", "symbol"))
dt_agg <- dt_bulk[, lapply(.SD, sum), by = symbol, .SDcols = sample_cols]

bulk_mtx <- as.matrix(dt_agg[, -1, with = FALSE])
rownames(bulk_mtx) <- dt_agg$symbol
# 按 pd_b$sample_id 对齐列顺序
common_samps <- intersect(pd_b$sample_id, colnames(bulk_mtx))
pd_b <- pd_b[match(common_samps, pd_b$sample_id), ]
bulk_mtx <- bulk_mtx[, common_samps, drop = FALSE]

# 计算 Bulk CPM 备用 (靶点表达可达性评估)
lib_sizes <- colSums(bulk_mtx)
bulk_cpm <- sweep(bulk_mtx, 2, lib_sizes / 1e6, "/")

# ------------------------------------------------------------------------------
# 3. 运行 MuSiC (主方法) + NNLS (内置独立对照方法) 去卷积
# ------------------------------------------------------------------------------
message("正在运行 MuSiC::music_prop (同步计算 MuSiC 与 NNLS)...")
est <- MuSiC::music_prop(
  bulk.mtx  = bulk_mtx,
  sc.sce    = sc_sce,
  clusters  = "cell_type",
  samples   = "donor",
  select.ct = ct_order,
  verbose   = TRUE
)

prop_music <- as.data.frame(est$Est.prop.weighted)[, ct_order, drop = FALSE]
prop_nnls  <- as.data.frame(est$Est.prop.allgene)[, ct_order, drop = FALSE]

# 保存去卷积比例表
prop_export <- cbind(
  sample_id = rownames(prop_music),
  subject   = pd_b$subject,
  group     = pd_b$group,
  age_grp   = pd_b$age_grp,
  round(prop_music, 5)
)
fwrite(prop_export, "./module3_results/module3_deconv_proportions.tsv", sep = "\t")

# 跨方法一致性检验 (MuSiC vs NNLS)
overall_rho <- cor(as.numeric(as.matrix(prop_music)),
                   as.numeric(as.matrix(prop_nnls)), method = "spearman")
ct_cor <- sapply(ct_order, function(ct) {
  if (sd(prop_music[[ct]]) == 0 || sd(prop_nnls[[ct]]) == 0) return(NA_real_)
  cor(prop_music[[ct]], prop_nnls[[ct]], method = "spearman")
})

# ------------------------------------------------------------------------------
# 4. Q1: 配对 Wilcoxon 检验 + BH-FDR + 效应量 (Mean Diff & Paired Cohen's d)
# ------------------------------------------------------------------------------
paired_subjs <- names(which(table(pd_b$subject) == 2))
diff_list <- lapply(ct_order, function(ct) {
  pre_vals <- sapply(paired_subjs, function(s) {
    idx <- which(pd_b$subject == s & pd_b$group == "Baseline_Pre")
    prop_music[idx, ct]
  })
  post_vals <- sapply(paired_subjs, function(s) {
    idx <- which(pd_b$subject == s & pd_b$group == "Disuse_Post")
    prop_music[idx, ct]
  })
  d_vec <- post_vals - pre_vals
  wt <- suppressWarnings(wilcox.test(post_vals, pre_vals, paired = TRUE))
  cohens_d <- if (sd(d_vec) > 0) mean(d_vec) / sd(d_vec) else 0
  data.table(
    Cell_Type     = ct,
    Pre_Mean      = round(mean(pre_vals), 4),
    Post_Mean     = round(mean(post_vals), 4),
    Mean_Diff     = round(mean(d_vec), 4),
    Median_Diff   = round(median(d_vec), 4),
    Cohens_d      = round(cohens_d, 3),
    P_value       = wt$p.value,
    NNLS_Spearman = round(ct_cor[ct], 3)
  )
})
diff_dt <- rbindlist(diff_list)
diff_dt[, FDR := p.adjust(P_value, method = "BH")]
diff_dt[, Sig := ifelse(FDR < 0.001, "***", ifelse(FDR < 0.01, "**", ifelse(FDR < 0.05, "*", "ns")))]
fwrite(diff_dt, "./module3_results/module3_celltype_diff.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 5. Q2 & Q3: 模块 2 20 个核心药理靶点单细胞定位 + Tau 特异性 + 表达可达性门控
# ------------------------------------------------------------------------------
target_drug_map <- data.table(
  Gene = c("RARA", "RARB", "RARG", "GSK3B",
           "HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC5", "HDAC6",
           "RYR1", "PTGS1", "PTGS2", "ESR1", "ESR2",
           "PPARG", "VDR", "IKBKB", "CHUK", "PPARD"),
  Drugs = c(
    "tretinoin", "tretinoin", "tretinoin", "kenpaullone; SB-216763",
    "vorinostat", "vorinostat", "vorinostat", "vorinostat", "vorinostat", "vorinostat",
    "dantrolene", "diclofenac", "diclofenac", "genistein", "genistein",
    "pioglitazone; genistein", "calcitriol; maxacalcitol", "BMS-345541", "BMS-345541", "GW-501516 (PosCtrl)"
  )
)

data_norm <- GetAssayData(seu_ref, layer = "data")[target_drug_map$Gene, , drop = FALSE]
ct_vec <- as.character(seu_ref$cell_type)

loc_rows <- list()
for (g in target_drug_map$Gene) {
  vals <- as.numeric(data_norm[g, ])
  for (ct in ct_order) {
    sub_v <- vals[ct_vec == ct]
    loc_rows[[length(loc_rows) + 1]] <- data.table(
      Gene      = g,
      Cell_Type = ct,
      Mean_Expr = mean(sub_v),
      Pct_Exp   = mean(sub_v > 0) * 100
    )
  }
}
loc_dt <- rbindlist(loc_rows)
fwrite(loc_dt, "./module3_results/module3_target_cell_localization.tsv", sep = "\t")

# 计算每个靶点的 Tau 特异性指数、Bulk CPM、Bulk 萎缩变化及 Q3 门控状态
gate_list <- lapply(seq_len(nrow(target_drug_map)), function(i) {
  g <- target_drug_map$Gene[i]
  sub_loc <- loc_dt[Gene == g]
  expr_v <- sub_loc$Mean_Expr
  max_e <- max(expr_v)
  tau <- if (max_e > 0) sum(1 - expr_v / max_e) / (length(expr_v) - 1) else NA_real_
  top_idx <- which.max(sub_loc$Pct_Exp)
  dom_ct  <- sub_loc$Cell_Type[top_idx]
  max_pct <- sub_loc$Pct_Exp[top_idx]
  all_pct <- mean(as.numeric(data_norm[g, ]) > 0) * 100
  
  # Bulk 表达与配对变化
  b_cpm_all <- bulk_cpm[g, ]
  b_mean_cpm <- mean(b_cpm_all)
  pre_b  <- sapply(paired_subjs, function(s) bulk_cpm[g, pd_b$subject == s & pd_b$group == "Baseline_Pre"])
  post_b <- sapply(paired_subjs, function(s) bulk_cpm[g, pd_b$subject == s & pd_b$group == "Disuse_Post"])
  b_lfc  <- log2((mean(post_b) + 0.1) / (mean(pre_b) + 0.1))
  b_p    <- suppressWarnings(wilcox.test(post_b, pre_b, paired = TRUE)$p.value)
  
  # Q3 表达可达性门控判定 (明确区分进入模块4对接 vs 剔除)
  tier <- if (max_pct >= 10 && b_mean_cpm >= 1) {
    "PASS_High_Accessible"
  } else if ((max_pct >= 5 || all_pct >= 2) && b_mean_cpm >= 0.5) {
    "PASS_Moderate_Restricted"
  } else {
    "EXCLUDE_Low_Absent"
  }
  
  data.table(
    Gene          = g,
    Drugs         = target_drug_map$Drugs[i],
    Dominant_CT   = dom_ct,
    Max_CT_Pct    = round(max_pct, 1),
    Max_CT_Expr   = round(max_e, 3),
    Overall_Pct   = round(all_pct, 1),
    Tau_Index     = round(tau, 3),
    Bulk_Mean_CPM = round(b_mean_cpm, 2),
    Bulk_Disuse_LFC = round(b_lfc, 3),
    Bulk_Paired_P = signif(b_p, 3),
    Module4_Gate  = tier
  )
})
gate_dt <- rbindlist(gate_list)
setorder(gate_dt, Module4_Gate, -Max_CT_Pct)
fwrite(gate_dt, "./module3_results/module3_drugability_filter.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 6. 输出完整审计日志 ./step3_2_audit.txt
# ------------------------------------------------------------------------------
sink("./step3_2_audit.txt")
cat("================ Module 3 · Step 2 & 3 完整定量审计 ================\n")
cat("\n--- [1] 单核参考图谱 (7 类细胞 × 6 位健康青年供体) 分布 ---\n")
print(table(seu_ref$cell_type, seu_ref$donor))

cat("\n--- [2] 去卷积质量验收指标 ---\n")
cat(sprintf("Bulk ∩ snRNA-seq 共有基因数: %d\n", length(intersect(rownames(bulk_mtx), rownames(sc_sce)))))
cat(sprintf("MuSiC 行和范围: %.6f ~ %.6f (偏差 < 0.05 达标)\n", min(rowSums(prop_music)), max(rowSums(prop_music))))
cat(sprintf("NNLS  行和范围: %.6f ~ %.6f\n", min(rowSums(prop_nnls)), max(rowSums(prop_nnls))))
cat(sprintf("跨方法全局 Spearman 相关 (MuSiC vs NNLS): rho = %.4f\n", overall_rho))

cat("\n--- [3] Q1: GSE113165 (28 对卧床萎缩) 细胞比例变化统计 (MuSiC) ---\n")
options(width = 220)
print(diff_dt, row.names = FALSE)

cat("\n--- [4] Q2 & Q3: 20 个模块 2 靶点单细胞定位与模块 4 分子对接门控表 ---\n")
print(gate_dt, row.names = FALSE)
cat("\n门控汇总频数:\n")
print(table(gate_dt$Module4_Gate))
sink()

cat("Deconvolution and transcript detection complete. Summary: ./step3_2_audit.txt\n")
