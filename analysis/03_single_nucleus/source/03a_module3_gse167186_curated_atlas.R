# ==============================================================================
# Module 3 - Step 1: 构建 GSE167186 健康成人单核图谱聚类 + 核验 GSE113165 配对
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(readxl)
  library(data.table)
  library(ggplot2)
  library(GEOquery)
  library(Biobase)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

set.seed(42)
sn_dir <- "./sc_ref/GSE167186"
raw_sn_dir <- file.path(sn_dir, "raw")
dir.create("./figures", showWarnings = FALSE)

# 1. 解析 GSE167186 元数据，筛选健康青年供体 (YouHM*)
meta_raw <- as.data.frame(readxl::read_excel(file.path(sn_dir, "GSE167186_SimplifiedMetadataSheet.xlsx"), skip = 1))
colnames(meta_raw) <- c("SampleName", "GSM", "Platform", "Layout", "RawFile")
meta_raw <- meta_raw[!is.na(meta_raw$GSM) & grepl("^GSM", meta_raw$GSM), ]
meta_raw$AgeGroup <- ifelse(grepl("^You", meta_raw$SampleName, ignore.case = TRUE), "Young", "Old")

young_meta <- meta_raw[meta_raw$AgeGroup == "Young", ]
message(sprintf("共识别出 %d 例健康青年供体 (Young) 和 %d 例老年供体 (Old)。",
                nrow(young_meta), sum(meta_raw$AgeGroup == "Old")))

# 2. 逐例读入健康青年供体 .h5，QC 过滤并均衡下采样（每例最多 4,000 核）
seu_list <- list()
donor_stats <- list()

for (i in seq_len(nrow(young_meta))) {
  gsm <- trimws(young_meta$GSM[i])
  sname <- trimws(young_meta$SampleName[i])
  h5_hit <- list.files(raw_sn_dir, pattern = paste0("^", gsm, ".*\\.h5$"), full.names = TRUE)
  if (length(h5_hit) == 0) next
  
  message(sprintf("[%d/%d] 读取 %s (%s)...", i, nrow(young_meta), sname, basename(h5_hit[1])))
  mat <- Seurat::Read10X_h5(h5_hit[1])
  if (is.list(mat)) mat <- mat[[1]]
  
  obj <- CreateSeuratObject(counts = mat, project = sname, min.cells = 3, min.features = 200)
  obj$donor <- sname
  obj$gsm <- gsm
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  n_raw <- ncol(obj)
  # snRNA-seq 标准 QC: 基因数 200-5000, 线粒体比例 < 5%
  obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 5000 & percent.mt < 5)
  n_qc <- ncol(obj)
  
  if (n_qc > 4000) {
    keep_cells <- sample(colnames(obj), 4000)
    obj <- subset(obj, cells = keep_cells)
  }
  seu_list[[sname]] <- obj
  donor_stats[[sname]] <- data.frame(Donor = sname, GSM = gsm, RawNuclei = n_raw,
                                     QCNuclei = n_qc, UsedNuclei = ncol(obj))
}

donor_df <- do.call(rbind, donor_stats)

# 3. 合并 Seurat 对象并执行标准降维聚类
message("正在合并并执行 Seurat 标准化、PCA 与聚类...")
seu <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list))
seu <- tryCatch(JoinLayers(seu), error = function(e) seu)

seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:20, verbose = FALSE)

saveRDS(seu, file.path(sn_dir, "GSE167186_young_clustered.rds"))

# 4. 计算各 Cluster 在核心 Marker 上的平均表达，生成诊断 DotPlot
marker_panel <- c(
  "MYH7", "TNNT1", "TPM3",           # Type I myofiber
  "MYH1", "MYH2", "TNNT3", "ACTN3",  # Type II myofiber
  "PAX7", "MYF5", "CALCR",           # Satellite cells
  "PDGFRA", "DCN", "LUM",            # FAPs / Fibroblasts
  "PECAM1", "VWF", "FLT1",           # Endothelial
  "RGS5", "ACTA2", "MYH11",          # Pericytes / SMCs
  "CD68", "C1QA", "MRC1", "PTPRC",   # Macrophages
  "CD3D", "CD3E", "NKG7",            # T / NK cells
  "MPZ", "S100B", "PLP1",            # Schwann / Nerve
  "ADIPOQ", "PLIN1", "MKX", "TNMD"   # Adipocytes / Tenocytes
)
marker_present <- intersect(marker_panel, rownames(seu))

p_dot <- DotPlot(seu, features = marker_present) +
  RotatedAxis() +
  labs(title = "GSE167186 Young Adult Muscle snRNA-seq: Cluster Marker Audit") +
  theme(axis.text.x = element_text(size = 8.5))
ggsave("./figures/Diag_Step3_1_ClusterMarkers.png", p_dot, width = 13, height = 6.5, dpi = 200, bg = "white")

# 提取每个 Cluster 的 Marker 平均 log-normalized 表达矩阵
expr_mat <- GetAssayData(seu, layer = "data")[marker_present, , drop = FALSE]
cl_vec <- as.character(Idents(seu))
cl_levels <- sort(unique(as.numeric(cl_vec)))
avg_cl <- sapply(as.character(cl_levels), function(cl) {
  Matrix::rowMeans(expr_mat[, cl_vec == cl, drop = FALSE])
})
avg_cl <- round(t(avg_cl), 2)
cl_counts <- as.numeric(table(factor(cl_vec, levels = as.character(cl_levels))))
avg_out <- cbind(Cluster = cl_levels, N_Nuclei = cl_counts, avg_cl)

# 5. 顺带核验 GSE113165 Bulk 样本配对与基因交集预估
gset_b <- getGEO("GSE113165", GSEMatrix = TRUE, getGPL = FALSE,
                 destdir = "./geo_cache", returnType = "ExpressionSet")
if (is.list(gset_b)) gset_b <- gset_b[[1]]
pd_b <- pData(gset_b)
pd_b$sample_id <- sub("_.*", "", pd_b$title)
pd_b$subject <- trimws(sub("subject:\\s*", "", pd_b$characteristics_ch1))
pd_b$time <- trimws(sub("time:\\s*", "", pd_b$characteristics_ch1.1))

dt_bulk <- fread("./geo_cache/GSE113165/GSE113165_counts.txt.gz")
bulk_cols <- colnames(dt_bulk)[-1]
matched_n <- sum(bulk_cols %in% pd_b$sample_id)

# Ensembl -> HGNC 映射并检查与 snRNA-seq 的交集基因数
ens_ids <- sub("\\..*$", "", dt_bulk[[1]])
sym_map <- mapIds(org.Hs.eg.db, keys = ens_ids, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
ov_genes <- length(intersect(na.omit(unique(sym_map)), rownames(seu)))

# 检查 20 个模块 2 靶点基因在 snRNA-seq 和 Bulk 中的覆盖情况
m2_targets <- c("RYR1", "PPARG", "PPARD", "VDR",
                "HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC5", "HDAC6",
                "RARA", "RARB", "RARG", "GSK3B", "IKBKB", "CHUK",
                "PTGS1", "PTGS2", "ESR1", "ESR2")
t_check <- data.frame(
  Gene = m2_targets,
  In_snRNA = m2_targets %in% rownames(seu),
  In_Bulk  = m2_targets %in% na.omit(unique(sym_map))
)

# 6. 输出审计报告
sink("./step3_1_cluster_audit.txt")
cat("================ Module 3 · Step 1 单核参考图谱与 Bulk 预检 ================\n")
cat("\n--- [1] GSE167186 全部供体清单 ---\n")
print(meta_raw[, c("SampleName", "GSM", "AgeGroup")])

cat("\n--- [2] 纳入的 Young 供体 QC 与抽样统计 ---\n")
print(donor_df, row.names = FALSE)
cat(sprintf("合并后总细胞核数: %d | 总基因数: %d | Cluster 数: %d\n",
            ncol(seu), nrow(seu), length(cl_levels)))

cat("\n--- [3] 各 Cluster 核心 Marker 平均表达 (log-normalized) ---\n")
options(width = 240)
print(as.data.frame(avg_out), row.names = FALSE)

cat("\n--- [4] GSE113165 Bulk 样本配对与基因交集审计 ---\n")
cat(sprintf("Bulk 样本列数: %d | 与 pData 匹配成功数: %d\n", length(bulk_cols), matched_n))
cat("Time 分组频数:\n")
print(table(pd_b$time))
cat(sprintf("有效配对受试者数 (同时有 pre & post): %d\n",
            sum(table(pd_b$subject) == 2)))
cat(sprintf("Bulk ∩ snRNA-seq 共有 HGNC 基因数: %d (验收门槛 >= 8,000)\n", ov_genes))

cat("\n--- [5] 模块 2 20 个核心药理靶点在 snRNA 与 Bulk 中的覆盖率 ---\n")
print(t_check, row.names = FALSE)
sink()

cat("Reference atlas preparation complete. Cluster annotations: ./step3_1_cluster_audit.txt\n")
