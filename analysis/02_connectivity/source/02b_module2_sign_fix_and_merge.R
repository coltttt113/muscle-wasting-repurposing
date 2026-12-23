while (sink.number() > 0) sink()
library(data.table)

load_fixed <- function(prefix) {
  dt <- fread(sprintf("./cmap_results/%s_l1000_cp_5000.tsv", prefix))
  # 还原被错误翻转的 z_dn，重新计算真实 z_sum
  dt[, z_dn_true  := -z_dn]
  dt[, z_sum_true := z_up + z_dn_true]
  dt[, is_mimic   := (z_up > 0 & z_dn_true > 0)]
  dt[, is_rev     := (z_up < 0 & z_dn_true < 0)]
  dt
}

s1 <- load_fixed("S1")
s2 <- load_fixed("S2")
s3 <- load_fixed("S3")

agg_compound <- function(dt, tag) {
  dt_use <- dt[is_mimic == TRUE | is_rev == TRUE]
  out <- dt_use[, .(
    pert_name = pert_name[which.max(abs(z_sum_true))],
    max_m     = suppressWarnings(max(z_sum_true[is_mimic], na.rm = TRUE)),
    min_r     = suppressWarnings(min(z_sum_true[is_rev], na.rm = TRUE)),
    mean_z    = mean(z_sum_true, na.rm = TRUE),
    best_z    = z_sum_true[which.max(abs(z_sum_true))],
    n_m       = sum(is_mimic),
    n_r       = sum(is_rev),
    cells_m   = uniqueN(cell_line[is_mimic]),
    cells_r   = uniqueN(cell_line[is_rev])
  ), by = pert_key]
  out[!is.finite(max_m), max_m := NA_real_]
  out[!is.finite(min_r), min_r := NA_real_]
  setnames(out, old = c("max_m","min_r","mean_z","best_z","n_m","n_r","cells_m","cells_r"),
           new = paste0(tag, "_", c("mimic","rev","mean_z","best_z","n_m","n_r","cells_m","cells_r")))
  out
}

a1 <- agg_compound(s1, "S1")
a2 <- agg_compound(s2, "S2")
a3 <- agg_compound(s3, "S3")

name_map <- unique(rbindlist(list(
  a1[, .(pert_key, pert_name)],
  a2[, .(pert_key, pert_name)],
  a3[, .(pert_key, pert_name)]
)), by = "pert_key")

m_all <- Reduce(function(x, y) merge(x, y[, -"pert_name"], by = "pert_key", all = TRUE),
                list(a1, a2, a3))
m_all <- merge(name_map, m_all[, -"pert_name"], by = "pert_key")
fwrite(m_all, "./cmap_results/CMap_S1_S2_S3_merged_fixed.tsv", sep = "\t")

# 双路径交集：S1 正向模拟 (S1_mimic > 0) ∩ S3 负向逆转 (S3_rev < 0)
dual_all <- m_all[!is.na(S1_mimic) & !is.na(S3_rev)]
dual_all[, dual_score := S1_mimic - S3_rev]
dual_all[, net_consistent := (S1_mean_z > 0 & S3_mean_z < 0)]
setorder(dual_all, -dual_score)

dual_named <- dual_all[!grepl("^BRD-", pert_name, ignore.case = TRUE)]
dual_clean <- dual_named[net_consistent == TRUE & !is.na(S2_mimic)]
dual_multi <- dual_named[net_consistent == TRUE & (S1_cells_m >= 2 | S3_cells_r >= 2)]

m12 <- merge(a1, a2[, -"pert_name"], by = "pert_key")
cor12 <- cor.test(m12$S1_mean_z, m12$S2_mean_z, method = "spearman")
m13 <- merge(a1, a3[, -"pert_name"], by = "pert_key")
cor13 <- cor.test(m13$S1_mean_z, m13$S3_mean_z, method = "spearman")

sink("./cmap_final_deep_audit.txt")
cat("================== Module 2: SigCom LINCS sign harmonization (30,000 signatures) ==================\n")
cat("--- 方向基准校验 (与网页端 100% 对齐) ---\n")
cat(sprintf("  S1 triptolide max_mimic = %.2f (网页端 13.74)\n", a1[pert_key == "triptolide", S1_mimic]))
cat(sprintf("  S3 tretinoin  min_rev   = %.2f (网页端 -12.22)\n", a3[pert_key == "tretinoin", S3_rev]))

cat(sprintf("\n有效同向独立化合物数: S1=%d | S2=%d | S3=%d\n", nrow(a1), nrow(a2), nrow(a3)))
cat(sprintf("S1 vs S2 敏感性相关性 (n=%d 共有化合物): Spearman rho = %.3f, P = %.2e\n",
            nrow(m12), cor12$estimate, cor12$p.value))
cat(sprintf("S1 vs S3 跨层相关性   (n=%d 共有化合物): Spearman rho = %.3f, P = %.2e\n",
            nrow(m13), cor13$estimate, cor13$p.value))
cat(sprintf("双路径交集 (S1 Mimicker ∩ S3 Reverser): 总计 %d 个 (已命名 %d 个 | 净方向一致且 S2 复现 %d 个)\n",
            nrow(dual_all), nrow(dual_named), nrow(dual_clean)))

cat("\n--- Top 35 双路径 + 净方向一致 + S2 抗阻同步复现的已命名药物 ---\n")
print(head(dual_clean[, .(
  Drug = pert_name,
  S1_z = round(S1_mimic, 2),
  S2_z = round(S2_mimic, 2),
  S3_z = round(S3_rev, 2),
  Dual = round(dual_score, 2),
  S1_c = S1_cells_m,
  S2_c = S2_cells_m,
  S3_c = S3_cells_r
)], 35))

cat("\n--- Top 35 双路径 + 净方向一致 + 跨细胞系复现的已命名药物 (不限 S2) ---\n")
print(head(dual_multi[, .(
  Drug = pert_name,
  S1_z = round(S1_mimic, 2),
  S2_z = round(S2_mimic, 2),
  S3_z = round(S3_rev, 2),
  Dual = round(dual_score, 2),
  S1_c = S1_cells_m,
  S3_c = S3_cells_r
)], 35))
sink()
cat("Sign harmonization and merging complete. Summary: ./cmap_final_deep_audit.txt\n")
