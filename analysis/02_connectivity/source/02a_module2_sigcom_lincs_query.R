for (pkg in c("httr", "jsonlite", "data.table")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(httr)
library(jsonlite)
library(data.table)

dir.create("./cmap_results", showWarnings = FALSE)

METADATA_API <- "https://maayanlab.cloud/sigcom-lincs/metadata-api/"
DATA_API     <- "https://maayanlab.cloud/sigcom-lincs/data-api/api/v1/"

get_meta <- function(m, key) {
  v <- m[[key]]
  if (is.null(v) || length(v) == 0) NA_character_ else as.character(v)[1]
}

query_sigcom_deep <- function(prefix, limit_n = 5000, db = "l1000_cp") {
  up_genes <- toupper(trimws(readLines(sprintf("./cmap_queries/%s_up_150.txt", prefix))))
  dn_genes <- toupper(trimws(readLines(sprintf("./cmap_queries/%s_down_150.txt", prefix))))
  all_genes <- unique(c(up_genes, dn_genes))
  
  cat(sprintf("\n[%s] Step 1: 映射 %d 个基因到 SigCom UUID...\n", prefix, length(all_genes)))
  res_ent <- POST(
    paste0(METADATA_API, "entities/find"),
    body = toJSON(list(filter = list(
      where = list("meta.symbol" = list(inq = all_genes)),
      fields = c("id", "meta.symbol")
    )), auto_unbox = TRUE),
    content_type_json(), timeout(60)
  )
  stop_for_status(res_ent)
  ents <- content(res_ent, as = "parsed", simplifyVector = FALSE)
  
  up_uuids <- character(); dn_uuids <- character()
  for (e in ents) {
    sym <- toupper(get_meta(e$meta, "symbol"))
    if (sym %in% up_genes) up_uuids <- c(up_uuids, e$id)
    else if (sym %in% dn_genes) dn_uuids <- c(dn_uuids, e$id)
  }
  cat(sprintf("[%s] 命中实体: Up=%d, Down=%d\n", prefix, length(up_uuids), length(dn_uuids)))
  
  cat(sprintf("[%s] Step 2: 查询 %s (Top %d)...\n", prefix, db, limit_n))
  res_enr <- POST(
    paste0(DATA_API, "enrich/ranktwosided"),
    body = toJSON(list(
      up_entities = up_uuids,
      down_entities = dn_uuids,
      limit = limit_n,
      database = db
    ), auto_unbox = TRUE),
    content_type_json(), timeout(120)
  )
  stop_for_status(res_enr)
  enr_list <- content(res_enr, as = "parsed", simplifyVector = FALSE)$results
  
  scores_dt <- rbindlist(lapply(enr_list, function(x) {
    z_up <- as.numeric(x$`z-up`)
    z_dn <- -as.numeric(x$`z-down`)  # 按官方文档翻转 z-down 使 Mimicker 同正、Reverser 同负
    data.table(
      uuid     = as.character(x$uuid),
      z_up     = z_up,
      z_dn     = z_dn,
      z_sum    = z_up + z_dn,
      dir_up   = as.integer(x$`direction-up`),
      dir_dn   = -as.integer(x$`direction-down`),
      fdr_up   = as.numeric(x$`fdr-up`),
      fdr_dn   = as.numeric(x$`fdr-down`)
    )
  }))
  
  cat(sprintf("[%s] Step 3: 分批解析 %d 条签名元数据...\n", prefix, nrow(scores_dt)))
  uuids <- unique(scores_dt$uuid)
  chunks <- split(uuids, ceiling(seq_along(uuids) / 500))
  meta_list <- lapply(chunks, function(ch) {
    r <- POST(
      paste0(METADATA_API, "signatures/find"),
      body = toJSON(list(filter = list(
        where = list(id = list(inq = ch)),
        fields = c("id", "meta")
      )), auto_unbox = TRUE),
      content_type_json(), timeout(120)
    )
    stop_for_status(r)
    sigs <- content(r, as = "parsed", simplifyVector = FALSE)
    rbindlist(lapply(sigs, function(s) {
      m <- s$meta
      data.table(
        uuid      = as.character(s$id),
        pert_name = get_meta(m, "pert_name"),
        cell_line = get_meta(m, "cell_line"),
        pert_dose = get_meta(m, "pert_dose"),
        pert_time = get_meta(m, "pert_time"),
        tissue    = get_meta(m, "tissue")
      )
    }))
  })
  meta_dt <- rbindlist(meta_list, use.names = TRUE, fill = TRUE)
  full_dt <- merge(scores_dt, meta_dt, by = "uuid", all.x = TRUE)
  full_dt <- full_dt[!is.na(pert_name) & nzchar(pert_name)]
  full_dt[, pert_key := tolower(trimws(pert_name))]
  
  fwrite(full_dt, sprintf("./cmap_results/%s_%s_%d.tsv", prefix, db, limit_n), sep = "\t")
  cat(sprintf("[%s] 完成！保存 %d 条有效记录，涵盖 %d 个独立化合物。\n",
              prefix, nrow(full_dt), uniqueN(full_dt$pert_key)))
  full_dt
}

s1_raw <- query_sigcom_deep("S1", 5000, "l1000_cp")
s2_raw <- query_sigcom_deep("S2", 5000, "l1000_cp")
s3_raw <- query_sigcom_deep("S3", 5000, "l1000_cp")

# 仅保留真正同向的 Mimicker (z_up>0 & z_dn>0) 和 Reverser (z_up<0 & z_dn<0)
agg_layer <- function(dt, tag) {
  dt_clean <- dt[(z_up > 0 & z_dn > 0) | (z_up < 0 & z_dn < 0)]
  out <- dt_clean[, .(
    pert_name = pert_name[which.max(abs(z_sum))],
    max_mimic = suppressWarnings(max(z_sum[z_up > 0 & z_dn > 0], na.rm = TRUE)),
    min_rev   = suppressWarnings(min(z_sum[z_up < 0 & z_dn < 0], na.rm = TRUE)),
    best_z    = z_sum[which.max(abs(z_sum))],
    n_mimic   = sum(z_up > 0 & z_dn > 0),
    n_rev     = sum(z_up < 0 & z_dn < 0),
    n_cells_m = uniqueN(cell_line[z_up > 0 & z_dn > 0]),
    n_cells_r = uniqueN(cell_line[z_up < 0 & z_dn < 0])
  ), by = pert_key]
  out[!is.finite(max_mimic), max_mimic := NA_real_]
  out[!is.finite(min_rev),   min_rev   := NA_real_]
  setnames(out, old = c("max_mimic","min_rev","best_z","n_mimic","n_rev","n_cells_m","n_cells_r"),
           new = paste0(tag, "_", c("mimic","rev","best_z","n_m","n_r","cells_m","cells_r")))
  out
}

a1 <- agg_layer(s1_raw, "S1")
a2 <- agg_layer(s2_raw, "S2")
a3 <- agg_layer(s3_raw, "S3")

m12 <- merge(a1, a2[, -"pert_name"], by = "pert_key")
m_all <- Reduce(function(x, y) merge(x, y[, -"pert_name"], by = "pert_key", all = TRUE),
                list(a1, a2, a3))
# 补回 pert_name
name_map <- unique(rbindlist(list(a1[, .(pert_key, pert_name)],
                                  a2[, .(pert_key, pert_name)],
                                  a3[, .(pert_key, pert_name)])), by = "pert_key")
m_all <- merge(name_map, m_all[, -"pert_name"], by = "pert_key")
fwrite(m_all, "./cmap_results/CMap_S1_S2_S3_merged.tsv", sep = "\t")

# 双路径候选：S1 正向模拟 (S1_mimic > 0) ∩ S3 负向逆转 (S3_rev < 0)，且剔除纯 BRD- 编号化合物看有名药物
dual_all <- m_all[!is.na(S1_mimic) & !is.na(S3_rev)]
dual_all[, dual_score := S1_mimic - S3_rev]  # S3_rev 为负，越大说明双路径越强
setorder(dual_all, -dual_score)
dual_named <- dual_all[!grepl("^BRD-", pert_name, ignore.case = TRUE)]

sink("./cmap_deep_audit.txt")
cat("================== 模块二 SigCom LINCS (Top 5,000 深度检索) 审计 ==================\n")
cat(sprintf("独立同向化合物数: S1=%d | S2=%d | S3=%d\n", nrow(a1), nrow(a2), nrow(a3)))
cor12 <- cor.test(m12$S1_best_z, m12$S2_best_z, method = "spearman")
cat(sprintf("S1 vs S2 敏感性相关性 (n=%d 共有化合物): Spearman rho = %.3f, P = %.2e\n",
            nrow(m12), cor12$estimate, cor12$p.value))
cat(sprintf("双路径交集 (S1 Mimicker ∩ S3 Reverser): 总计 %d 个化合物 (其中已命名药物 %d 个)\n",
            nrow(dual_all), nrow(dual_named)))

cat("\n--- Top 40 双路径已命名候选药物 (按 S1_mimic - S3_rev 综合排序) ---\n")
print(head(dual_named[, .(
  Drug = pert_name,
  S1_z = round(S1_mimic, 2),
  S3_z = round(S3_rev, 2),
  S2_z = round(S2_mimic, 2),
  Dual = round(dual_score, 2),
  S1_c = S1_cells_m,
  S3_c = S3_cells_r
)], 40))

cat("\n--- Top 25 双路径且在 S2 抗阻中同步复现的已命名药物 ---\n")
dual_s2 <- dual_named[!is.na(S2_mimic)]
print(head(dual_s2[, .(
  Drug = pert_name,
  S1_z = round(S1_mimic, 2),
  S2_z = round(S2_mimic, 2),
  S3_z = round(S3_rev, 2),
  Dual = round(dual_score, 2),
  S1_c = S1_cells_m,
  S3_c = S3_cells_r
)], 25))
sink()
cat("Connectivity mapping complete. Summary: ./cmap_deep_audit.txt\n")
