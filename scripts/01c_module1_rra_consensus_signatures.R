library(data.table)
library(RobustRankAggreg)

dir.create("./signatures", showWarnings = FALSE)

integrate_layer <- function(files, label, min_present, min_p05, top_n = 150) {
  names(files) <- sub("_full\\.tsv$", "", basename(files))
  full_list <- lapply(files, function(f) {
    d <- fread(f)
    d[, gene := toupper(trimws(as.character(gene)))]
    d <- d[!is.na(gene) & nzchar(gene) & !is.na(logFC) & !is.na(P.Value)]
    setorder(d, P.Value)
    d <- d[!duplicated(gene)]
    d
  })
  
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
  
  summary_dt[, `:=`(up_prop = n_up / n_present, dn_prop = n_dn / n_present)]
  
  glist_up <- lapply(full_list, function(d) d[logFC > 0][order(P.Value)]$gene)
  glist_dn <- lapply(full_list, function(d) d[logFC < 0][order(P.Value)]$gene)
  
  rra_up <- aggregateRanks(glist = glist_up, method = "RRA")
  rra_dn <- aggregateRanks(glist = glist_dn, method = "RRA")
  setDT(rra_up); setnames(rra_up, c("gene", "RRA_up_score"))
  setDT(rra_dn); setnames(rra_dn, c("gene", "RRA_dn_score"))
  
  res_dt <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE),
                   list(summary_dt, rra_up, rra_dn))
  
  cand_up <- res_dt[n_present >= min_present & up_prop >= 0.60 & n_up_p05 >= min_p05 & !is.na(RRA_up_score)][
    order(RRA_up_score, -mean_logFC)
  ]
  cand_dn <- res_dt[n_present >= min_present & dn_prop >= 0.60 & n_dn_p05 >= min_p05 & !is.na(RRA_dn_score)][
    order(RRA_dn_score, mean_logFC)
  ]
  
  sig_up <- head(cand_up$gene, top_n)
  sig_dn <- head(cand_dn$gene, top_n)
  
  writeLines(sig_up, file.path("signatures", paste0("signature_", label, "_up.txt")))
  writeLines(sig_dn, file.path("signatures", paste0("signature_", label, "_down.txt")))
  fwrite(res_dt, file.path("signatures", paste0(label, "_meta_full_table.tsv")), sep = "\t")
  fwrite(head(cand_up, top_n), file.path("signatures", paste0(label, "_top", top_n, "_up_detail.tsv")), sep = "\t")
  fwrite(head(cand_dn, top_n), file.path("signatures", paste0(label, "_top", top_n, "_down_detail.tsv")), sep = "\t")
  
  cat(sprintf("\n================== %s Step 2 整合审计 (%d 套) ==================\n", label, length(full_list)))
  cat("数据集:", paste(names(full_list), collapse = ", "), "\n")
  cat(sprintf("候选池: Up=%d (RRA<0.05: %d) | Down=%d (RRA<0.05: %d) | 输出 Top %d\n",
              nrow(cand_up), sum(cand_up$RRA_up_score < 0.05),
              nrow(cand_dn), sum(cand_dn$RRA_dn_score < 0.05), top_n))
  cat("\n--- Top 15", label, "Up ---\n")
  print(head(cand_up[, .(gene, n_present, n_up, n_up_p05, mean_logFC = round(mean_logFC, 2), RRA = signif(RRA_up_score, 3))], 15))
  cat("\n--- Top 15", label, "Down ---\n")
  print(head(cand_dn[, .(gene, n_present, n_dn, n_dn_p05, mean_logFC = round(mean_logFC, 2), RRA = signif(RRA_dn_score, 3))], 15))
  
  list(res_dt = res_dt, sig_up = sig_up, sig_dn = sig_dn)
}

run_s1_s2 <- function() {
  end_files <- list.files("./deg_S12/endurance",  pattern = "_full\\.tsv$", full.names = TRUE)
  res_files <- list.files("./deg_S12/resistance", pattern = "_full\\.tsv$", full.names = TRUE)
  
  s1 <- integrate_layer(c(end_files, res_files), "S1", min_present = 10, min_p05 = 4, top_n = 150)
  s2 <- integrate_layer(res_files,               "S2", min_present = 6,  min_p05 = 3, top_n = 150)
  
  cat("\n================== 跨 Signature 核心验证 ==================\n")
  cat("S1 vs S2 重叠 (稳健性): Up =", length(intersect(s1$sig_up, s2$sig_up)), "/ 150 | Down =",
      length(intersect(s1$sig_dn, s2$sig_dn)), "/ 150\n")
  
  if (file.exists("./signatures/signature_S3_up.txt")) {
    s3_up <- readLines("./signatures/signature_S3_up.txt")
    s3_dn <- readLines("./signatures/signature_S3_down.txt")
    rev_up  <- intersect(s1$sig_up, s3_dn)
    rev_dn  <- intersect(s1$sig_dn, s3_up)
    same_up <- intersect(s1$sig_up, s3_up)
    same_dn <- intersect(s1$sig_dn, s3_dn)
    cat(sprintf("S1 vs S3 镜像反转重叠: S1_Up ∩ S3_Down = %d | S1_Down ∩ S3_Up = %d\n",
                length(rev_up), length(rev_dn)))
    cat(sprintf("S1 vs S3 同向重叠(对照): S1_Up ∩ S3_Up = %d | S1_Down ∩ S3_Down = %d\n",
                length(same_up), length(same_dn)))
    cat("  被训练逆转上调的萎缩基因 (S1_Up ∩ S3_Down):", paste(head(rev_up, 20), collapse = ", "), "\n")
    cat("  被训练逆转压低的萎缩基因 (S1_Down ∩ S3_Up):", paste(head(rev_dn, 20), collapse = ", "), "\n")
    
    s3_meta <- fread("./signatures/S3_meta_full_table.tsv")
    m <- merge(s1$res_dt[n_present >= 10, .(gene, fc_S1 = mean_logFC)],
               s3_meta[n_present >= 4,    .(gene, fc_S3 = mean_logFC)], by = "gene")
    ct <- cor.test(m$fc_S1, m$fc_S3, method = "spearman")
    cat(sprintf("全基因 Spearman 相关 (N=%d 共享基因): rho = %.3f, P = %.2e\n",
                nrow(m), ct$estimate, ct$p.value))
  }
}

out <- capture.output(run_s1_s2())
writeLines(out, "step2_S1_S2_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
