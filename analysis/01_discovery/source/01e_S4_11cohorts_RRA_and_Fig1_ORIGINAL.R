for (pkg in c("ggplot2", "ggrepel", "patchwork", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(data.table)
library(RobustRankAggreg)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)

dir.create("./signatures", showWarnings = FALSE)
dir.create("./figures", showWarnings = FALSE)

# ==================== 1. S4 急性运动 Step 2 整合 ====================
s4_files <- list.files("./deg_S4", pattern = "_full\\.tsv$", full.names = TRUE)
names(s4_files) <- sub("_full\\.tsv$", "", basename(s4_files))

full_s4 <- lapply(s4_files, function(f) {
  d <- fread(f)
  d[, gene := toupper(trimws(as.character(gene)))]
  d <- d[!is.na(gene) & nzchar(gene) & !is.na(logFC) & !is.na(P.Value)]
  setorder(d, P.Value)
  d[!duplicated(gene)]
})

all_s4 <- rbindlist(full_s4, idcol = "dataset")
sum_s4 <- all_s4[, .(
  n_present    = .N,
  n_up         = sum(logFC > 0),
  n_dn         = sum(logFC < 0),
  n_up_p05     = sum(logFC > 0 & P.Value < 0.05),
  n_dn_p05     = sum(logFC < 0 & P.Value < 0.05),
  mean_logFC   = mean(logFC, na.rm = TRUE),
  median_logFC = median(logFC, na.rm = TRUE)
), by = gene]
sum_s4[, `:=`(up_prop = n_up / n_present, dn_prop = n_dn / n_present)]

rra_up <- aggregateRanks(glist = lapply(full_s4, function(d) d[logFC > 0][order(P.Value)]$gene), method = "RRA")
rra_dn <- aggregateRanks(glist = lapply(full_s4, function(d) d[logFC < 0][order(P.Value)]$gene), method = "RRA")
setDT(rra_up); setnames(rra_up, c("gene", "RRA_up_score"))
setDT(rra_dn); setnames(rra_dn, c("gene", "RRA_dn_score"))

s4_meta <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), list(sum_s4, rra_up, rra_dn))
cand_up <- s4_meta[n_present >= 7 & up_prop >= 0.60 & n_up_p05 >= 4 & !is.na(RRA_up_score)][order(RRA_up_score, -mean_logFC)]
cand_dn <- s4_meta[n_present >= 7 & dn_prop >= 0.60 & n_dn_p05 >= 4 & !is.na(RRA_dn_score)][order(RRA_dn_score, mean_logFC)]

s4_up <- head(cand_up$gene, 100)
s4_dn <- head(cand_dn$gene, 100)

writeLines(s4_up, "./signatures/signature_S4_up.txt")
writeLines(s4_dn, "./signatures/signature_S4_down.txt")
fwrite(s4_meta, "./signatures/S4_meta_full_table.tsv", sep = "\t")
fwrite(head(cand_up, 100), "./signatures/S4_top100_up_detail.tsv", sep = "\t")
fwrite(head(cand_dn, 100), "./signatures/S4_top100_down_detail.tsv", sep = "\t")

# 保存 S4 审计报告
audit_s4 <- capture.output({
  cat("================== S4 急性运动 Step 2 整合审计 (11 套) ==================\n")
  cat("候选池: Up =", nrow(cand_up), "| Down =", nrow(cand_dn), "| 输出 Top 100\n\n")
  cat("--- Top 15 S4 Up ---\n")
  print(head(cand_up[, .(gene, n_present, n_up, n_up_p05, mean_logFC = round(mean_logFC, 2), RRA = signif(RRA_up_score, 3))], 15))
  cat("\n--- Top 15 S4 Down ---\n")
  print(head(cand_dn[, .(gene, n_present, n_dn, n_dn_p05, mean_logFC = round(mean_logFC, 2), RRA = signif(RRA_dn_score, 3))], 15))
  s1_up <- readLines("./signatures/signature_S1_up.txt")
  s1_dn <- readLines("./signatures/signature_S1_down.txt")
  cat(sprintf("\nS4 vs S1 重叠: 同向(Up∩Up=%d, Dn∩Dn=%d) | 反向(S4_Up∩S1_Dn=%d, S4_Dn∩S1_Up=%d)\n",
              length(intersect(s4_up, s1_up)), length(intersect(s4_dn, s1_dn)),
              length(intersect(s4_up, s1_dn)), length(intersect(s4_dn, s1_up))))
})
writeLines(audit_s4, "step2_S4_audit.txt")
cat(paste(audit_s4, collapse = "\n"), "\n")

# ==================== 2. 绘制 Fig 1 (分面火山图 + 跨层热图) ====================
load_layer_volcano <- function(label, title_str, min_pres) {
  dt <- fread(file.path("signatures", paste0(label, "_meta_full_table.tsv")))
  up_genes <- readLines(file.path("signatures", paste0("signature_", label, "_up.txt")))
  dn_genes <- readLines(file.path("signatures", paste0("signature_", label, "_down.txt")))
  dt <- dt[n_present >= min_pres]
  dt[, rra_best := ifelse(mean_logFC >= 0, RRA_up_score, RRA_dn_score)]
  dt <- dt[!is.na(rra_best) & rra_best > 0]
  dt[, neg_log10_rra := pmin(-log10(rra_best), 25)]
  dt[, status := ifelse(gene %in% up_genes, "Up",
                        ifelse(gene %in% dn_genes, "Down", "NS"))]
  dt[, layer := title_str]
  # 挑选每层 Top 6 Up + Top 5 Down 标注
  top_u <- head(dt[status == "Up"][order(rra_best)]$gene, 6)
  top_d <- head(dt[status == "Down"][order(rra_best)]$gene, 5)
  dt[, show_label := ifelse(gene %in% c(top_u, top_d), gene, "")]
  dt[, .(gene, mean_logFC, neg_log10_rra, status, layer, show_label)]
}

v_dt <- rbindlist(list(
  load_layer_volcano("S1", "S1: Chronic Training (n=18)", 10),
  load_layer_volcano("S2", "S2: Chronic Resistance (n=9)", 6),
  load_layer_volcano("S3", "S3: Disuse Atrophy (n=6)", 4),
  load_layer_volcano("S4", "S4: Acute Exercise (n=11)", 7)
))
v_dt[, layer := factor(layer, levels = c(
  "S1: Chronic Training (n=18)", "S2: Chronic Resistance (n=9)",
  "S3: Disuse Atrophy (n=6)", "S4: Acute Exercise (n=11)"
))]

pA <- ggplot(v_dt, aes(x = mean_logFC, y = neg_log10_rra, color = status)) +
  geom_point(data = v_dt[status == "NS"], size = 0.7, alpha = 0.35) +
  geom_point(data = v_dt[status != "NS"], size = 1.3, alpha = 0.85) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_text_repel(data = v_dt[show_label != ""], aes(label = show_label),
                  size = 2.7, max.overlaps = 20, box.padding = 0.25,
                  segment.color = "grey50", segment.size = 0.25, show.legend = FALSE) +
  scale_color_manual(values = c("Up" = "#D64045", "Down" = "#2B6CB0", "NS" = "grey80"),
                     labels = c("Down" = "Core Down", "NS" = "Other", "Up" = "Core Up")) +
  facet_wrap(~ layer, scales = "free", ncol = 2) +
  labs(title = "A. Meta-Analysis Volcano Plots Across Four Exercise & Disuse Layers",
       x = "Mean log2 Fold Change (Post vs Pre)",
       y = expression(-log[10]("RRA Score") ~ "(capped at 25)"),
       color = NULL) +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "#F3F4F6", color = "grey70"),
        strip.text = element_text(face = "bold", size = 9.5),
        legend.position = "top",
        plot.title = element_text(face = "bold", size = 11))

# Panel B: 跨四层核心标志/镜像基因热图
hm_genes <- data.table(
  gene = c(
    "COL4A1", "COL4A2", "COL3A1", "SPARC", "PXDN",
    "CKMT2", "UQCRC1", "UQCRFS1", "HADHB", "DECR1", "LDHB", "ECH1",
    "MSTN", "MYH1", "SH3RF2", "PRKAG3", "GADD45A", "FBXO32", "CSRP3",
    "NR4A3", "PPARGC1A", "PDK4", "FOS", "EGR1", "HSPA1A"
  ),
  module = c(
    rep("ECM & Angiogenesis", 5),
    rep("Mitochondria (S1↑ / S3↓)", 7),
    rep("Atrophy & Fast-Twitch", 7),
    rep("Acute Stress (S4)", 6)
  )
)

get_fc <- function(label, col_name) {
  d <- fread(file.path("signatures", paste0(label, "_meta_full_table.tsv")))
  d[, .(gene, val = mean_logFC, layer = col_name)]
}
hm_data <- rbindlist(list(
  get_fc("S1", "S1\nTraining"),
  get_fc("S2", "S2\nResistance"),
  get_fc("S3", "S3\nDisuse"),
  get_fc("S4", "S4\nAcute")
))[gene %in% hm_genes$gene]

hm_data <- merge(hm_genes, hm_data, by = "gene")
hm_data[, gene := factor(gene, levels = rev(hm_genes$gene))]
hm_data[, layer := factor(layer, levels = c("S1\nTraining", "S2\nResistance", "S3\nDisuse", "S4\nAcute"))]
hm_data[, module := factor(module, levels = c("ECM & Angiogenesis", "Mitochondria (S1↑ / S3↓)",
                                              "Atrophy & Fast-Twitch", "Acute Stress (S4)"))]

pB <- ggplot(hm_data, aes(x = layer, y = gene, fill = val)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", val)), size = 2.6, color = "black") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#D64045",
                       midpoint = 0, limits = c(-1.2, 1.2), oob = squish,
                       name = "Mean\nlog2FC") +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B. Cross-Layer Mirror Signature", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(strip.text.y = element_text(angle = 0, face = "bold", size = 8.5, hjust = 0),
        axis.text.x = element_text(face = "bold", size = 9),
        axis.text.y = element_text(size = 8.5),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 11))

fig1 <- pA + pB + plot_layout(widths = c(1.55, 1))
ggsave("./figures/Fig1_Module1.pdf", fig1, width = 14, height = 8.5)
ggsave("./figures/Fig1_Module1.png", fig1, width = 14, height = 8.5, dpi = 300)
cat("\nFig 1 已保存到 ./figures/Fig1_Module1.pdf 和 ./figures/Fig1_Module1.png\n")
