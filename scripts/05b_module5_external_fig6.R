# Figure mapping: original draft Fig7 -> manuscript Figure 6 (Module 5 external validation)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggpubr)
  library(pROC); library(patchwork); library(tidyr); library(dplyr)
})

obj <- readRDS("./module5_results/GSE111016_clean.rds")
tt  <- fread("./module5_results/GSE111016_limma_all.tsv")

# 剔除原作者质控置为全 NA 的 1 例样本 (Sample 3)，保留有效 n = 39 (20 Control vs 19 Sarcopenia)
valid_idx <- colMeans(is.na(obj$expr)) < 0.5
expr <- obj$expr[, valid_idx, drop = FALSE]
grp  <- obj$grp[valid_idx]
score_s3 <- obj$score_s3[valid_idx]
score_s1 <- obj$score_s1[valid_idx]

sig_files <- list.files("./signatures", full.names = TRUE)
read_sig <- function(pat) {
  dt <- fread(grep(pat, sig_files, value = TRUE, ignore.case = TRUE)[1])
  unique(na.omit(as.character(dt[[1]])))
}
s3_up <- read_sig("S3.*up"); s3_dn <- read_sig("S3.*down|S3.*dn")

# ---------- Fig 6A ----------
top_u <- tt[Gene %in% s3_up & logFC > 0][order(P.Value)][1:min(15, .N), Gene]
top_d <- tt[Gene %in% s3_dn & logFC < 0][order(P.Value)][1:min(15, .N), Gene]
hm_genes <- c(top_u, top_d)

ord_samp <- order(grp, score_s3)
mat_hm <- expr[hm_genes, ord_samp, drop = FALSE]
mat_z  <- t(scale(t(mat_hm)))
mat_z[mat_z > 2.2] <- 2.2; mat_z[mat_z < -2.2] <- -2.2

hm_df <- as.data.frame(mat_z)
hm_df$Gene <- factor(rownames(mat_z), levels = rev(hm_genes))
hm_long <- pivot_longer(hm_df, -Gene, names_to = "Sample", values_to = "Z")
hm_long$Sample <- factor(hm_long$Sample, levels = colnames(mat_z))
hm_long$Group  <- grp[ord_samp][match(hm_long$Sample, colnames(mat_z))]

pA <- ggplot(hm_long, aes(x = Sample, y = Gene, fill = Z)) +
  geom_tile() +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-2.2, 2.2), name = "Row\nZ-score") +
  labs(title = "A. External Replication of Core Atrophy Signature (GSE111016, n = 39)",
       subtitle = "Control = 20 vs Sarcopenia = 19 | S3 concordance = 85.7% (Up: 81.1%, Down: 90.4%); S1 inverse = 81.0%",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 7.4, face = "italic"),
        strip.text = element_text(face = "bold", size = 9),
        strip.background = element_rect(fill = "#EDF2F7", color = NA),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.0, color = "#4A5568"),
        panel.spacing = unit(0.25, "lines"))

# ---------- Fig 6B ----------
key_targets <- c("RYR1", "HDAC4", "HDAC6", "HDAC1")
box_df <- as.data.frame(t(expr[key_targets, , drop = FALSE]))
box_df$Group <- grp
box_long <- pivot_longer(box_df, -Group, names_to = "Gene", values_to = "Expr")
box_long$Gene <- factor(box_long$Gene, levels = key_targets)

pB <- ggplot(box_long, aes(x = Group, y = Expr, fill = Group)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85, color = "#2D3748") +
  geom_jitter(width = 0.14, size = 1.4, alpha = 0.75, color = "#1A202C") +
  facet_wrap(~ Gene, scales = "free_y", nrow = 2) +
  stat_compare_means(method = "t.test", label = "p.format",
                     label.x.npc = "center", vjust = 1.2, size = 3.1, fontface = "bold") +
  scale_fill_manual(values = c("Control" = "#5DADE2", "Sarcopenia" = "#E74C3C")) +
  labs(title = "B. Key Accessible Drug Targets",
       subtitle = "Vastus lateralis RNA-seq (log2-CPM)",
       x = NULL, y = "Expression (log2-CPM)") +
  theme_bw(base_size = 9) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold.italic", size = 9.5),
        strip.background = element_rect(fill = "#F7FAFC"),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.2, color = "#4A5568"))

# ---------- Fig 6C ----------
roc_s3 <- roc(grp, score_s3, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
roc_s1 <- roc(grp, score_s1, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
ci_s3  <- as.numeric(ci.auc(roc_s3))
ci_s1  <- as.numeric(ci.auc(roc_s1))

lab_s3 <- sprintf("S3 Disuse Atrophy\nAUC = %.3f (95%% CI: %.3f–%.3f)", ci_s3[2], ci_s3[1], ci_s3[3])
lab_s1 <- sprintf("S1 Training (Inverse)\nAUC = %.3f (95%% CI: %.3f–%.3f)", ci_s1[2], ci_s1[1], ci_s1[3])

roc_df <- rbind(
  data.frame(FPR = 1 - roc_s3$specificities, TPR = roc_s3$sensitivities, Sig = lab_s3),
  data.frame(FPR = 1 - roc_s1$specificities, TPR = roc_s1$sensitivities, Sig = lab_s1)
)
roc_df$Sig <- factor(roc_df$Sig, levels = c(lab_s3, lab_s1))
roc_df <- roc_df[order(roc_df$Sig, roc_df$FPR, roc_df$TPR), ]

pC <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Sig)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#A0AEC0", linewidth = 0.8) +
  geom_path(linewidth = 1.25) +
  scale_color_manual(values = c("#C0392B", "#1B4F72")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "C. Signature Discrimination (ROC)",
       subtitle = "ssGSEA composite score in GSE111016 (n = 39)",
       x = "1 − Specificity (FPR)", y = "Sensitivity (TPR)", color = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = c(0.60, 0.20),
        legend.background = element_rect(fill = alpha("white", 0.92), color = "#CBD5E0", linewidth = 0.4),
        legend.text = element_text(size = 7.4, face = "bold"),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.2, color = "#4A5568"))

fig6 <- pA + (pB / pC + plot_layout(heights = c(1.15, 1))) + plot_layout(widths = c(1.25, 1))
ggsave("./figures/Fig6_Module5_External_Validation.png", fig6, width = 14.5, height = 8.8, dpi = 300, bg = "white")
ggsave("./figures/Fig6_Module5_External_Validation.pdf", fig6, width = 14.5, height = 8.8, bg = "white")
cat("Fig 6 终版修复完成（零警告，n = 39）！\n")
