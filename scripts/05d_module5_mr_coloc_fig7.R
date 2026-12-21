# ==============================================================================
# Module 5 · Step 4: 绘制 Fig 7A–C (药物靶点 MR 森林图 + 稳健性 + COLOC)
# Figure mapping: original draft Fig8 -> manuscript Figure 7 (MR/COLOC);
#                 composite evidence matrix -> manuscript Figure 8 (no script in this repo)
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(tidyr)
})

sens  <- fread("./module5_results/mr/mr_primary_and_sensitivity.tsv")
mrall <- fread("./module5_results/mr/mr_all_methods.tsv")
loo   <- fread("./module5_results/mr/mr_leaveoneout.tsv")
coloc <- fread("./module5_results/mr/mr_coloc_results.tsv")

# ---------- Fig 7A: 翻译后药物效应森林图 (Drug_Beta ± 95% CI) ----------
sens[, `:=`(
  CI_lo = Drug_Beta - 1.96 * MR_SE,
  CI_hi = Drug_Beta + 1.96 * MR_SE,
  Sig_Cat = ifelse(BH_FDR < 0.05, "FDR < 0.05",
                   ifelse(MR_P < 0.05, "Nominal P < 0.05", "NS")),
  Outcome_Lab = factor(Outcome_Name,
                       levels = c("ALM", "Grip_R", "WalkPace"),
                       labels = c("Appendicular Lean Mass\n(n = 450,243)",
                                  "Hand Grip Strength\n(n = 461,089)",
                                  "Usual Walking Pace\n(n = 459,915)")),
  Gene_Lab = paste0(Gene, " (", Drug, ")")
)]

# 按 ALM 的 Drug_Beta 排序，让有益的排在上方
ord_g <- sens[Outcome_Name == "ALM"][order(Drug_Beta), Gene_Lab]
sens[, Gene_Lab := factor(Gene_Lab, levels = ord_g)]
sens[, Dir_Col := ifelse(Sig_Cat == "NS", "NS",
                         ifelse(Drug_Beta > 0, "Favorable (P<0.05)", "Unfavorable (P<0.05)"))]

pA <- ggplot(sens, aes(x = Drug_Beta, y = Gene_Lab, color = Dir_Col, shape = Sig_Cat)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#718096", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.25, linewidth = 0.65) +
  geom_point(size = 2.6) +
  facet_wrap(~ Outcome_Lab, scales = "free_x", nrow = 1) +
  scale_color_manual(values = c("Favorable (P<0.05)" = "#1E8449",
                                "Unfavorable (P<0.05)"    = "#C0392B",
                                "NS"                  = "#95A5A6"), name = "Drug Direction") +
  scale_shape_manual(values = c("FDR < 0.05" = 18, "Nominal P < 0.05" = 16, "NS" = 1), name = "Significance") +
  labs(title = "A. Drug-Target MR Across Three Sarcopenia-Related Traits (eQTLGen → UK Biobank)",
       subtitle = "Translated pharmacological effect (Drug_Beta > 0 = muscle-protective; Inhibitor = -MR_Beta, Agonist = +MR_Beta)",
       x = "Translated Drug Effect (SD per 1-SD genetic target perturbation, 95% CI)", y = NULL) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(face = "bold", size = 8.5),
        strip.background = element_rect(fill = "#EDF2F7"),
        axis.text.y = element_text(size = 7.8, face = "bold"),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.0, color = "#4A5568"),
        legend.position = "bottom")

# ---------- Fig 7B: 主靶点 GSK3B -> ALM 三法对比 + 留一法 ----------
gsk_m <- mrall[Gene == "GSK3B" & Outcome_Name == "ALM"]
gsk_m[, `:=`(Drug_b = -b, CI_lo = -b - 1.96 * se, CI_hi = -b + 1.96 * se,
             Panel = "Multi-Method MR")]
gsk_l <- loo[Gene == "GSK3B" & Outcome_Name == "ALM" & SNP != "All"]
gsk_l[, `:=`(method = paste0("Leave out ", SNP), Drug_b = -b,
             CI_lo = -b - 1.96 * se, CI_hi = -b + 1.96 * se,
             Panel = "Leave-One-Out")]

b_df <- rbind(
  gsk_m[, .(Label = method, Drug_b, CI_lo, CI_hi, Panel)],
  gsk_l[, .(Label = method, Drug_b, CI_lo, CI_hi, Panel)]
)
b_df[, Label := factor(Label, levels = rev(Label))]

pB <- ggplot(b_df, aes(x = Drug_b, y = Label, color = Panel)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#718096", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.25, linewidth = 0.8) +
  geom_point(size = 2.8) +
  facet_grid(Panel ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("Multi-Method MR" = "#1B4F72", "Leave-One-Out" = "#1E8449")) +
  labs(title = "B. Sensitivity & LOO: GSK3B Inhibition → ALM",
       subtitle = "IVW P = 3.98e-4 (FDR = 0.005) | Het P = 0.064 | Egger P = 0.322",
       x = "Translated Drug Effect (+ = higher ALM, 95% CI)", y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 8.2),
        strip.background = element_rect(fill = "#EDF2F7"),
        axis.text.y = element_text(size = 8.0, face = "bold"),
        plot.title = element_text(face = "bold", size = 10.2),
        plot.subtitle = element_text(size = 7.8, color = "#4A5568"))

# ---------- Fig 7C: 区域共定位 COLOC (±500 kb) 后验概率堆积图 ----------
col_long <- pivot_longer(coloc, cols = c("PP.H0","PP.H1","PP.H2","PP.H3","PP.H4"),
                         names_to = "Hypothesis", values_to = "PP")
col_long$Pair <- paste0(col_long$Gene, " → ", col_long$Outcome_Name)
col_long$Hypothesis <- factor(col_long$Hypothesis, levels = c("PP.H4","PP.H3","PP.H2","PP.H1","PP.H0"))

pC <- ggplot(col_long, aes(x = PP, y = reorder(Pair, PP * (Hypothesis == "PP.H4")), fill = Hypothesis)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("PP.H4" = "#1E8449", "PP.H3" = "#D68910",
                               "PP.H2" = "#5DADE2", "PP.H1" = "#85929E", "PP.H0" = "#D5DBDB")) +
  labs(title = "C. Regional Colocalization (COLOC, ±500 kb)",
       subtitle = "PP.H3-dominant multi-signal loci",
       x = "Posterior Probability", y = NULL, fill = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 8.0, face = "bold"),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10.2),
        plot.subtitle = element_text(size = 7.8, color = "#4A5568"))

fig7 <- pA / (pB + pC + plot_layout(widths = c(1.05, 1))) + plot_layout(heights = c(1.35, 1))
ggsave("./figures/Fig7_Module5_MR_COLOC.png", fig7, width = 14.8, height = 10.4, dpi = 300, bg = "white")
ggsave("./figures/Fig7_Module5_MR_COLOC.pdf", fig7, width = 14.8, height = 10.4, bg = "white")
cat("Fig 7 绘制完成！请把 ./figures/Fig7_Module5_MR_COLOC.png 发给我审查。\n")
