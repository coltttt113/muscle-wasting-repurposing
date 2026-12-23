# ==============================================================================
# Module 3 - Step 4: 绘制出版级 Fig 3 (单细胞去卷积、靶点定位与模块4可达性门控)
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
audit_dir <- if (length(args)) args[1] else "data/module3_plot"
out_dir <- if (length(args) >= 2) args[2] else "reproduced/figures"
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(audit_dir))

prop_dt <- fread(file.path(audit_dir, "Module3_MuSiC_exact_unrounded.tsv"))
diff_dt <- fread(file.path(audit_dir, "Module3_deconv_exact_pair_sensitivity.tsv"))[Scenario == "All28" & Method == "MuSiC"]
setnames(diff_dt, c("BH_FDR", "Paired_d"), c("FDR", "Cohens_d"))
loc_dt <- fread(file.path(audit_dir, "Module3_young_reference_localization_recomputed.tsv"))
gate_dt <- fread(file.path(audit_dir, "Module3_young_reference_gate_recomputed.tsv"))
setnames(gate_dt, "Gate", "Module4_Gate")

ct_levels <- c("Type_I_Myofiber", "Type_II_Myofiber", "Endothelial",
               "Immune_Cells", "Satellite_Cells", "FAPs", "Pericytes_SMCs")
ct_labels <- c(
  "Type_I_Myofiber"  = "Type I Myofiber",
  "Type_II_Myofiber" = "Type II Myofiber",
  "Endothelial"      = "Endothelial",
  "Immune_Cells"     = "Immune Cells",
  "Satellite_Cells"  = "Satellite Cells",
  "FAPs"             = "FAPs",
  "Pericytes_SMCs"   = "Pericytes / SMCs"
)
ct_pal <- c(
  "Type I Myofiber"  = "#2B5C8F",
  "Type II Myofiber" = "#D95F02",
  "Endothelial"      = "#1B9E77",
  "Immune Cells"     = "#7570B3",
  "Satellite Cells"  = "#E7298A",
  "FAPs"             = "#E6AB02",
  "Pericytes / SMCs" = "#666666"
)

# ------------------------------------------------------------------------------
# Panel A: 56 例卧床样本 MuSiC 细胞比例堆叠柱状图 (按分组与 Type I 排序)
# ------------------------------------------------------------------------------
prop_dt[, Group_Lab := ifelse(group == "Baseline_Pre", "Baseline (Pre)", "Disuse (Post)")]
prop_dt[, Group_Lab := factor(Group_Lab, levels = c("Baseline (Pre)", "Disuse (Post)"))]
setorder(prop_dt, Group_Lab, -Type_I_Myofiber)
prop_dt[, Sample_Ord := factor(sample_id, levels = sample_id)]

prop_long <- melt(
  prop_dt,
  id.vars = c("sample_id", "Sample_Ord", "subject", "Group_Lab"),
  measure.vars = ct_levels,
  variable.name = "Cell_Type",
  value.name = "Proportion"
)
prop_long[, Cell_Label := factor(ct_labels[as.character(Cell_Type)], levels = unname(ct_labels))]

pA <- ggplot(prop_long, aes(x = Sample_Ord, y = Proportion, fill = Cell_Label)) +
  geom_col(width = 0.88) +
  facet_grid(~ Group_Lab, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = ct_pal, name = "Cell Type") +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(
    title = "A. MuSiC estimates across bed-rest biopsies",
    x = "56 biopsies, sorted by estimated type I proportion",
    y = "Estimated Proportion"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 9.5),
    strip.background = element_rect(fill = "#F0F2F5", color = NA),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 8.5),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.35, "cm")
  ) +
  guides(fill = guide_legend(nrow = 2))

# ------------------------------------------------------------------------------
# Panel B: 4 类 FDR < 0.05 显著重塑细胞的配对轨迹箱线图
# ------------------------------------------------------------------------------
sig_cts <- c("Type_I_Myofiber", "Type_II_Myofiber", "Endothelial", "FAPs")
pB_dt <- prop_long[Cell_Type %in% sig_cts]

annot_b <- diff_dt[Cell_Type %in% sig_cts, .(
  Cell_Label = ct_labels[Cell_Type],
  Lab = sprintf("FDR = %.4f\nd = %+.2f", FDR, Cohens_d)
)]
# 计算每个分面的 y 轴顶部位置用于放统计标签
ymax_dt <- pB_dt[, .(ymax = max(Proportion) * 1.18), by = Cell_Label]
annot_b <- merge(annot_b, ymax_dt, by = "Cell_Label")
pB_dt[, Cell_Label := factor(Cell_Label, levels = ct_labels[sig_cts])]
annot_b[, Cell_Label := factor(Cell_Label, levels = ct_labels[sig_cts])]

pB <- ggplot(pB_dt, aes(x = Group_Lab, y = Proportion, fill = Group_Lab)) +
  geom_line(aes(group = subject), color = "#B0B7C3", alpha = 0.45, linewidth = 0.4) +
  geom_boxplot(width = 0.45, alpha = 0.78, outlier.shape = NA, color = "#2D3748", linewidth = 0.45) +
  geom_point(aes(color = Group_Lab), size = 1.4, alpha = 0.85) +
  geom_text(data = annot_b, aes(x = 1.5, y = ymax, label = Lab),
            inherit.aes = FALSE, size = 2.9, fontface = "bold", color = "#1A202C", lineheight = 0.95) +
  facet_wrap(~ Cell_Label, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("Baseline (Pre)" = "#4A90D9", "Disuse (Post)" = "#E05A47")) +
  scale_color_manual(values = c("Baseline (Pre)" = "#2B5C8F", "Disuse (Post)" = "#B83227")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.05, 0.22))) +
  labs(
    title = "B. Paired changes in MuSiC estimates",
    subtitle = "28 pairs; four MuSiC results with BH-FDR < 0.05",
    x = NULL, y = "Estimated Proportion"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    strip.text = element_text(face = "bold", size = 9.5),
    strip.background = element_rect(fill = "#F0F2F5", color = NA),
    panel.grid.major.x = element_blank(),
    legend.position = "none",
    axis.text.x = element_text(face = "bold", size = 8.5)
  )

# ------------------------------------------------------------------------------
# Panel C: 20 个模块 2 靶点单细胞定位气泡图 (按门控分级排序)
# ------------------------------------------------------------------------------
tier_ord <- c("PASS_High_Accessible", "PASS_Moderate_Restricted", "EXCLUDE_Low_Absent")
gate_dt[, Tier_Rank := match(Module4_Gate, tier_ord)]
setorder(gate_dt, Tier_Rank, -Max_CT_Pct)
gene_ord <- rev(gate_dt$Gene)

loc_dt[, Gene := factor(Gene, levels = gene_ord)]
loc_dt[, Cell_Label := factor(ct_labels[as.character(Cell_Type)], levels = unname(ct_labels))]
# 对超高表达基因 RYR1 做温和封顶以便其他基因色彩层次更清晰
loc_dt[, Expr_Cap := pmin(Mean_Expr, 1.0)]

# 分隔线位置 (Exclude 5个, Moderate 6个, High 9个 -> y=5.5, y=11.5)
n_exc <- sum(gate_dt$Module4_Gate == "EXCLUDE_Low_Absent")
n_mod <- sum(gate_dt$Module4_Gate == "PASS_Moderate_Restricted")

pC <- ggplot(loc_dt, aes(x = Cell_Label, y = Gene)) +
  geom_point(aes(size = Pct_Exp, fill = Expr_Cap), shape = 21, color = "#333333", stroke = 0.35) +
  geom_hline(yintercept = n_exc + 0.5, linetype = "dashed", color = "#A0AEC0", linewidth = 0.5) +
  geom_hline(yintercept = n_exc + n_mod + 0.5, linetype = "dashed", color = "#A0AEC0", linewidth = 0.5) +
  scale_fill_gradientn(
    colors = c("#F7FAFC", "#FEE090", "#F46D43", "#A50026"),
    limits = c(0, 1.0),
    breaks = c(0, 0.25, 0.5, 0.75, 1.0),
    labels = c("0", "0.25", "0.50", "0.75", ">=1.0"),
    name = "Mean\nExpr"
  ) +
  scale_size_continuous(range = c(0, 6.2), breaks = c(5, 20, 50, 90), name = "% nuclei\ndetected") +
  labs(
    title = "C. Target transcript detection in young reference",
    x = NULL, y = "Canonical Target Gene (Grouped by Gate Tier)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.5),
    axis.text.y = element_text(face = "bold", size = 8.5),
    panel.grid.major = element_line(color = "#EDF2F7", linewidth = 0.35),
    legend.title = element_text(face = "bold", size = 8.5)
  )

# ------------------------------------------------------------------------------
# Panel D: 模块 4 表达可达性门控图 (Bulk CPM vs snRNA Max % Expressing)
# ------------------------------------------------------------------------------
gate_dt[, Gate_Label := factor(
  ifelse(Module4_Gate == "PASS_High_Accessible", "High (n=9)",
         ifelse(Module4_Gate == "PASS_Moderate_Restricted", "Moderate (n=6)",
                "Low detectability (n=5)")),
  levels = c("High (n=9)", "Moderate (n=6)", "Low detectability (n=5)")
)]
gate_dt[, Disuse_Up := Bulk_Paired_BH < 0.05 & Bulk_Disuse_LFC > 0]
gate_dt[, Label_Txt := Gene]

gate_pal <- c(
  "High (n=9)"          = "#1B4F72",
  "Moderate (n=6)"      = "#D68910",
  "Low detectability (n=5)" = "#95A5A6"
)

pD <- ggplot(gate_dt, aes(x = Bulk_Mean_CPM, y = Max_CT_Pct, color = Gate_Label)) +
  geom_vline(xintercept = c(0.5, 1), linetype = "dotted", color = "#B0B7C3", linewidth = 0.4) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#1B4F72", linewidth = 0.45) +
  geom_hline(yintercept = 5, linetype = "dotted", color = "#D68910", linewidth = 0.45) +
  geom_point(aes(shape = Disuse_Up), size = 3.2, alpha = 0.92) +
  geom_text_repel(
    aes(label = Label_Txt),
    size = 2.9, fontface = "bold", max.overlaps = 30,
    box.padding = 0.35, point.padding = 0.25, segment.color = "#CBD5E0", show.legend = FALSE, seed = 42
  ) +
  scale_x_log10(labels = comma_format(accuracy = 1)) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 2), breaks = c(0, 1, 2, 5, 10, 20, 50, 100), expand = expansion(mult = c(0.06, 0.12))) +
  scale_color_manual(values = gate_pal, name = "Transcript-detection tier") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("FALSE" = "Other", "TRUE" = "Increased (BH-FDR < 0.05)"),
                     name = "Bulk paired expression") +
  labs(
    title = "D. Exploratory transcript-detection tiers",
    x = "Bulk Skeletal Muscle Mean Expression (CPM, log10 scale)",
    y = "Peak cell-type detection (% nuclei; pseudo-log scale)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold", size = 8.5),
    legend.text = element_text(size = 8)
  )

# ------------------------------------------------------------------------------
# 拼图与导出
# ------------------------------------------------------------------------------
fig3 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.0, 1.15), widths = c(1.05, 1.0))

ggsave(file.path(out_dir, "Figure3.pdf"), fig3, width = 15.5, height = 11.8, device = cairo_pdf)
ggsave(file.path(out_dir, "Figure3.png"), fig3, width = 15.5, height = 11.8, dpi = 300, bg = "white")

cat("Figure 3 revised.\n")

