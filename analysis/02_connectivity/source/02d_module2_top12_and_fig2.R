library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

m_all <- fread("./cmap_results/CMap_S1_S2_S3_merged_fixed.tsv")

cytotoxic_regex <- paste0(
  "^(triptolide|mitoxantrone|doxorubicin|epirubicin|daunorubicin|idarubicin|",
  "actinomycin-d|topotecan|irinotecan|camptothecin|sn-38|etoposide|teniposide|",
  "paclitaxel|docetaxel|vincristine|vinblastine|vinorelbine|cisplatin|carboplatin|",
  "gemcitabine|cytarabine|cladribine|fludarabine|fluorouracil|methotrexate|",
  "bortezomib|carfilzomib|ixazomib|aphidicolin|ouabain|digoxin|digitoxin|",
  "palbociclib|dinaciclib|alvocidib|selumetinib|trametinib|cobimetinib|",
  "azd-5438|r-547|bms-387032|at-7519|at-9283|wz-3105|kin001-055|gdc-0199|",
  "ag-14361|fulvestrant|imatinib|dasatinib|nilotinib|sunitinib|sorafenib|",
  "erlotinib|gefitinib|lapatinib|crizotinib|venetoclax|olaparib|rucaparib)$"
)

# Historical manually curated panel of 12 compounds, including GW-501516 as a mechanistic reference.
star_annot <- data.table(
  pert_key = c("tretinoin", "vorinostat", "dantrolene", "kenpaullone", "diclofenac",
               "genistein", "sb-216763", "pioglitazone", "maxacalcitol", "calcitriol",
               "bms-345541", "gw-501516"),
  MOA = c("RAR agonist", "HDAC inhibitor", "RyR1 Ca2+ blocker", "GSK-3b inhibitor",
          "COX inhibitor (NSAID)", "ER-b / PPARg isoflavone", "GSK-3b inhibitor",
          "PPARg agonist", "VDR agonist", "VDR agonist",
          "IKK / NF-kB inhibitor", "PPARd agonist (Pos. Ctrl)"),
  Clinical = c("FDA Approved", "FDA Approved", "FDA Approved", "Preclinical",
               "FDA Approved", "Nutraceutical / Ph II", "Preclinical",
               "FDA Approved", "Approved (JP)", "FDA Approved",
               "Preclinical", "Positive Control")
)

star_dt <- merge(star_annot, m_all, by = "pert_key", all.x = TRUE)
star_dt[, dual_score := S1_mimic - S3_rev]
setorder(star_dt, -dual_score)
fwrite(star_dt[, .(Drug = pert_name, MOA, Clinical,
                   S1_z = round(S1_mimic, 2), S2_z = round(S2_mimic, 2),
                   S3_z = round(S3_rev, 2), Dual = round(dual_score, 2),
                   S1_cells = S1_cells_m, S2_cells = S2_cells_m, S3_cells = S3_cells_r)],
       "./cmap_results/Table1_Top12_Star_Candidates.tsv", sep = "\t")

# --- Panel A: S1 vs S3 双路径四象限散点图 ---
pA_dt <- m_all[!is.na(S1_mean_z) & !is.na(S3_mean_z)]
pA_dt[, cat := fifelse(pert_key %in% star_annot$pert_key, "Prioritized Candidate",
                       fifelse(S1_mean_z > 0 & S3_mean_z < 0 & grepl(cytotoxic_regex, pert_key), "Excluded Cytotoxic",
                               fifelse(S1_mean_z > 0 & S3_mean_z < 0, "Dual-Pathway Other", "Other Compound")))]

pA <- ggplot(pA_dt, aes(x = S1_mean_z, y = S3_mean_z)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#FFF5F5", alpha = 0.72) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_point(data = pA_dt[cat == "Other Compound"], color = "#D5D8DC", size = 0.85, alpha = 0.5) +
  geom_point(data = pA_dt[cat == "Dual-Pathway Other"], color = "#A9CCE3", size = 1.05, alpha = 0.6) +
  geom_point(data = pA_dt[cat == "Excluded Cytotoxic"], color = "#E59866", size = 1.5, alpha = 0.7) +
  geom_point(data = pA_dt[cat == "Prioritized Candidate"], color = "#C53030", size = 2.6, alpha = 0.95) +
  geom_text_repel(
    data = pA_dt[cat == "Prioritized Candidate"],
    aes(label = pert_name),
    color = "#9B1C1C", size = 2.85, fontface = "bold",
    box.padding = 0.5, point.padding = 0.3, force = 10,
    min.segment.length = 0.05, segment.size = 0.28, segment.alpha = 0.65,
    max.overlaps = Inf, max.time = 2, seed = 42
  ) +
  annotate("label", x = max(pA_dt$S1_mean_z, na.rm = TRUE) * 0.98, y = -0.35,
           label = "Dual-Pathway Target Zone\n(S1 Mimicker + S3 Reverser)",
           hjust = 1, vjust = 1, size = 2.85, fontface = "bold.italic",
           fill = "#FFF5F5", color = "#9B1C1C", label.size = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.06))) +
  labs(
    title = "A. Dual-Pathway Connectivity Landscape (n = 2,112 Shared Compounds)",
    x = "Pathway A: S1 Chronic Training Mean Z-score (Positive = Mimicker)",
    y = "Pathway B: S3 Disuse Atrophy Mean Z-score (Negative = Reverser)"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35)
  )

# --- Panel B: S1 vs S2 敏感性验证 ---
pB_dt <- m_all[!is.na(S1_mean_z) & !is.na(S2_mean_z)]
cor12 <- cor.test(pB_dt$S1_mean_z, pB_dt$S2_mean_z, method = "spearman")
pB_dt[, is_star := pert_key %in% star_annot$pert_key]

pB <- ggplot(pB_dt, aes(x = S1_mean_z, y = S2_mean_z)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#777777", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#777777", linewidth = 0.35) +
  geom_point(data = pB_dt[is_star == FALSE], color = "#90A4AE", size = 0.85, alpha = 0.35) +
  geom_smooth(method = "lm", color = "#1F4E78", fill = "#AED6F1", linewidth = 0.9) +
  geom_point(data = pB_dt[is_star == TRUE], color = "#C53030", size = 2.4, alpha = 0.95) +
  annotate("label", x = min(pB_dt$S1_mean_z, na.rm = TRUE) * 0.96,
           y = max(pB_dt$S2_mean_z, na.rm = TRUE) * 0.94,
           label = sprintf("Spearman \u03c1 = %.3f\nP < 1e-300\nn = %d compounds",
                           cor12$estimate, nrow(pB_dt)),
           hjust = 0, vjust = 1, size = 3.1, fontface = "bold",
           fill = "#F8F9FA", color = "#1F4E78", label.size = 0.3) +
  labs(
    title = "B. Sensitivity Validation: S1 Training vs S2 Resistance",
    x = "S1 Chronic Training Mean Z-score",
    y = "S2 Chronic Resistance Mean Z-score"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35)
  )

# Panel C: connectivity scores for the 12 curated compounds.
hm_long <- melt(
  star_dt[, .(Drug = pert_name, MOA, Clinical,
              `S1\nTraining` = S1_mimic,
              `S2\nResistance` = S2_mimic,
              `S3\nDisuse` = S3_rev)],
  id.vars = c("Drug", "MOA", "Clinical"),
  variable.name = "Layer", value.name = "Z"
)
hm_long[, Drug_Label := paste0(Drug, "  [", MOA, "]")]
ord_labels <- star_dt[, paste0(pert_name, "  [", MOA, "]")]
hm_long[, Drug_Label := factor(Drug_Label, levels = rev(ord_labels))]
hm_long[, txt_col := ifelse(abs(Z) >= 8.5, "#FFFFFF", "#1A1A1A")]

pC <- ggplot(hm_long, aes(x = Layer, y = Drug_Label, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.65) +
  geom_text(aes(label = sprintf("%+.2f", Z), color = txt_col), size = 3.15, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#2B6CB0", mid = "#FFFFFF", high = "#C53030",
    midpoint = 0, limits = c(-13, 13), name = "Best\nZ-score"
  ) +
  labs(
    title = "C. Prioritized Non-Cytotoxic Repurposing Candidates Across S1 / S2 / S3 (with PPAR\u03b4 Positive Control)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    axis.text.x = element_text(face = "bold", size = 9.5, color = "#1A1A1A"),
    axis.text.y = element_text(size = 9.2, color = "#1A1A1A"),
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold", size = 9)
  )

fig2 <- (pA | pB) / free(pC, side = "l") + plot_layout(heights = c(1.12, 1.0))
ggsave("./figures/Fig2_Module2.pdf", fig2, width = 14.2, height = 10.2, device = cairo_pdf)
ggsave("./figures/Fig2_Module2.png", fig2, width = 14.2, height = 10.2, dpi = 300, bg = "white")
cat("Fig 2 精修完成！\n")
