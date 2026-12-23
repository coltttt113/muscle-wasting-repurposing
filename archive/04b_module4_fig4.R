# ==============================================================================
# Module 4 - Step 2 (精修版): Fig 4 (PPI 细胞着色网络 + 三库通路富集气泡图)
# ==============================================================================
suppressPackageStartupMessages({
  library(igraph)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

dir.create("./figures", showWarnings = FALSE)
edges_dt <- fread("./module4_results/module4_ppi_edges.tsv")
node_dt  <- fread("./module4_results/module4_ppi_node_stats.tsv")
ek_df    <- fread("./module4_results/module4_KEGG.tsv")
ego_df   <- fread("./module4_results/module4_GO_BP.tsv")
ere_df   <- fread("./module4_results/module4_Reactome.tsv")

ct_labels <- c(
  "Type_I_Myofiber"  = "Type I Myofiber",
  "Satellite_Cells"  = "Satellite Cells",
  "FAPs"             = "FAPs",
  "Endothelial"      = "Endothelial",
  "Pericytes_SMCs"   = "Pericytes / SMCs",
  "Immune_Cells"     = "Immune Cells"
)
ct_pal <- c(
  "Type I Myofiber"  = "#2B5C8F",
  "Satellite Cells"  = "#E7298A",
  "FAPs"             = "#E6AB02",
  "Endothelial"      = "#1B9E77",
  "Pericytes / SMCs" = "#666666",
  "Immune Cells"     = "#7570B3"
)

# Panel A: STRING v12.0 PPI 网络
g <- graph_from_data_frame(edges_dt[, .(from_gene, to_gene, combined_score)],
                           directed = FALSE, vertices = node_dt$Gene)
g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

set.seed(42)
lay <- layout_with_fr(g)
coords <- data.table(Gene = V(g)$name, x = lay[, 1], y = lay[, 2])
coords <- merge(coords, node_dt, by = "Gene", sort = FALSE)
coords[, Cell_Label := ct_labels[Dominant_CT]]

el <- as.data.table(as_edgelist(g))
setnames(el, c("from", "to"))
el <- merge(el, coords[, .(from = Gene, x = x, y = y)], by = "from")
el <- merge(el, coords[, .(to = Gene, xend = x, yend = y)], by = "to")

pA <- ggplot() +
  geom_segment(data = el, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#CBD5E0", linewidth = 0.55, alpha = 0.75) +
  geom_point(data = coords, aes(x = x, y = y, size = Degree, fill = Cell_Label, stroke = ifelse(Hub_Consensus, 1.4, 0.5)),
             shape = 21, color = "#1A202C") +
  geom_label_repel(
    data = coords, aes(x = x, y = y, label = Gene),
    size = 3.1, fontface = "bold", color = "#1A202C",
    fill = alpha("white", 0.85), label.size = NA, label.padding = unit(0.12, "lines"),
    box.padding = 0.55, point.padding = 0.65, force = 3,
    segment.color = "#718096", segment.size = 0.35, max.overlaps = 30
  ) +
  scale_fill_manual(values = ct_pal, name = "Dominant Cell Type\n(Module 3 snRNA)") +
  scale_size_continuous(range = c(4.5, 12.0), breaks = c(2, 6, 10, 12), name = "STRING Degree") +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(
    title = "A. STRING v12.0 PPI Network of 15 Accessible Targets",
    subtitle = "Thick border = Consensus Hub (Degree/Betweenness or MCC top 25%); 55 edges (score >= 400)"
  ) +
  theme_void(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.subtitle = element_text(size = 8.5, color = "#4A5568", hjust = 0, margin = margin(b = 6)),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold", size = 8.5),
    legend.text = element_text(size = 8),
    plot.margin = margin(8, 8, 8, 8)
  ) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 4.5)))

# Panel B: 三库整合通路富集气泡图 (修复截断与图例圆点大小)
top_re <- ere_df[ID %in% c("R-HSA-350054", "R-HSA-1257604", "R-HSA-383280", "R-HSA-8943724", "R-HSA-1980143")][, DB := "Reactome"]
top_go <- ego_df[ID %in% c("GO:0141193", "GO:0009755", "GO:0071383", "GO:0045814", "GO:0040029")][, DB := "GO-BP"]
top_kg <- ek_df[ID %in% c("hsa04919", "hsa04613", "hsa04900", "hsa05417", "hsa04657")][, DB := "KEGG"]

enr_all <- rbindlist(list(top_re, top_go, top_kg), fill = TRUE)
enr_all[, negLogFDR := -log10(p.adjust)]
enr_all[, Clean_Desc := Description]
enr_all[ID == "GO:0045814", Clean_Desc := "Epigenetic negative regulation of gene expression"]
enr_all[ID == "hsa04900",   Clean_Desc := "Neuroendocrine signaling (HPA axis)"]
enr_all[, Axis := ifelse(grepl("AKT|PTEN|Notch|Nuclear|epigenetic|Thyroid|IL-17|Lipid", Clean_Desc, ignore.case = TRUE),
                         "Muscle / Exercise / Metabolic Axis", "Hormone / Immune Signaling")]
enr_all[, Label := paste0("[", DB, "] ", Clean_Desc)]
setorder(enr_all, negLogFDR)
enr_all[, Label := factor(Label, levels = unique(Label))]

pB <- ggplot(enr_all, aes(x = negLogFDR, y = Label, size = Count, fill = Axis)) +
  geom_point(shape = 21, color = "#1A202C", stroke = 0.5, alpha = 0.92) +
  scale_fill_manual(values = c("Muscle / Exercise / Metabolic Axis" = "#C0392B",
                               "Hormone / Immune Signaling" = "#4A90D9"),
                    name = "Pathway Relevance") +
  scale_size_continuous(range = c(3.5, 8.5), breaks = c(3, 5, 8), name = "Target Count") +
  labs(
    title = "B. Three-Way Pathway Enrichment (Reactome / GO-BP / KEGG)",
    subtitle = "Full human genome background (BH-FDR < 0.05); red = exercise/atrophy-relevant pathways",
    x = expression(-log[10]("BH-FDR")), y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5, color = "#4A5568"),
    axis.text.y = element_text(face = "bold", size = 8.4, color = "#1A202C"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold", size = 8.5),
    legend.text = element_text(size = 8)
  ) +
  guides(fill = guide_legend(override.aes = list(size = 4.5)))

fig4 <- pA | pB + plot_layout(widths = c(1.0, 1.25))
ggsave("./figures/Fig4_Module4_PPI_Enrichment.pdf", fig4, width = 16.0, height = 7.8, device = cairo_pdf)
ggsave("./figures/Fig4_Module4_PPI_Enrichment.png", fig4, width = 16.0, height = 7.8, dpi = 300, bg = "white")
cat("Fig 4 精修完成！\n")
