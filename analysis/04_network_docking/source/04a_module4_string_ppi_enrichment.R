# ==============================================================================
# Module 4 - Step 1 (Phase 4-A): 15 靶点建档、STRING v12 PPI (含 MCC) 与三库富集
# ==============================================================================
options(timeout = 1800)
dir.create("./module4_results/string_cache", showWarnings = FALSE, recursive = TRUE)

bioc_pkgs <- c("STRINGdb", "clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, ask = FALSE, update = FALSE)
  }
}
cran_pkgs <- c("igraph", "data.table", "ggplot2", "ggrepel", "patchwork")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
}

suppressPackageStartupMessages({
  library(STRINGdb)
  library(igraph)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
  library(data.table)
})

# ------------------------------------------------------------------------------
# 1. 严格对接模块 3 表达可达性门控表，生成 module4_target_list.tsv (Table S4)
# ------------------------------------------------------------------------------
m3_gate <- fread("./module3_results/module3_drugability_filter.tsv")

uniprot_map <- c(
  "RYR1"  = "P21817", "HDAC4" = "P56524", "HDAC5" = "Q9UQL6", "HDAC6" = "Q9UBN7",
  "HDAC3" = "O15379", "HDAC2" = "Q92769", "HDAC1" = "Q13547", "GSK3B" = "P49841",
  "IKBKB" = "O14920", "CHUK"  = "O15111", "ESR1"  = "P03372", "PPARG" = "P37231",
  "RARA"  = "P10276", "RARG"  = "P13631", "PPARD" = "Q03181",
  "RARB"  = "P10826", "PTGS1" = "P23219", "PTGS2" = "P35354", "VDR"   = "P11473", "ESR2" = "Q92731"
)

m3_gate[, UniProt := uniprot_map[Gene]]
m3_gate[, Source := "DrugBank; ChEMBL"]
m3_gate[, Evidence_Level := "A"]
m3_gate[, Muscle_Accessible := Module4_Gate != "EXCLUDE_Low_Absent"]

final_targets <- m3_gate[Muscle_Accessible == TRUE]
fwrite(m3_gate, "./module4_results/module4_target_list_all20.tsv", sep = "\t")
fwrite(final_targets, "./module4_results/module4_target_list.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 2. STRING v12.0 PPI 网络构建 (置信度 >= 400) + Degree / Betweenness / MCC
# ------------------------------------------------------------------------------
message("正在拉取 STRING v12.0 人类 PPI 网络...")
string_db <- STRINGdb$new(
  version = "12.0", species = 9606,
  score_threshold = 400,
  input_directory = "./module4_results/string_cache"
)

mapped <- string_db$map(as.data.frame(final_targets[, .(Gene, Dominant_CT, Module4_Gate)]),
                        "Gene", removeUnmappedRows = TRUE)
edges_raw <- string_db$get_interactions(mapped$STRING_id)
edges_dt <- as.data.table(edges_raw)
# 映射回 HGNC Gene Symbol
id2gene <- setNames(mapped$Gene, mapped$STRING_id)
edges_dt[, from_gene := id2gene[from]]
edges_dt[, to_gene   := id2gene[to]]
edges_dt <- unique(edges_dt[!is.na(from_gene) & !is.na(to_gene) & from_gene != to_gene])
fwrite(edges_dt, "./module4_results/module4_ppi_edges.tsv", sep = "\t")

g <- graph_from_data_frame(edges_dt[, .(from_gene, to_gene, combined_score)],
                           directed = FALSE, vertices = final_targets$Gene)
g <-igraph:: simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

# 计算 Degree, Betweenness, Closeness 与 cytoHubba 标准 MCC (Maximal Clique Centrality)
deg <- degree(g, mode = "all")
btw <- betweenness(g, directed = FALSE, normalized = TRUE)
clo <- suppressWarnings(closeness(g, normalized = TRUE))

max_cliques <- max_cliques(g)
mcc_vals <- sapply(V(g)$name, function(v) {
  v_idx <- which(V(g)$name == v)
  cl_sizes <- sapply(max_cliques, function(cl) if (v_idx %in% as.numeric(cl)) length(cl) else 0)
  cl_sizes <- cl_sizes[cl_sizes > 1]
  if (length(cl_sizes) == 0) return(0)
  sum(factorial(cl_sizes - 1))
})

node_stat <- data.table(
  Gene        = V(g)$name,
  Degree      = as.numeric(deg),
  Betweenness = round(as.numeric(btw), 4),
  Closeness   = round(as.numeric(clo), 4),
  MCC         = round(as.numeric(mcc_vals), 1)
)
node_stat <- merge(node_stat, final_targets[, .(Gene, Drugs, Dominant_CT, Module4_Gate)], by = "Gene", all.x = TRUE)
node_stat[, Hub_DegBtw := Degree >= median(Degree) & Betweenness >= quantile(Betweenness, 0.75)]
node_stat[, Hub_MCC    := MCC >= quantile(MCC, 0.75) & MCC > 0]
node_stat[, Hub_Consensus := Hub_DegBtw | Hub_MCC]
setorder(node_stat, -Degree, -Betweenness)
fwrite(node_stat, "./module4_results/module4_ppi_node_stats.tsv", sep = "\t")

# 同步跑 0.7 高置信度敏感性统计
edges_700 <- edges_dt[combined_score >= 700]

# ------------------------------------------------------------------------------
# 3. 全基因组背景三库通路富集 (KEGG + GO-BP + Reactome, BH-FDR < 0.05)
# ------------------------------------------------------------------------------
genes <- unique(final_targets$Gene)
entrez_df <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
entrez_ids <- unique(entrez_df$ENTREZID)

message("正在运行 KEGG / GO-BP / Reactome 富集分析...")
ek <- tryCatch(
  enrichKEGG(entrez_ids, organism = "hsa", pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2),
  error = function(e) { message("KEGG 失败: ", e$message); NULL }
)
if (!is.null(ek)) ek <- setReadable(ek, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

ego <- enrichGO(entrez_ids, OrgDb = org.Hs.eg.db, ont = "BP",
                pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2, readable = TRUE)

ere <- tryCatch(
  enrichPathway(entrez_ids, organism = "human", pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2, readable = TRUE),
  error = function(e) { message("Reactome 失败: ", e$message); NULL }
)

ek_df  <- if (!is.null(ek))  as.data.table(ek)  else data.table()
ego_df <- if (!is.null(ego)) as.data.table(ego) else data.table()
ere_df <- if (!is.null(ere)) as.data.table(ere) else data.table()

if (nrow(ek_df) > 0)  fwrite(ek_df,  "./module4_results/module4_KEGG.tsv", sep = "\t")
if (nrow(ego_df) > 0) fwrite(ego_df, "./module4_results/module4_GO_BP.tsv", sep = "\t")
if (nrow(ere_df) > 0) fwrite(ere_df, "./module4_results/module4_Reactome.tsv", sep = "\t")

# ------------------------------------------------------------------------------
# 4. 输出审计日志 ./step4_1_audit.txt
# ------------------------------------------------------------------------------
sink("./step4_1_audit.txt")
cat("================ Module 4 · Step 1 (PPI & 三库富集) 审计 ================\n")
cat(sprintf("纳入可及 A 级靶点数: %d | 映射到 STRING 节点数: %d | 互作边数 (>=400): %d | 高置信边数 (>=700): %d\n\n",
            nrow(final_targets), nrow(mapped), ecount(g), nrow(edges_700)))

cat("--- [1] PPI 节点拓扑与 Hub 判定 (Degree / Betweenness / MCC) ---\n")
options(width = 220)
print(node_stat[, .(Gene, Degree, Betweenness, MCC, Hub_DegBtw, Hub_MCC, Dominant_CT)], row.names = FALSE)

cat(sprintf("\n--- [2] KEGG 显著富集条目数 (FDR < 0.05): %d (Top 15) ---\n", nrow(ek_df[p.adjust < 0.05])))
if (nrow(ek_df) > 0) print(head(ek_df[, .(ID, Description, Count, p.adjust = signif(p.adjust, 3), geneID)], 15), row.names = FALSE)

cat(sprintf("\n--- [3] GO-BP 显著富集条目数 (FDR < 0.05): %d (Top 15) ---\n", nrow(ego_df[p.adjust < 0.05])))
if (nrow(ego_df) > 0) print(head(ego_df[, .(ID, Description, Count, p.adjust = signif(p.adjust, 3), geneID)], 15), row.names = FALSE)

cat(sprintf("\n--- [4] Reactome 显著富集条目数 (FDR < 0.05): %d (Top 15) ---\n", nrow(ere_df[p.adjust < 0.05])))
if (nrow(ere_df) > 0) print(head(ere_df[, .(ID, Description, Count, p.adjust = signif(p.adjust, 3), geneID)], 15), row.names = FALSE)
sink()

cat("Network and enrichment analysis complete. Summary: ./step4_1_audit.txt\n")
