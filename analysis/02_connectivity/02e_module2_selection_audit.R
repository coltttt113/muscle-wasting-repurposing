# Reproducibility audit of the original Module 2 selection; does not reselect drugs.
# Usage: Rscript 02e_module2_selection_audit.R <merged.tsv> <original_pool.tsv> <original_panel.tsv> <output_directory>
# No package dependencies; no downloads or modifications of input files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) args <- c(
  './cmap_results/CMap_S1_S2_S3_merged_fixed.tsv',
  './cmap_results/Table1_NonCytotoxic_DualPathway_Pool.tsv',
  './cmap_results/Table1_Top12_Star_Candidates.tsv',
  './cmap_results/selection_audit')
stopifnot(length(args) == 4L)
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                                     na.strings = c('', 'NA'), quote = '', comment.char = '')
m <- read_tsv(args[1]); original <- read_tsv(args[2]); panel <- read_tsv(args[3]); out <- args[4]
stopifnot(!anyDuplicated(m$pert_key), !anyDuplicated(original$pert_key), !anyDuplicated(tolower(panel$Drug)))
# Exact exclusion list from 02c (a name-based list, not an experimental safety screen).
exclusion <- paste0('^(triptolide|mitoxantrone|doxorubicin|epirubicin|daunorubicin|idarubicin|',
  'actinomycin-d|topotecan|irinotecan|camptothecin|sn-38|etoposide|teniposide|',
  'paclitaxel|docetaxel|vincristine|vinblastine|vinorelbine|cisplatin|carboplatin|',
  'gemcitabine|cytarabine|cladribine|fludarabine|fluorouracil|methotrexate|',
  'bortezomib|carfilzomib|ixazomib|aphidicolin|ouabain|digoxin|digitoxin|',
  'palbociclib|dinaciclib|alvocidib|selumetinib|trametinib|cobimetinib|',
  'azd-5438|r-547|bms-387032|at-7519|at-9283|wz-3105|kin001-055|gdc-0199|',
  'ag-14361|fulvestrant|imatinib|dasatinib|nilotinib|sunitinib|sorafenib|',
  'erlotinib|gefitinib|lapatinib|crizotinib|venetoclax|olaparib|rucaparib)$')
eligible <- with(m, !is.na(S1_mimic) & !is.na(S2_mimic) & !is.na(S3_rev) &
  S1_mean_z > 0 & S3_mean_z < 0 & !grepl('^BRD-', pert_name, ignore.case = TRUE))
d <- m[which(eligible), ]; d$dual_score <- d$S1_mimic - d$S3_rev
d$name_list_excluded <- grepl(exclusion, d$pert_key)
d <- d[order(-d$dual_score, method = 'radix'), ]; d$rank_before_name_exclusion <- seq_len(nrow(d))
p <- d[!d$name_list_excluded, ]; p$pool_rank <- seq_len(nrow(p))
# Preserve the explicitly listed historical panel in 02d; do not equate it with an automatic top 12.
historical <- c('tretinoin','vorinostat','dantrolene','kenpaullone','diclofenac','genistein',
  'sb-216763','pioglitazone','maxacalcitol','calcitriol','bms-345541','gw-501516')
stopifnot(setequal(historical, tolower(panel$Drug)), all(historical %in% p$pert_key))
stopifnot(identical(p$pert_key, original$pert_key),
  isTRUE(all.equal(p$dual_score, original$dual_score, tolerance = 1e-12)),
  nrow(d) == 339L, nrow(p) == 307L)
p$selected_panel <- p$pert_key %in% historical
p$panel_rank <- NA_integer_; p$panel_rank[p$selected_panel] <- seq_len(sum(p$selected_panel))
p$score_only_top12 <- p$pool_rank <= 12L
p$within_observed_panel_rank_range <- p$pool_rank <= max(p$pool_rank[p$selected_panel])
p$selection_label <- ifelse(p$pert_key == 'gw-501516', 'Mechanistic reference compound',
                            ifelse(p$selected_panel, 'Curated exploratory candidate', 'Not prioritized'))
p$S2_mean_positive <- p$S2_mean_z > 0
stopifnot(sum(p$selected_panel) == 12L, sum(p$selected_panel & p$score_only_top12) == 5L,
  max(p$pool_rank[p$selected_panel]) == 39L, sum(!p$S2_mean_positive[p$selected_panel]) == 3L)
fields <- c('pool_rank','pert_key','pert_name','dual_score','selected_panel','panel_rank','selection_label',
  'score_only_top12','within_observed_panel_rank_range','S1_mimic','S1_mean_z','S2_mimic','S2_mean_z',
  'S2_mean_positive','S3_rev','S3_mean_z','S1_n_m','S2_n_m','S3_n_r','S1_n_r','S2_n_r','S3_n_m',
  'S1_cells_m','S2_cells_m','S3_cells_r','S1_cells_r','S2_cells_r','S3_cells_m')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
export <- function(x, name) write.table(x, file.path(out, name), sep = '\t', quote = FALSE, row.names = FALSE, na = 'NA')
export(p[, fields], 'Module2_full_ranked_pool.tsv')
export(p[p$within_observed_panel_rank_range, fields], 'Module2_top39_audit.tsv')
export(p[p$selected_panel | p$score_only_top12, fields], 'Module2_curated_vs_score_top12.tsv')
export(d[d$name_list_excluded, c('rank_before_name_exclusion','pert_key','pert_name','dual_score','name_list_excluded')], 'Module2_name_list_exclusions.tsv')
cat('PASS: original pool and ranking reproduced. 339 eligible, 32 list-excluded, 307 retained.\n',
    '12 manually curated compounds; rank range 2-39; 5 overlap score-only top 12.\n',
    '3 selected compounds have negative S2 mean; top39 is a descriptive range only.\n', sep = '')
