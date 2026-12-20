while (sink.number() > 0) sink()
library(data.table)

m_all <- fread("./cmap_results/CMap_S1_S2_S3_merged_fixed.tsv")

# 1. Define cytotoxic / antineoplastic exclusion list (transparent triage)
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

# 2. Dual-pathway intersection (S1 mimicry, S2 resistance replication, S3 reversal,
#    net directional consistency) and cytotoxic triage -> 307-compound non-cytotoxic pool
dual <- m_all[!is.na(S1_mimic) & !is.na(S3_rev) & !is.na(S2_mimic) &
                S1_mean_z > 0 & S3_mean_z < 0 &
                !grepl("^BRD-", pert_name, ignore.case = TRUE)]
dual[, dual_score := S1_mimic - S3_rev]
dual[, is_cytotoxic := grepl(cytotoxic_regex, pert_key)]
setorder(dual, -dual_score)

safe_cands <- dual[is_cytotoxic == FALSE]
fwrite(safe_cands, "./cmap_results/Table1_NonCytotoxic_DualPathway_Pool.tsv", sep = "\t")

# 3. Export Top 40 non-cytotoxic triage audit summary
sink("./cmap_triage_audit.txt")
cat("================== Module 2 Cytotoxic Triage Audit ==================\n")
cat(sprintf("Total named dual-pathway net-consistent compounds (S1/S2/S3): %d\n", nrow(dual)))
cat(sprintf("Excluded cytotoxic/antineoplastic compounds: %d\n", sum(dual$is_cytotoxic)))
cat(sprintf("Retained non-cytotoxic dual-pathway pool: %d\n\n", nrow(safe_cands)))
cat("--- Top 40 Non-Cytotoxic Dual-Pathway Candidates ---\n")
print(head(safe_cands[, .(
  Drug     = pert_name,
  S1_z     = round(S1_mimic, 2),
  S2_z     = round(S2_mimic, 2),
  S3_z     = round(S3_rev, 2),
  Dual     = round(dual_score, 2),
  S1_cells = S1_cells_m,
  S2_cells = S2_cells_m,
  S3_cells = S3_cells_r
)], 40))
sink()
cat("Module 2 cytotoxic triage complete! Retained", nrow(safe_cands), "non-cytotoxic candidates.\n")
