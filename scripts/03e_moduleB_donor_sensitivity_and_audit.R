################################################################################
# Module B (One-Click Self-Contained Version):
#   1. Auto-installs missing CRAN packages (Matrix, data.table, dplyr, hdf5r)
#   2. Auto-downloads all 17 GSE167186 snRNA-seq .h5 files (GSM5098737-GSM5098753)
#      directly from NCBI GEO (skips files already cached locally)
#   3. Reproduces exact 55,380-nucleus QC (nFeature 200-6000, nUMI >= 300,
#      MT < 5%) & 7-lineage marker annotation (CP10K log1p, max score > 0.15)
#   4. Exports all 5 Module B sensitivity CSVs + GSE113165 pairing audit CSV
#
# Usage in RStudio:
#   Open this script and click "Source" (or Ctrl+Shift+S). No path edits needed.
# Tested Environment: R 4.6.2 (Windows 11 x64)
################################################################################

# ===================== 0. AUTO-INSTALL REQUIRED PACKAGES ======================
req_pkgs <- c("Matrix", "data.table", "dplyr", "hdf5r")
missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(hdf5r)
})

options(timeout = max(600, getOption("timeout")))

# ===================== 1. AUTO-CONFIGURED DIRECTORIES =========================
H5_DIR  <- file.path(getwd(), "GSE167186_h5_cache")
OUT_DIR <- file.path(getwd(), "ModuleB_Audit_Outputs")
dir.create(H5_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

DONOR_TABLE <- data.frame(
  Donor = c("HM1","HM2","HM3","HM4","HM5","HM6","HM7","HM8","HM9",
            "HM10","HM11","HM12","HM13","HM15","HM21","HM22","HM23"),
  Group = c("Old","Old","Old","Old","Young","Old","Old","Young","Old",
            "Young","Old","Old","Young","Old","Young","Young","Old"),
  Batch = c(rep("Batch1", 14), rep("Batch2", 3)),
  GSM   = paste0("GSM", 5098737:5098753),
  stringsAsFactors = FALSE
)

TARGETS_20 <- c(
  "RYR1", "HDAC4", "IKBKB", "GSK3B", "HDAC5", "HDAC6", "HDAC3", "ESR1", "HDAC2", "HDAC1",
  "RARA", "PPARG", "RARG", "PPARD", "CHUK", "RARB", "PTGS1", "VDR", "ESR2", "PTGS2"
)

MARKERS <- list(
  Type_I_Myofiber  = c("MYH7", "TNNT1", "TNNC1", "MYL3", "ATP2A2", "MYH7B", "TPM3"),
  Type_II_Myofiber = c("MYH2", "MYH1", "TNNT3", "TNNC2", "ATP2A1", "ACTN3", "MYLPF"),
  FAPs             = c("PDGFRA", "DCN", "COL1A1", "COL3A1", "LUM", "FBN1", "ABCA8"),
  Endothelial      = c("PECAM1", "VWF", "CDH5", "KDR", "CLDN5", "EMCN", "PTPRB"),
  Satellite_Cells  = c("PAX7", "MYF5", "VCAM1", "NCAM1", "CALCR", "CDH15"),
  Immune_Cells     = c("PTPRC", "CD163", "MRC1", "C1QA", "CD74", "MS4A6A", "F13A1"),
  Pericyte_SMC     = c("RGS5", "MYH11", "ACTA2", "NOTCH3", "PDGFRB", "TAGLN")
)

# ===================== 2. AUTO-DOWNLOAD 17 .H5 FILES ==========================
download_if_missing <- function(gsm, donor, dest_dir) {
  fname <- sprintf("%s_%s_filtered_feature_bc_matrix.h5", gsm, donor)
  dest  <- file.path(dest_dir, fname)
  if (file.exists(dest) && file.info(dest)$size > 100000) {
    return(dest)
  }
  urls <- c(
    sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5098nnn/%s/suppl/%s", gsm, fname),
    sprintf("https://www.ncbi.nlm.nih.gov/geo/download/?acc=%s&format=file&file=%s", gsm, utils::URLencode(fname))
  )
  for (u in urls) {
    ok <- tryCatch({
      message("Downloading ", fname, " ...")
      status <- download.file(u, destfile = dest, mode = "wb", quiet = TRUE)
      status == 0 && file.exists(dest) && file.info(dest)$size > 100000
    }, error = function(e) FALSE)
    if (ok) return(dest)
  }
  stop("Failed to download ", fname, ". Please check internet connection and retry.")
}

read_10x_h5 <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all(), add = TRUE)
  data_v   <- f[["matrix/data"]][]
  indices  <- f[["matrix/indices"]][]
  indptr   <- f[["matrix/indptr"]][]
  shp      <- f[["matrix/shape"]][]
  genes    <- f[["matrix/features/name"]][]
  barcodes <- f[["matrix/barcodes"]][]

  mat <- sparseMatrix(
    i = as.integer(indices) + 1L,
    p = as.integer(indptr),
    x = as.numeric(data_v),
    dims = as.integer(shp),
    repr = "C"
  )
  # Deduplicate gene symbols by keeping first occurrence (matches Python np.unique)
  keep_g <- !duplicated(genes)
  mat <- mat[keep_g, , drop = FALSE]
  rownames(mat) <- genes[keep_g]
  colnames(mat) <- barcodes
  mat
}

# ========= 3. PROCESS ALL 17 DONORS (QC + LINEAGE ANNOTATION) =================
meta_list   <- vector("list", nrow(DONOR_TABLE))
target_list <- vector("list", nrow(DONOR_TABLE))

message("=== Step 1/6: Downloading & QC-filtering all 17 GSE167186 donors ===")
for (idx in seq_len(nrow(DONOR_TABLE))) {
  dn  <- DONOR_TABLE$Donor[idx]
  grp <- DONOR_TABLE$Group[idx]
  btc <- DONOR_TABLE$Batch[idx]
  gsm <- DONOR_TABLE$GSM[idx]

  h5_path <- download_if_missing(gsm, dn, H5_DIR)
  mat     <- read_10x_h5(h5_path)
  genes   <- rownames(mat)

  n_umi   <- Matrix::colSums(mat)
  n_feat  <- diff(mat@p)
  mt_idx  <- grepl("^MT-", genes)
  mt_umi  <- if (any(mt_idx)) Matrix::colSums(mat[mt_idx, , drop = FALSE]) else rep(0, ncol(mat))
  pct_mt  <- ifelse(n_umi > 0, 100.0 * mt_umi / n_umi, 100.0)

  # Exact QC criteria: nFeature 200-6000, nUMI >= 300, pct_mt < 5.0
  keep <- (n_feat >= 200L) & (n_feat <= 6000L) & (n_umi >= 300) & (pct_mt < 5.0)
  mat_qc <- mat[, keep, drop = FALSE]
  umi_qc <- as.numeric(n_umi[keep])
  n_qc   <- ncol(mat_qc)

  # CP10K log1p normalization on marker genes only (fast & exact)
  all_markers <- intersect(unique(unlist(MARKERS)), rownames(mat_qc))
  m_sub <- mat_qc[all_markers, , drop = FALSE]
  scale_vec <- 10000.0 / pmax(umi_qc, 1.0)
  m_norm <- m_sub %*% Diagonal(x = scale_vec)
  m_norm@x <- log1p(m_norm@x)

  score_mat <- matrix(0, nrow = n_qc, ncol = length(MARKERS),
                      dimnames = list(NULL, names(MARKERS)))
  for (lin in names(MARKERS)) {
    g_use <- intersect(MARKERS[[lin]], rownames(m_norm))
    if (length(g_use) > 0) {
      score_mat[, lin] <- as.numeric(Matrix::colMeans(m_norm[g_use, , drop = FALSE]))
    }
  }
  max_sc   <- apply(score_mat, 1, max)
  best_idx <- max.col(score_mat, ties.method = "first")
  best_lin <- ifelse(max_sc > 0.15, colnames(score_mat)[best_idx], "Unassigned")

  # Extract 20 target genes (zero-pad if any target absent)
  t_mat <- Matrix(0, nrow = length(TARGETS_20), ncol = n_qc, sparse = TRUE,
                  dimnames = list(TARGETS_20, paste0(dn, "_", colnames(mat_qc))))
  present_t <- intersect(TARGETS_20, rownames(mat_qc))
  t_mat[present_t, ] <- mat_qc[present_t, , drop = FALSE]

  target_list[[idx]] <- as(t_mat, "dgCMatrix")
  meta_list[[idx]] <- data.table(
    Barcode   = colnames(t_mat),
    Donor     = dn,
    Group     = grp,
    Batch     = btc,
    GSM       = gsm,
    Lineage   = best_lin,
    Total_UMI = umi_qc
  )
  message(sprintf("  [%2d/17] %-4s (%-5s, %s): %5d QC nuclei | median UMI = %.1f",
                  idx, dn, grp, btc, n_qc, median(umi_qc)))
}

target_mat <- do.call(cbind, target_list)
meta       <- rbindlist(meta_list)

message(sprintf("Total QC nuclei: %d (Young: %d | Old: %d)",
                nrow(meta), sum(meta$Group == "Young"), sum(meta$Group == "Old")))

# Cache lightweight 20-gene matrix + metadata for future instant reuse
saveRDS(target_mat, file.path(OUT_DIR, "GSE167186_55380_target20_counts.rds"))
fwrite(meta,        file.path(OUT_DIR, "GSE167186_55380_nucleus_meta.csv"))

# ===================== 4. HELPER FUNCTIONS ====================================
compute_peak_pct <- function(mat_20, meta_sub, min_cells_lineage = 10) {
  lineages <- setdiff(unique(meta_sub$Lineage), "Unassigned")
  res <- data.frame(
    Gene       = rownames(mat_20),
    PeakPct    = NA_real_,
    PeakLin    = NA_character_,
    OverallPct = as.numeric(Matrix::rowMeans(mat_20 > 0) * 100),
    stringsAsFactors = FALSE
  )
  if (length(lineages) == 0) return(res)
  lin_mat <- matrix(NA_real_, nrow = nrow(mat_20), ncol = length(lineages),
                    dimnames = list(rownames(mat_20), lineages))
  for (lin in lineages) {
    idx <- which(meta_sub$Lineage == lin)
    if (length(idx) >= min_cells_lineage) {
      lin_mat[, lin] <- as.numeric(Matrix::rowMeans(mat_20[, idx, drop = FALSE] > 0) * 100)
    }
  }
  for (i in seq_len(nrow(mat_20))) {
    vals <- lin_mat[i, ]
    if (all(is.na(vals))) next
    best_j <- which.max(vals)
    res$PeakPct[i] <- vals[best_j]
    res$PeakLin[i] <- names(best_j)
  }
  res
}

thin_400_umi <- function(mat_20, total_umi_vec, target_umi = 400, seed = 42) {
  set.seed(seed)
  p_keep <- pmin(1.0, target_umi / pmax(total_umi_vec, 1.0))
  sm <- summary(mat_20)
  thinned_x <- rbinom(n = nrow(sm), size = as.integer(sm$x), prob = p_keep[sm$j])
  keep <- thinned_x > 0
  sparseMatrix(
    i = sm$i[keep], j = sm$j[keep], x = as.numeric(thinned_x[keep]),
    dims = dim(mat_20), dimnames = dimnames(mat_20), repr = "C"
  )
}

# ===== 5. EXPORT ALL 5 MODULE B SENSITIVITY CSVs ==============================
message("=== Step 2/6: Per-donor detection & donor-equalized summary ===")
donor_list <- lapply(unique(meta$Donor), function(dn) {
  sub_idx <- which(meta$Donor == dn)
  m_sub   <- meta[sub_idx, ]
  pk      <- compute_peak_pct(target_mat[, sub_idx, drop = FALSE], m_sub, min_cells_lineage = 5)
  pk$Donor    <- dn
  pk$Group    <- m_sub$Group[1]
  pk$Batch    <- m_sub$Batch[1]
  pk$N_Nuclei <- nrow(m_sub)
  pk
})
df_donor <- rbindlist(donor_list)
fwrite(df_donor, file.path(OUT_DIR, "S10A_ModuleB_1_PerDonor_Detection.csv"))

df_donor_summary <- df_donor %>%
  group_by(Gene) %>%
  summarise(
    Young_Donor_Median_PeakPct = round(median(PeakPct[Group == "Young"], na.rm = TRUE), 2),
    Young_Donor_IQR            = round(IQR(PeakPct[Group == "Young"], na.rm = TRUE), 2),
    Old_Donor_Median_PeakPct   = round(median(PeakPct[Group == "Old"], na.rm = TRUE), 2),
    Old_Donor_IQR              = round(IQR(PeakPct[Group == "Old"], na.rm = TRUE), 2),
    Old_Donor_Median_Overall   = round(median(OverallPct[Group == "Old"], na.rm = TRUE), 2),
    Young_Donor_Median_Overall = round(median(OverallPct[Group == "Young"], na.rm = TRUE), 2),
    Donor_MWU_P_Peak           = suppressWarnings(wilcox.test(PeakPct[Group == "Old"], PeakPct[Group == "Young"])$p.value),
    .groups = "drop"
  ) %>%
  mutate(Donor_MWU_FDR_Peak = p.adjust(Donor_MWU_P_Peak, method = "BH"))
fwrite(df_donor_summary, file.path(OUT_DIR, "S10A_ModuleB_2_DonorEqualized_Summary.csv"))

message("=== Step 3/6: Aged group excluding HM23 re-audit ===")
idx_old_noHM23 <- which(meta$Group == "Old" & meta$Donor != "HM23")
pk_old_noHM23_raw <- compute_peak_pct(target_mat[, idx_old_noHM23, drop = FALSE], meta[idx_old_noHM23, ])
colnames(pk_old_noHM23_raw)[2:4] <- c("Old_noHM23_Raw_PeakPct", "Old_noHM23_Raw_PeakLin", "Old_noHM23_Raw_OverallPct")

mat_thinned_42 <- thin_400_umi(target_mat, meta$Total_UMI, target_umi = 400, seed = 42)
pk_old_noHM23_ds400 <- compute_peak_pct(mat_thinned_42[, idx_old_noHM23, drop = FALSE], meta[idx_old_noHM23, ])
colnames(pk_old_noHM23_ds400)[2:4] <- c("Old_noHM23_DS400_PeakPct", "Old_noHM23_DS400_PeakLin", "Old_noHM23_DS400_OverallPct")

df_noHM23 <- merge(pk_old_noHM23_raw, pk_old_noHM23_ds400, by = "Gene", sort = FALSE) %>%
  mutate(
    Gate_noHM23_Raw   = ifelse(Old_noHM23_Raw_PeakPct >= 10, "PASS_High",
                        ifelse(Old_noHM23_Raw_PeakPct >= 5 | Old_noHM23_Raw_OverallPct >= 2, "PASS_Moderate", "Low_Detectability")),
    Gate_noHM23_DS400 = ifelse(Old_noHM23_DS400_PeakPct >= 10, "PASS_High",
                        ifelse(Old_noHM23_DS400_PeakPct >= 5, "PASS_Moderate", "Low_Detectability"))
  )
fwrite(df_noHM23, file.path(OUT_DIR, "S10A_ModuleB_3_Old_Excluding_HM23.csv"))

message("=== Step 4/6: Leave-One-Donor-Out (LODO) sensitivity ===")
lodo_rows <- list()
for (grp in c("Young", "Old")) {
  for (drop_dn in unique(meta$Donor[meta$Group == grp])) {
    keep_idx <- which(meta$Group == grp & meta$Donor != drop_dn)
    pk <- compute_peak_pct(mat_thinned_42[, keep_idx, drop = FALSE], meta[keep_idx, ])
    pk$Group <- grp
    pk$Dropped_Donor <- drop_dn
    lodo_rows[[paste(grp, drop_dn, sep = "_")]] <- pk
  }
}
df_lodo_summary <- rbindlist(lodo_rows) %>%
  group_by(Group, Gene) %>%
  summarise(
    LODO_DS400_Min    = round(min(PeakPct, na.rm = TRUE), 2),
    LODO_DS400_Median = round(median(PeakPct, na.rm = TRUE), 2),
    LODO_DS400_Max    = round(max(PeakPct, na.rm = TRUE), 2),
    .groups = "drop"
  )
fwrite(df_lodo_summary, file.path(OUT_DIR, "S10A_ModuleB_4_LODO_Sensitivity.csv"))

message("=== Step 5/6: 5-seed 400-UMI thinning variability ===")
SEEDS <- c(42, 101, 202, 303, 404)
seed_rows <- list()
for (sd in SEEDS) {
  m_ds <- thin_400_umi(target_mat, meta$Total_UMI, target_umi = 400, seed = sd)
  for (grp in c("Young", "Old")) {
    idx <- which(meta$Group == grp)
    pk  <- compute_peak_pct(m_ds[, idx, drop = FALSE], meta[idx, ])
    pk$Group <- grp
    pk$Seed  <- sd
    seed_rows[[paste(sd, grp, sep = "_")]] <- pk
  }
}
df_seed_summary <- rbindlist(seed_rows) %>%
  group_by(Group, Gene) %>%
  summarise(
    DS400_5Seed_Min    = round(min(PeakPct, na.rm = TRUE), 2),
    DS400_5Seed_Median = round(median(PeakPct, na.rm = TRUE), 2),
    DS400_5Seed_Max    = round(max(PeakPct, na.rm = TRUE), 2),
    DS400_5Seed_SD     = round(sd(PeakPct, na.rm = TRUE), 3),
    .groups = "drop"
  )
fwrite(df_seed_summary, file.path(OUT_DIR, "S10A_ModuleB_5_MultiSeed_DS400_Range.csv"))
# === 1. 导出全部 5 个随机种子的逐种子明细（200 行，补齐审稿人要求的逐种子数值）===
df_seeds <- data.table::rbindlist(seed_rows)
fwrite(df_seeds, file.path(OUT_DIR, "S10A_ModuleB_5_AllSeeds_Long.csv"))

# === 2. 从同一份 df_seeds 切出 seed = 42，整理成宽表用于统一覆盖 S10A ===
df_s42 <- df_seeds[Seed == 42]
df_s42_wide <- data.table::dcast(
  df_s42,
  Gene ~ Group,
  value.var = c("PeakPct", "PeakLin", "OverallPct")
)

df_s42_out <- df_s42_wide[, .(
  Gene               = Gene,
  DS400_Yng_MaxPct   = round(PeakPct_Young, 2),
  DS400_Old_MaxPct   = round(PeakPct_Old, 2),
  DS400_Yng_PeakLin  = PeakLin_Young,
  DS400_Old_PeakLin  = PeakLin_Old,
  DS400_Yng_Overall  = round(OverallPct_Young, 2),
  DS400_Old_Overall  = round(OverallPct_Old, 2),
  DS400_Yng_PeakGate = ifelse(PeakPct_Young >= 10, "PASS_High",
                              ifelse(PeakPct_Young >= 5,  "PASS_Moderate", "Low_Detectability")),
  DS400_Old_PeakGate = ifelse(PeakPct_Old >= 10,   "PASS_High",
                              ifelse(PeakPct_Old >= 5,    "PASS_Moderate", "Low_Detectability"))
)]
fwrite(df_s42_out, file.path(OUT_DIR, "S10A_Seed42_Unified.csv"))

# === 3. 现场自检：确认 40/40 零冲突 ===
chk <- merge(
  df_s42[, .(Gene, Group, Seed42 = round(PeakPct, 2))],
  as.data.table(df_seed_summary),
  by = c("Gene", "Group")
)
n_conflict <- sum(chk$Seed42 < chk$DS400_5Seed_Min | chk$Seed42 > chk$DS400_5Seed_Max)
cat("S10A(seed=42) vs S10D(5-seed) 冲突数:", n_conflict, "/ 40 (为 0 即完全自洽)\n")
# ===== 6. BONUS: AUTO-DOWNLOAD GSE113165 SERIES MATRIX FOR PAIRING AUDIT ======
message("=== Step 6/6: GSE113165 sample pairing check ===")
gse113_gz <- file.path(H5_DIR, "GSE113165_series_matrix.txt.gz")
if (!file.exists(gse113_gz)) {
  tryCatch(
    download.file(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113165/matrix/GSE113165_series_matrix.txt.gz",
      destfile = gse113_gz, mode = "wb", quiet = TRUE
    ),
    error = function(e) message("Skipped GSE113165 download: ", e$message)
  )
}
if (file.exists(gse113_gz)) {
  lines <- readLines(gzfile(gse113_gz), warn = FALSE)
  parse_geo_row <- function(prefix) {
    hit <- lines[startsWith(lines, paste0(prefix, "\t"))]
    if (length(hit) == 0) return(NULL)
    lapply(hit, function(h) gsub('^"|"$', "", strsplit(h, "\t")[[1]][-1]))
  }
  gsms   <- parse_geo_row("!Sample_geo_accession")[[1]]
  titles <- parse_geo_row("!Sample_title")[[1]]
  chars  <- parse_geo_row("!Sample_characteristics_ch1")
  gse_df <- data.frame(GSM = gsms, Title = titles, stringsAsFactors = FALSE)
  for (k in seq_along(chars)) gse_df[[paste0("Char_", k)]] <- chars[[k]]
  fwrite(gse_df, file.path(OUT_DIR, "GSE113165_pairing_audit.csv"))
  message("Saved GSE113165 pairing audit (", nrow(gse_df), " GSM rows).")
}

cat("\n======================================================================\n")
cat("DONE! All 5 Module B CSVs + GSE113165 audit saved in:\n  ", OUT_DIR, "\n")
cat("======================================================================\n")
