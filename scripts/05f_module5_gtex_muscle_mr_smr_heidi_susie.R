################################################################################
# Module 5F: Cross-Tissue GTEx v8 Skeletal Muscle MR, SMR-HEIDI, & SuSiE-COLOC
# Companion to 05c_module5_eqtlgen_mr_coloc.R (Primary Blood eQTLGen MR + COLOC)
# Reference Specifications:
#   - Manuscript Sections 2.6, 2.7, 3.5.1, 3.5.2 & Table 3
#   - Supplementary Methods Sections S2 & S3; Supplementary Tables S8 & S10C
# Environment: R 4.6.2 (Windows 11 x64)
# Packages: TwoSampleMR v0.7.15, ieugwasr v1.2.1, coloc v5.2.3, susieR v0.14.2,
#           httr, jsonlite, data.table, dplyr
# Requirement: Active IEU OpenGWAS JWT token in Sys.setenv(OPENGWAS_JWT = "...")
################################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(coloc)
  library(susieR)
  library(httr)
  library(jsonlite)
  library(data.table)
  library(dplyr)
})

OUT_DIR <- "./module5_results/mr_smr_coloc"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Check OpenGWAS JWT before API queries
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) {
  message("NOTE: Set Sys.setenv(OPENGWAS_JWT = 'your_token') before running online OpenGWAS queries.")
}

# ==============================================================================
# 1. CONFIGURATION: TARGETS, OUTCOMES, AND EXACT +/-500 kb GRCh37 WINDOWS (S10C)
# ==============================================================================
OUTCOMES <- c(
  ALM      = "ebi-a-GCST90000025",  # UKB Appendicular Lean Mass (n = 450,243)
  Grip_R   = "ukb-b-10215",         # UKB Right-Hand Grip Strength (n = 461,089)
  WalkPace = "ukb-b-4711"           # UKB Usual Walking Pace (n = 459,915)
)

# 5 targets with significant GTEx v8 Skeletal Muscle cis-eQTLs (n = 706)
GTEX_MUSCLE_TARGETS <- data.table(
  Gene       = c("GSK3B", "IKBKB", "HDAC2", "HDAC1", "RARG"),
  Gencode_ID = c("ENSG00000082701.14", "ENSG00000104365.13",
                 "ENSG00000196591.11", "ENSG00000116478.11",
                 "ENSG00000172819.16"),
  Direction  = c(-1, -1, -1, -1, +1)  # -1 = inhibitor, +1 = agonist
)

# 4 BH-FDR < 0.05 blood-MR ALM loci for SMR-HEIDI & multi-signal SuSiE-coloc
SMR_LOCI <- data.table(
  Gene        = c("GSK3B", "HDAC2", "PPARD", "ESR1"),
  eQTLGen_ID  = c("eqtl-a-ENSG00000082701", "eqtl-a-ENSG00000196591",
                  "eqtl-a-ENSG00000112033", "eqtl-a-ENSG00000091831"),
  Direction   = c(-1, -1, +1, +1),
  Region_37   = c("3:119427508-120427508", "6:113765287-114765287",
                  "6:34885243-35885243",   "6:151510254-152510254")
)

# ==============================================================================
# 2. EXPLORATORY GTEx v8 SKELETAL MUSCLE CROSS-TISSUE MR (15 TESTS; SECTION S2)
# ==============================================================================
fetch_gtex_muscle_eqtls <- function(gencode_id, tissue = "Muscle_Skeletal") {
  url <- paste0(
    "https://gtexportal.org/api/v2/association/singleTissueEqtl?",
    "gencodeId=", gencode_id,
    "&tissueSiteDetailId=", tissue,
    "&datasetId=gtex_v8&itemsPerPage=1000"
  )
  resp <- GET(url, timeout(60))
  stop_for_status(resp)
  dat <- fromJSON(content(resp, "text", encoding = "UTF-8"))$data
  if (is.null(dat) || length(dat) == 0) return(NULL)
  dt <- as.data.table(dat)
  dt <- dt[!is.na(snpId) & nzchar(snpId)]
  dt[, `:=`(
    SNP = snpId,
    beta.exposure = as.numeric(nes),
    se.exposure   = abs(as.numeric(nes)) / qnorm(1 - as.numeric(pValue) / 2),
    pval.exposure = as.numeric(pValue)
  )]
  dt[, F_stat := (beta.exposure / se.exposure)^2]
  dt[F_stat > 10]
}

run_gtex_muscle_mr <- function() {
  res_list <- list()
  for (i in seq_len(nrow(GTEX_MUSCLE_TARGETS))) {
    g   <- GTEX_MUSCLE_TARGETS$Gene[i]
    gid <- GTEX_MUSCLE_TARGETS$Gencode_ID[i]
    sgn <- GTEX_MUSCLE_TARGETS$Direction[i]
    cat(sprintf("[GTEx v8 Muscle] Querying %s (%s)...\n", g, gid))

    eq <- tryCatch(fetch_gtex_muscle_eqtls(gid), error = function(e) NULL)
    if (is.null(eq) || nrow(eq) == 0) next

    # LD clumping at r2 < 0.1, 250 kb, 1000G EUR (Section 2.6 / S2)
    clumped <- tryCatch(
      ld_clump(
        dplyr::tibble(rsid = eq$SNP, pval = eq$pval.exposure, id = g),
        clump_kb = 250, clump_r2 = 0.1, pop = "EUR"
      ),
      error = function(e) NULL
    )
    if (is.null(clumped) || nrow(clumped) == 0) next
    eq_clump <- eq[SNP %in% clumped$rsid]

    for (oname in names(OUTCOMES)) {
      oid <- OUTCOMES[[oname]]
      out_dat <- tryCatch(
        extract_outcome_data(snps = eq_clump$SNP, outcomes = oid),
        error = function(e) NULL
      )
      if (is.null(out_dat) || nrow(out_dat) == 0) next

      # Format exposure with alleles extracted from variantId (chr_pos_ref_alt_b38)
      parts <- tstrsplit(eq_clump$variantId, "_")
      exp_df <- data.frame(
        SNP                     = eq_clump$SNP,
        beta.exposure           = eq_clump$beta.exposure,
        se.exposure             = eq_clump$se.exposure,
        effect_allele.exposure  = parts[[4]],
        other_allele.exposure   = parts[[3]],
        eaf.exposure            = eq_clump$maf,
        pval.exposure           = eq_clump$pval.exposure,
        exposure                = paste0(g, "_GTEx_Muscle"),
        id.exposure             = g,
        samplesize.exposure     = 706,
        stringsAsFactors        = FALSE
      )
      hdat <- harmonise_data(exp_df, out_dat, action = 2)
      hdat <- hdat[hdat$mr_keep == TRUE, ]
      if (nrow(hdat) == 0) next

      methods_use <- if (nrow(hdat) == 1) "mr_wald_ratio" else "mr_ivw"
      mr_res <- mr(hdat, method_list = methods_use)
      mr_res$Gene         <- g
      mr_res$Outcome_Name <- oname
      mr_res$Mean_F       <- round(mean((hdat$beta.exposure / hdat$se.exposure)^2), 2)
      mr_res$Drug_Beta    <- sgn * mr_res$b
      res_list[[paste(g, oname, sep = "_")]] <- as.data.table(mr_res)
    }
  }
  if (length(res_list) == 0) return(data.table())
  out_dt <- rbindlist(res_list, fill = TRUE)
  out_dt[, BH_FDR_15tests := p.adjust(pval, method = "BH")]
  fwrite(out_dt, file.path(OUT_DIR, "GTEx_v8_Muscle_MR_15tests.tsv"), sep = "\t")
  out_dt
}

# ==============================================================================
# 3. SMR-HEIDI (SATTERTHWAITE APPROX) & MULTI-SIGNAL SuSiE-COLOC (SECTION S3)
# ==============================================================================
# Satterthwaite quadratic-form approximation for HEIDI heterogeneity test
# (Zhu et al., Nat Genet 2016; exact parameters in Supplementary Methods S3)
compute_smr_heidi <- function(df_locus, ld_mat, p_thresh = 1.57e-3,
                              r2_min = 0.05, r2_max = 0.90, max_snps = 20) {
  # Align alleles and select top cis-eQTL
  df_locus <- df_locus[is.finite(b_eqtl) & is.finite(se_eqtl) &
                       is.finite(b_gwas) & is.finite(se_gwas) &
                       se_eqtl > 0 & se_gwas > 0]
  df_locus[, z_eqtl := b_eqtl / se_eqtl]
  df_locus[, z_gwas := b_gwas / se_gwas]
  top_idx <- which.max(abs(df_locus$z_eqtl))
  top_snp <- df_locus$rsid[top_idx]

  # SMR point estimate & delta-method SE at top cis-eQTL
  b_smr  <- df_locus$b_gwas[top_idx] / df_locus$b_eqtl[top_idx]
  se_smr <- abs(b_smr) * sqrt((df_locus$se_gwas[top_idx] / df_locus$b_gwas[top_idx])^2 +
                              (df_locus$se_eqtl[top_idx] / df_locus$b_eqtl[top_idx])^2)
  t_smr  <- (b_smr / se_smr)^2
  p_smr  <- pchisq(t_smr, df = 1, lower.tail = FALSE)

  # Select HEIDI SNPs: P_eQTL < 1.57e-3 and 0.05 < r^2 < 0.90 with top cis-eQTL
  r_top <- ld_mat[top_snp, df_locus$rsid]
  r2_top <- r_top^2
  cand_idx <- which(df_locus$p_eqtl < p_thresh &
                    r2_top > r2_min & r2_top < r2_max &
                    df_locus$rsid != top_snp)
  cand_snps <- df_locus$rsid[cand_idx][order(df_locus$p_eqtl[cand_idx])]

  # Greedy LD pruning among HEIDI candidates (r^2 < 0.90, max 20 SNPs incl. top)
  sel_snps <- c(top_snp)
  for (s in cand_snps) {
    if (length(sel_snps) >= max_snps) break
    if (all(ld_mat[s, sel_snps]^2 < r2_max)) sel_snps <- c(sel_snps, s)
  }

  n_heidi <- length(sel_snps)
  if (n_heidi < 3) {
    return(list(top_snp = top_snp, b_smr = b_smr, se_smr = se_smr,
                p_smr = p_smr, n_heidi = n_heidi, p_heidi = NA_real_))
  }

  sub <- df_locus[match(sel_snps, rsid)]
  R   <- ld_mat[sel_snps, sel_snps]
  bxy <- sub$b_gwas / sub$b_eqtl
  d   <- bxy[-1] - bxy[1]

  # Covariance matrix of b_xy via delta method under shared-variant null
  m <- nrow(sub)
  V_bxy <- matrix(0, m, m)
  for (i in seq_len(m)) {
    for (j in seq_len(m)) {
      cov_g <- R[i, j] * sub$se_gwas[i] * sub$se_gwas[j]
      cov_e <- R[i, j] * sub$se_eqtl[i] * sub$se_eqtl[j]
      V_bxy[i, j] <- cov_g / (sub$b_eqtl[i] * sub$b_eqtl[j]) +
                     (b_smr^2) * cov_e / (sub$b_eqtl[i] * sub$b_eqtl[j])
    }
  }
  A   <- cbind(-1, diag(m - 1))
  V_d <- A %*% V_bxy %*% t(A)
  # Standardize d by diagonal variances & compute Satterthwaite P_HEIDI
  sd_d <- sqrt(pmax(diag(V_d), 1e-12))
  z_d  <- d / sd_d
  C_d  <- cov2cor(V_d)
  lam  <- pmax(eigen(C_d, symmetric = TRUE, only.values = TRUE)$values, 0)
  Q    <- sum(z_d^2)
  # Satterthwaite chi-square approximation: Q ~ a * chi^2_df
  tr1  <- sum(lam)
  tr2  <- sum(lam^2)
  a_s  <- tr2 / tr1
  df_s <- (tr1^2) / tr2
  p_heidi <- pchisq(Q / a_s, df = df_s, lower.tail = FALSE)

  list(top_snp = top_snp, b_smr = b_smr, se_smr = se_smr,
       p_smr = p_smr, n_heidi = n_heidi, p_heidi = p_heidi)
}

run_smr_heidi_and_susie <- function() {
  out_rows <- list()
  for (i in seq_len(nrow(SMR_LOCI))) {
    g    <- SMR_LOCI$Gene[i]
    eid  <- SMR_LOCI$eQTLGen_ID[i]
    reg  <- SMR_LOCI$Region_37[i]
    sgn  <- SMR_LOCI$Direction[i]
    cat(sprintf("\n[SMR-HEIDI & SuSiE] Processing %s (%s)...\n", g, reg))

    eq_reg <- as.data.table(associations(variants = reg, id = eid))
    gw_reg <- as.data.table(associations(variants = reg, id = OUTCOMES[["ALM"]]))
    m <- merge(
      eq_reg[, .(rsid, ea_e = ea, nea_e = nea, eaf_e = eaf, b_eqtl = beta, se_eqtl = se, p_eqtl = p, n_e = n)],
      gw_reg[, .(rsid, ea_g = ea, nea_g = nea, eaf_g = eaf, b_gwas = beta, se_gwas = se, p_gwas = p, n_g = n)],
      by = "rsid"
    )
    m <- m[!duplicated(rsid)]

    # Harmonize GWAS alleles to eQTLGen effect allele
    same <- (m$ea_e == m$ea_g & m$nea_e == m$nea_g)
    flip <- (m$ea_e == m$nea_g & m$nea_e == m$ea_g)
    m <- m[same | flip]
    m[flip == TRUE, `:=`(b_gwas = -b_gwas, eaf_g = 1 - eaf_g)]

    # External 1000G EUR LD matrix (n = 503) via ieugwasr::ld_matrix
    R_raw <- ld_matrix(m$rsid, pop = "EUR", with_alleles = TRUE)
    rn    <- rownames(R_raw)
    snps_ld <- sub("_.*", "", rn)
    ea_ld   <- sapply(strsplit(rn, "_"), `[`, 2)
    nea_ld  <- sapply(strsplit(rn, "_"), `[`, 3)

    m <- m[match(snps_ld, rsid)]
    flip_ld <- (m$ea_e == nea_ld & m$nea_e == ea_ld)
    sign_v  <- ifelse(flip_ld, -1, 1)
    R_aln   <- R_raw * outer(sign_v, sign_v)
    rownames(R_aln) <- colnames(R_aln) <- m$rsid

    # 1) SMR-HEIDI
    sh <- compute_smr_heidi(m, R_aln)

    # 2) Multi-signal SuSiE-coloc (L = 10 credible sets)
    d_eqtl <- list(
      beta = m$b_eqtl, varbeta = m$se_eqtl^2, snp = m$rsid,
      type = "quant", N = 31684, sdY = 1, LD = R_aln
    )
    d_gwas <- list(
      beta = m$b_gwas, varbeta = m$se_gwas^2, snp = m$rsid,
      type = "quant", N = 450243, sdY = 1, LD = R_aln
    )
    s1 <- tryCatch(runsusie(d_eqtl, L = 10), error = function(e) NULL)
    s2 <- tryCatch(runsusie(d_gwas, L = 10), error = function(e) NULL)
    cs1 <- if (!is.null(s1)) length(s1$sets$cs) else NA_integer_
    cs2 <- if (!is.null(s2)) length(s2$sets$cs) else NA_integer_
    max_h4 <- NA_real_
    if (!is.null(s1) && !is.null(s2) && cs1 > 0 && cs2 > 0) {
      sc <- coloc.susie(s1, s2)
      if (!is.null(sc$summary) && nrow(sc$summary) > 0) {
        max_h4 <- max(sc$summary$PP.H4.abf, na.rm = TRUE)
      }
    }

    out_rows[[g]] <- data.table(
      Gene              = g,
      Region_GRCh37     = reg,
      LD_Matched_SNPs   = nrow(m),
      Top_cis_eQTL      = sh$top_snp,
      b_SMR_eQTL        = round(sh$b_smr, 4),
      SE_SMR            = round(sh$se_smr, 4),
      Drug_Beta_SMR     = round(sgn * sh$b_smr, 4),
      P_SMR             = sh$p_smr,
      HEIDI_n_SNPs      = sh$n_heidi,
      P_HEIDI           = round(sh$p_heidi, 4),
      SuSiE_CS_eQTL_ALM = paste(cs1, "/", cs2),
      SuSiE_Max_PP_H4   = round(max_h4, 4)
    )
  }
  res_dt <- rbindlist(out_rows)
  fwrite(res_dt, file.path(OUT_DIR, "S10C_SMR_HEIDI_SuSiE_FineMapping.tsv"), sep = "\t")
  res_dt
}

# ==============================================================================
# 4. EXECUTION ENTRY POINT
# ==============================================================================
if (interactive()) {
  cat("Ready. Run run_gtex_muscle_mr() and run_smr_heidi_and_susie() with OPENGWAS_JWT set.\n")
} else {
  gtex_res <- run_gtex_muscle_mr()
  smr_res  <- run_smr_heidi_and_susie()
  print(gtex_res)
  print(smr_res)
}
