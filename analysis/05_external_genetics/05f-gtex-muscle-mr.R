# Exploratory GTEx MR; blood SMR/HEIDI approximations (NOT official SMR); SuSiE.
# No proxy substitutions. Use GRCh37 EUR reference for local LD.
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(coloc); library(susieR)
  library(httr); library(jsonlite); library(data.table); library(dplyr)
})

MR_V3_DIR <- "./module5_results_v3/mr"
OUT_DIR   <- "./module5_results_v3/mr_smr_coloc"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
event_path <- file.path(OUT_DIR,"events.tsv")
audit_event <- function(key, stage, detail) {
  fwrite(data.table(Key=key,Stage=stage,Detail=as.character(detail)),event_path,sep="\t",append=file.exists(event_path))
}
mr_methods <- function(n) {
  stopifnot(n>0)
  if(n==1) "mr_wald_ratio" else if(n==2) "mr_ivw" else c("mr_ivw","mr_egger_regression","mr_weighted_median")
}
if(length(list.files(OUT_DIR))) stop("Archive previous mr_smr_coloc output first")
if(!file.exists(file.path(MR_V3_DIR,"COMPLETE"))) stop("Complete 05c first")
audit_event("05f","START",as.character(Sys.time()))
get_ld <- function(ids) {
  base <- Sys.getenv("LD_BFILE"); bin <- Sys.getenv("PLINK_BIN")
  if(nzchar(base) || nzchar(bin)) {
    if(!nzchar(base)||!file.exists(bin)||!all(file.exists(paste0(base,c(".bed",".bim",".fam"))))) stop("Invalid PLINK_BIN or LD_BFILE")
    return(ieugwasr::ld_matrix_local(ids,bfile=base,plink_bin=bin,with_alleles=TRUE))
  }
  if(length(ids)>500) stop("Local LD required for ",length(ids)," SNPs: set PLINK_BIN and LD_BFILE")
  ieugwasr::ld_matrix(ids,pop="EUR",with_alleles=TRUE)
}
read_api <- function(url) {
  r <- httr::RETRY("GET",url,httr::timeout(60),times=3,quiet=TRUE)
  httr::stop_for_status(r)
  ans <- jsonlite::fromJSON(httr::content(r,"text",encoding="UTF-8"))
  if(is.null(ans$data)) stop("Missing API data field")
  ans
}
if (nchar(Sys.getenv("OPENGWAS_JWT")) < 20) {
  stop("OPENGWAS_JWT is required. Set it in the local environment before running the analysis.")
}

# ==============================================================================
# 0. HARMONIZATION HELPER + EMBEDDED UNIT SELF-TEST
# ==============================================================================
is_palindromic_pair <- function(a1, a2) {
  a1 <- toupper(a1); a2 <- toupper(a2)
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
  (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

harmonize_locus_alleles <- function(dt, drop_palindromic = TRUE) {
  d <- copy(dt)
  d[, `:=`(
    ea_e  = toupper(ea_e),  nea_e = toupper(nea_e),
    ea_g  = toupper(ea_g),  nea_g = toupper(nea_g)
  )]
  d[, is_palin := is_palindromic_pair(ea_e, nea_e)]
  d[, is_same  := (ea_e == ea_g & nea_e == nea_g)]
  d[, is_flip  := (ea_e == nea_g & nea_e == ea_g)]
  if (drop_palindromic) {
    d <- d[!is_palin & (is_same | is_flip)]
  } else {
    d <- d[is_same | is_flip]
  }
  # Flip AFTER filtering using column stored inside d (never a pre-filter external vector!)
  d[is_flip == TRUE, `:=`(b_gwas = -b_gwas, eaf_g = ifelse(is.na(eaf_g), NA_real_, 1 - eaf_g))]
  d
}

# Unit self-test: same, incompatible (dropped), flip, palindromic (dropped)
test_in <- data.table(
  rsid   = c("rs_same", "rs_incompat", "rs_flip", "rs_palin"),
  ea_e   = c("A", "A", "C", "A"),
  nea_e  = c("G", "G", "T", "T"),
  ea_g   = c("A", "C", "T", "A"),
  nea_g  = c("G", "T", "C", "T"),
  b_gwas = c(0.10, 0.20, 0.30, 0.40),
  eaf_g  = c(0.20, 0.30, 0.25, 0.45)
)
test_out <- harmonize_locus_alleles(test_in, drop_palindromic = TRUE)
stopifnot(
  identical(test_out$rsid, c("rs_same", "rs_flip")),
  abs(test_out[rsid == "rs_same", b_gwas] - 0.10) < 1e-12,
  abs(test_out[rsid == "rs_flip", b_gwas] - (-0.30)) < 1e-12,
  abs(test_out[rsid == "rs_flip", eaf_g]  - 0.75) < 1e-12
)
cat("[Self-Test PASS] Allele harmonization verified on same / flip / incompatible / palindromic rows.\n")

# ==============================================================================
# 1. LOAD TARGETS & OUTCOMES
# ==============================================================================
OUTCOMES <- c(
  ALM      = "ebi-a-GCST90000025",
  Grip_R   = "ukb-b-10215",
  WalkPace = "ukb-b-4711"
)
OUT_N <- c(ALM = 450243, Grip_R = 461089, WalkPace = 459915)

target_path <- file.path(MR_V3_DIR, "target_grch37_boundaries.tsv")
if (!file.exists(target_path)) stop("Run 05c-blood-cis-mr.R first to generate target_grch37_boundaries.tsv.")
TARGETS_15 <- fread(target_path)

# ==============================================================================
# 2. EXPLORATORY GTEx v8 SKELETAL MUSCLE MR ACROSS ALL 15 TARGETS
# ==============================================================================
resolve_gtex_v26_id <- function(ensg_base) {
  url <- paste0("https://gtexportal.org/api/v2/reference/gene?geneId=", ensg_base, "&gencodeVersion=v26")
  dat <- read_api(url)$data
  if(!length(dat)) return(NA_character_)
  ids <- unique(dat$gencodeId[sub("\\..*$","",dat$gencodeId)==ensg_base])
  if(length(ids)!=1L) stop("Unresolved or ambiguous GENCODE ID")
  ids[[1]]
}

fetch_gtex_muscle_eqtls <- function(gencode_id, tissue = "Muscle_Skeletal") {
  url <- paste0(
    "https://gtexportal.org/api/v2/association/singleTissueEqtl?",
    "gencodeId=", gencode_id,
    "&tissueSiteDetailId=", tissue,
    "&datasetId=gtex_v8&itemsPerPage=1000"
  )
  pages <- list()
  for(page in 0:999) {
    obj <- read_api(paste0(url,"&page=",page))
    part <- as.data.table(obj$data)
    if(!nrow(part)) break
    if(!all(c("variantId","snpId","nes","pValue") %in% names(part))) stop("Unexpected GTEx schema")
    if(page && identical(part$variantId,pages[[page]]$variantId)) stop("Repeated GTEx page")
    pages[[page+1L]] <- part
    total <- obj$pagingInfo$numberOfPages
    if(length(total) && page+1>=total) break
    if(!length(total) && nrow(part)<1000) break
    if(page==999) stop("GTEx pagination incomplete")
  }
  if(!length(pages)) return(NULL)
  dt <- rbindlist(pages,fill=TRUE)
  dt <- dt[order(pValue)][!duplicated(snpId)]
  dt <- dt[is.finite(pValue)&pValue>=0&pValue<=1]
  dt <- dt[!is.na(snpId) & nzchar(snpId)]
  if (nrow(dt) == 0) return(NULL)

  p_safe <- pmax(as.numeric(dt$pValue), .Machine$double.xmin)
  z_val  <- qnorm(p_safe / 2, lower.tail = FALSE)
  dt[, `:=`(
    SNP           = snpId,
    beta.exposure = as.numeric(nes),
    se.exposure   = abs(as.numeric(nes)) / z_val,
    pval.exposure = as.numeric(pValue)
  )]
  dt <- dt[is.finite(beta.exposure) & is.finite(se.exposure) & se.exposure > 0]
  dt[, F_stat := (beta.exposure / se.exposure)^2]
  dt[F_stat > 10]
}

run_gtex_muscle_mr <- function() {
  res_list   <- list()
  avail_list <- list()

  for (i in seq_len(nrow(TARGETS_15))) {
    g    <- TARGETS_15$Gene[i]
    ensg <- TARGETS_15$ENSG[i]
    sgn  <- TARGETS_15$MoA_Sign[i]
    gid <- tryCatch(resolve_gtex_v26_id(ensg),error=function(e)e)
    if(inherits(gid,"error")) {audit_event(g,"ID_error",conditionMessage(gid));avail_list[[g]]<-data.table(Gene=g,Status="ID_error");next}
    cat(sprintf("[GTEx v8 Muscle %2d/15] %s -> %s...\n", i, g, ifelse(is.na(gid), "NOT_FOUND", gid)))
    if (is.na(gid)) {
      avail_list[[g]] <- data.table(Gene = g, Gencode_v26 = NA_character_, n_eligible_eqtl = 0L, n_clumped = 0L, Status = "GencodeID_not_resolved")
      next
    }

    eq <- tryCatch(fetch_gtex_muscle_eqtls(gid),error=function(e)e)
    if(inherits(eq,"error")) {audit_event(g,"GTEx_error",conditionMessage(eq));avail_list[[g]]<-data.table(Gene=g,Status="GTEx_error");next}
    if (is.null(eq) || nrow(eq) == 0) {
      avail_list[[g]] <- data.table(Gene = g, Gencode_v26 = gid, n_eligible_eqtl = 0L, n_clumped = 0L, Status = "No_eligible_muscle_eQTL")
      next
    }

    if (nrow(eq) == 1) {
      eq_clump <- eq
    } else {
      clumped <- tryCatch(
        ld_clump(dplyr::tibble(rsid = eq$SNP, pval = eq$pval.exposure, id = g),
                 clump_kb = 250, clump_r2 = 0.1, pop = "EUR"),
        error=function(e)e)
      if(inherits(clumped,"error")) {audit_event(g,"clump_error",conditionMessage(clumped));avail_list[[g]]<-data.table(Gene=g,Status="clump_error");next}
      if (is.null(clumped) || nrow(clumped) == 0) {
        avail_list[[g]] <- data.table(Gene = g, Gencode_v26 = gid, n_eligible_eqtl = nrow(eq), n_clumped = 0L, Status = "Clump_empty")
        next
      }
      eq_clump <- eq[SNP %in% clumped$rsid]
    }
    avail_list[[g]] <- data.table(Gene = g, Gencode_v26 = gid, n_eligible_eqtl = nrow(eq), n_clumped = nrow(eq_clump), Status = "OK")

    parts <- tstrsplit(eq_clump$variantId, "_")
    if(length(parts)<4) stop("Invalid variantId")
    eaf_vec <- rep(NA_real_,nrow(eq_clump)) # MAF does not identify ALT frequency
    exp_df <- data.frame(
      SNP                    = eq_clump$SNP,
      beta.exposure          = eq_clump$beta.exposure,
      se.exposure            = eq_clump$se.exposure,
      effect_allele.exposure = parts[[4]],
      other_allele.exposure  = parts[[3]],
      eaf.exposure           = eaf_vec,
      pval.exposure          = eq_clump$pval.exposure,
      exposure               = paste0(g, "_GTEx_Muscle"),
      id.exposure            = g,
      samplesize.exposure    = 706,
      stringsAsFactors       = FALSE
    )

    for (oname in names(OUTCOMES)) {
      oid <- OUTCOMES[[oname]]
      key <- paste(g,oname)
      out_dat <- tryCatch(extract_outcome_data(snps=exp_df$SNP,outcomes=oid,proxies=FALSE),error=function(e)e)
      if(inherits(out_dat,"error")) {audit_event(key,"outcome_error",conditionMessage(out_dat));next}
      if(is.null(out_dat)||!nrow(out_dat)) {audit_event(key,"outcome","no direct match");next}

      # action = 3 drops all palindromic SNPs so GTEx MAF vs ALT ambiguity can never flip signs
      hdat_all <- tryCatch(harmonise_data(exp_df, out_dat, action = 3), error = function(e) {
        audit_event(key,"harmonise_error",conditionMessage(e))
        NULL
      })
      if (is.null(hdat_all) || nrow(hdat_all) == 0) next
      n_palin_drop <- sum(!hdat_all$mr_keep & hdat_all$palindromic, na.rm = TRUE)
      hdat <- hdat_all[hdat_all$mr_keep == TRUE, ]
      if(!nrow(hdat)) {audit_event(key,"harmonise","none retained");next}

      methods_use <- if (nrow(hdat) == 1) "mr_wald_ratio" else "mr_ivw"
      mr_res <- tryCatch(mr(hdat,method_list=methods_use),error=function(e){audit_event(key,"MR_error",conditionMessage(e));NULL})
      if(is.null(mr_res)||!nrow(mr_res)) next
      mr_dt  <- as.data.table(mr_res)
      mr_dt[, `:=`(
        Gene            = g,
        Outcome_Name    = oname,
        n_Palin_Dropped = n_palin_drop,
        Mean_F          = round(mean((hdat$beta.exposure / hdat$se.exposure)^2), 2),
        Drug_Beta       = round(sgn * b, 5),
        P_raw           = pval
      )]
      res_list[[paste(g, oname, sep = "_")]] <- mr_dt
    }
    Sys.sleep(0.25)
  }

  avail_dt <- rbindlist(avail_list, fill = TRUE)
  fwrite(avail_dt, file.path(OUT_DIR, "GTEx_v8_Muscle_availability_15targets.tsv"), sep = "\t")
  if (length(res_list) == 0) return(list(res = data.table(), avail = avail_dt))

  out_dt <- rbindlist(res_list, fill = TRUE)
  out_dt[, BH_FDR_muscle := p.adjust(P_raw, method = "BH")]
  fwrite(out_dt, file.path(OUT_DIR, "GTEx_v8_Muscle_MR_v3.tsv"), sep = "\t")
  list(res = out_dt, avail = avail_dt)
}

# ==============================================================================
# 3. SMR-HEIDI (FIXED ALIGNMENT) & SuSiE-COLOC (WITH ERROR LOGGING)
# ==============================================================================
compute_smr_heidi <- function(df_locus, ld_mat, p_thresh = 1.57e-3,
                              r2_min = 0.05, r2_max = 0.90, max_snps = 20) {
  df_locus <- df_locus[is.finite(b_eqtl) & is.finite(se_eqtl) &
                       is.finite(b_gwas) & is.finite(se_gwas) &
                       se_eqtl > 0 & se_gwas > 0]
  df_locus[, z_eqtl := b_eqtl / se_eqtl]
  df_locus[, z_gwas := b_gwas / se_gwas]
  top_idx <- which.max(abs(df_locus$z_eqtl))
  top_snp <- df_locus$rsid[top_idx]

  b_smr  <- df_locus$b_gwas[top_idx] / df_locus$b_eqtl[top_idx]
  se_smr <- sqrt(df_locus$se_gwas[top_idx]^2 + b_smr^2*df_locus$se_eqtl[top_idx]^2)/abs(df_locus$b_eqtl[top_idx])
  t_smr  <- (b_smr / se_smr)^2
  p_smr  <- pchisq(t_smr, df = 1, lower.tail = FALSE)

  r_top  <- ld_mat[top_snp, df_locus$rsid]
  r2_top <- r_top^2
  cand_idx <- which(df_locus$p_eqtl < p_thresh &
                    r2_top > r2_min & r2_top < r2_max &
                    df_locus$rsid != top_snp)
  cand_snps <- df_locus$rsid[cand_idx][order(df_locus$p_eqtl[cand_idx])]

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
  A    <- cbind(-1, diag(m - 1))
  V_d  <- A %*% V_bxy %*% t(A)
  sd_d <- sqrt(pmax(diag(V_d), 1e-12))
  z_d  <- d / sd_d
  C_d  <- cov2cor(V_d)
  lam  <- pmax(eigen(C_d, symmetric = TRUE, only.values = TRUE)$values, 0)
  Q    <- sum(z_d^2)
  tr1  <- sum(lam)
  tr2  <- sum(lam^2)
  a_s  <- tr2 / tr1
  df_s <- (tr1^2) / tr2
  p_heidi <- pchisq(Q / a_s, df = df_s, lower.tail = FALSE)

  list(top_snp = top_snp, b_smr = b_smr, se_smr = se_smr,
       p_smr = p_smr, n_heidi = n_heidi, p_heidi = p_heidi)
}

run_smr_heidi_and_susie <- function() {
  mr_path <- file.path(MR_V3_DIR, "mr_primary_and_sensitivity_v3.tsv")
  if (!file.exists(mr_path)) stop("Run 05c-blood-cis-mr.R first.")
  mr_v3 <- fread(mr_path)

  # Select all ALM loci with MR_P_raw < 0.05 in Primary 100kb, Sens 500kb, or Exploratory 5e-6
  hits <- mr_v3[Outcome_Name=="ALM" & is.finite(MR_P_raw) & MR_P_raw<.05]
  loci_genes <- unique(hits$Gene)
  if (length(loci_genes) == 0) {
    message("No ALM loci reached P < 0.05 in v3 MR.")
    return(data.table())
  }

  out_rows <- list()
  for (g in loci_genes) {
    tryCatch({
    t_row <- TARGETS_15[Gene == g]
    eid   <- t_row$eqtl_id
    sgn   <- t_row$MoA_Sign
    reg   <- sprintf("%s:%d-%d", t_row$Chr_37, max(1L, t_row$Start_37 - 500000L), t_row$End_37 + 500000L)
    cat(sprintf("\n[SMR-HEIDI & SuSiE v3] Processing %s (%s)...\n", g, reg))

    eq_reg <- as.data.table(associations(proxies = 0, variants = reg, id = eid))
    gw_reg <- as.data.table(associations(proxies = 0, variants = reg, id = OUTCOMES[["ALM"]]))
    m <- merge(
      eq_reg[!duplicated(rsid), .(rsid, ea_e = ea, nea_e = nea, eaf_e = as.numeric(eaf),
                                  b_eqtl = as.numeric(beta), se_eqtl = as.numeric(se),
                                  p_eqtl = as.numeric(p), n_e = if ("n" %in% names(eq_reg)) as.numeric(n) else NA_real_)],
      gw_reg[!duplicated(rsid), .(rsid, ea_g = ea, nea_g = nea, eaf_g = as.numeric(eaf),
                                  b_gwas = as.numeric(beta), se_gwas = as.numeric(se),
                                  p_gwas = as.numeric(p), n_g = if ("n" %in% names(gw_reg)) as.numeric(n) else NA_real_)],
      by = "rsid"
    )
    n_merged <- nrow(m)
    m <- harmonize_locus_alleles(m, drop_palindromic = TRUE)
    n_harm <- nrow(m)
    m <- m[is.finite(b_eqtl)&is.finite(b_gwas)&is.finite(se_eqtl)&is.finite(se_gwas)&se_eqtl>0&se_gwas>0&b_eqtl!=0]
    if(nrow(m)<20) stop("Too few harmonized SNPs")
    R_raw <- get_ld(m$rsid)
    if(is.null(R_raw)||nrow(R_raw)<20||!identical(rownames(R_raw),colnames(R_raw))) stop("Insufficient or unordered LD")

    rn      <- rownames(R_raw)
    parts   <- strsplit(rn, "_")
    snps_ld <- sapply(parts, `[`, 1)
    ea_ld   <- toupper(sapply(parts, `[`, 2))
    nea_ld  <- toupper(sapply(parts, `[`, 3))

    idx_m <- match(snps_ld, m$rsid)
    keep_idx <- !is.na(idx_m) & !duplicated(snps_ld)
    R_raw   <- R_raw[keep_idx, keep_idx, drop = FALSE]
    snps_ld <- snps_ld[keep_idx]; ea_ld <- ea_ld[keep_idx]; nea_ld <- nea_ld[keep_idx]
    m_aln   <- m[idx_m[keep_idx]]

    same_ld <- (m_aln$ea_e == ea_ld  & m_aln$nea_e == nea_ld)
    flip_ld <- (m_aln$ea_e == nea_ld & m_aln$nea_e == ea_ld)
    ok_ld <- (same_ld | flip_ld) %in% TRUE
    if(sum(ok_ld)<20) stop("Fewer than 20 allele-compatible LD variants")
    m_aln   <- m_aln[ok_ld]
    R_raw   <- R_raw[ok_ld, ok_ld, drop = FALSE]
    sign_v  <- ifelse(flip_ld[ok_ld], -1, 1)
    R_aln   <- R_raw * outer(sign_v, sign_v)
    rownames(R_aln) <- colnames(R_aln) <- m_aln$rsid
    stopifnot(identical(rownames(R_aln), m_aln$rsid), identical(colnames(R_aln), m_aln$rsid))

    stopifnot(all(is.finite(R_aln)),isSymmetric(R_aln,tol=1e-6))
    sh <- compute_smr_heidi(m_aln,R_aln)

    n_e_use <- if (any(is.finite(m_aln$n_e) & m_aln$n_e > 0)) round(median(m_aln$n_e[is.finite(m_aln$n_e) & m_aln$n_e > 0])) else 31684
    n_g_use <- if (any(is.finite(m_aln$n_g) & m_aln$n_g > 0)) round(median(m_aln$n_g[is.finite(m_aln$n_g) & m_aln$n_g > 0])) else OUT_N[["ALM"]]

    d_eqtl <- list(beta = m_aln$b_eqtl, varbeta = m_aln$se_eqtl^2, snp = m_aln$rsid,
                   type = "quant", N = n_e_use, sdY = 1, LD = R_aln)
    d_gwas <- list(beta = m_aln$b_gwas, varbeta = m_aln$se_gwas^2, snp = m_aln$rsid,
                   type = "quant", N = n_g_use, sdY = 1, LD = R_aln)

    e1 <- NA_character_; e2 <- NA_character_
    s1 <- tryCatch(runsusie(d_eqtl, L = 10), error = function(e) { e1 <<- conditionMessage(e); NULL })
    s2 <- tryCatch(runsusie(d_gwas, L = 10), error = function(e) { e2 <<- conditionMessage(e); NULL })
    cs1 <- if (!is.null(s1)) length(s1$sets$cs) else NA_integer_
    cs2 <- if (!is.null(s2)) length(s2$sets$cs) else NA_integer_
    max_h4 <- NA_real_
    if (!is.null(s1) && !is.null(s2) && cs1 > 0 && cs2 > 0) {
      sc <- tryCatch(coloc.susie(s1,s2),error=function(e){audit_event(g,"coloc.susie_error",conditionMessage(e));NULL})
      if (!is.null(sc$summary) && nrow(sc$summary) > 0) {
        if(any(is.finite(sc$summary$PP.H4.abf))) max_h4 <- max(sc$summary$PP.H4.abf, na.rm = TRUE)
      }
    }

    out_rows[[g]] <- data.table(
      Gene=g, Trigger=paste(unique(hits[Gene==g,Spec]),collapse="|"),
      Primary_hit=any(hits[Gene==g,Spec]=="Primary_100kb_5e8_r01"),
      Method="Exploratory approximation; not official SMR/HEIDI",
      Region_GRCh37     = reg,
      n_Merged          = n_merged,
      n_Harmonized      = n_harm,
      LD_Matched_SNPs   = nrow(m_aln),
      Top_cis_eQTL      = sh$top_snp,
      b_SMR_eQTL        = round(sh$b_smr, 4),
      SE_SMR            = round(sh$se_smr, 4),
      Drug_Beta_SMR     = round(sgn * sh$b_smr, 4),
      P_SMR             = signif(sh$p_smr, 4),
      HEIDI_n_SNPs      = sh$n_heidi,
      P_HEIDI           = round(sh$p_heidi, 4),
      SuSiE_CS_eQTL_ALM = paste(cs1, "/", cs2),
      SuSiE_Max_PP_H4   = round(max_h4, 4),
      SuSiE_eQTL_Status = ifelse(is.na(e1), "OK", paste0("ERR: ", e1)),
      SuSiE_ALM_Status  = ifelse(is.na(e2), "OK", paste0("ERR: ", e2))
    )
    },error=function(e){audit_event(g,"locus_error",conditionMessage(e));out_rows[[g]] <<- data.table(Gene=g,Error=conditionMessage(e))})
    Sys.sleep(.3)
  }

  res_dt <- rbindlist(out_rows, fill = TRUE)
  fwrite(res_dt, file.path(OUT_DIR, "S10C_ApproxSMR_HEIDI_SuSiE_v3.tsv"), sep = "\t")
  res_dt
}

# ==============================================================================
# 4. RUN & WRITE AUDIT SUMMARY
# ==============================================================================
gtex_out <- run_gtex_muscle_mr()
smr_out  <- run_smr_heidi_and_susie()

audit_path <- "./module5_results_v3/step5_4_gtex_smr_audit_v3.txt"
sink(audit_path)
options(width = 240)
cat("GTEx v8 skeletal muscle MR and preliminary regional diagnostics\n")
cat("\n--- [1] GTEx v8 Skeletal Muscle eQTL Availability (All 15 Targets) ---\n")
print(gtex_out$avail, row.names = FALSE)
cat("\n--- [2] GTEx v8 Skeletal Muscle MR (action = 3, palindromic dropped) ---\n")
if (nrow(gtex_out$res) > 0) {
  print(gtex_out$res[order(P_raw), .(Gene, Outcome_Name, nsnp, n_Palin_Dropped, Mean_F, method,
                                     Drug_Beta, se, P_raw = signif(P_raw, 4),
                                     BH_FDR = signif(BH_FDR_muscle, 4))], row.names = FALSE)
} else cat("(No valid GTEx Muscle MR results)\n")
cat("\n--- [3] SMR-HEIDI & SuSiE-COLOC (ALM loci with MR_P_raw < 0.05 in v3) ---\n")
if (nrow(smr_out) > 0) print(smr_out, row.names = FALSE) else cat("(No ALM loci tested)\n")
sink()

cat("\nGTEx muscle analysis complete. Summary:", audit_path, "\n")
