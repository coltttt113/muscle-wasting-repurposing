# Whole-blood cis-eQTL Mendelian randomization. Gene coordinates and fallback sample sizes are specified in the source.
# Primary: 100 kb, p < 5e-8, r2 < .1. Direct SNP matches only.
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(coloc)
  library(data.table);  library(dplyr)
})

out_dir <- "./module5_results_v3/mr"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
event_path <- file.path(out_dir,"events.tsv")
audit_event <- function(key, stage, detail) {
  fwrite(data.table(Key=key,Stage=stage,Detail=as.character(detail)),event_path,sep="\t",append=file.exists(event_path))
}
mr_methods <- function(n) {
  stopifnot(n>0)
  if(n==1) "mr_wald_ratio" else if(n==2) "mr_ivw" else c("mr_ivw","mr_egger_regression","mr_weighted_median")
}
audit_event("05c","START",as.character(Sys.time()))
if(file.exists(file.path(out_dir,"COMPLETE"))) stop("Archive previous completed mr directory before rerunning")
jwt <- Sys.getenv("OPENGWAS_JWT")
if (nchar(jwt) < 20) stop("OPENGWAS_JWT is required. Set it in the local environment before running the analysis.")
u_info <- tryCatch(ieugwasr::user(), error = function(e) NULL)
cat("OpenGWAS connection:", if (!is.null(u_info)) "OK" else "FAILED (check token/network)", "\n")
if (is.null(u_info)) stop("OpenGWAS API connection failed.")

# 1. 15 Targets with verified Ensembl GRCh37 coordinates (matching OpenGWAS eqtl-a-* build)
target_df <- data.table(
  Gene     = c("HDAC1","HDAC4","PPARG","GSK3B","HDAC3","PPARD","HDAC2","ESR1",
               "IKBKB","CHUK","RARG","RARA","HDAC5","RYR1","HDAC6"),
  ENSG     = c("ENSG00000116478","ENSG00000068024","ENSG00000132170","ENSG00000082701",
               "ENSG00000171720","ENSG00000112033","ENSG00000196591","ENSG00000091831",
               "ENSG00000104365","ENSG00000213341","ENSG00000172819","ENSG00000131759",
               "ENSG00000108840","ENSG00000196218","ENSG00000094631"),
  Chr_37   = c("1","2","3","3","5","6","6","6","8","10","12","17","17","19","X"),
  Start_37 = c(32757684L, 239969864L, 12328867L, 119540168L, 141000448L,
               35310335L, 114254192L, 151977807L, 42128820L, 101948057L,
               53604353L, 38465432L,  42154114L,  38924339L, 48659784L),
  End_37   = c(32799227L, 240323343L, 12475843L, 119813294L, 141016416L,
               35395955L, 114292312L, 152450754L, 42189978L, 101989353L,
               53625993L, 38513895L,  42201070L,  39078204L, 48683392L),
  Drug     = c("vorinostat","vorinostat","pioglitazone/genistein","kenpaullone/SB-216763",
               "vorinostat","GW-501516(Ctrl)","vorinostat","genistein",
               "BMS-345541","BMS-345541","tretinoin","tretinoin",
               "vorinostat","dantrolene","vorinostat"),
  MoA_Sign = c(-1, -1, +1, -1, -1, +1, -1, +1, -1, -1, +1, +1, -1, -1, -1)
)
target_df[, eqtl_id := paste0("eqtl-a-", ENSG)]
fwrite(target_df, file.path(out_dir, "target_grch37_boundaries.tsv"), sep = "\t")

# 2. UK Biobank outcomes & true sample sizes
outcomes <- c(
  ALM      = "ebi-a-GCST90000025",
  Grip_R   = "ukb-b-10215",
  WalkPace = "ukb-b-4711"
)
default_out_n <- c(ALM = 450243, Grip_R = 461089, WalkPace = 459915)

out_meta <- tryCatch(as.data.table(ieugwasr::gwasinfo(unname(outcomes))), error = function(e) data.table())
if (nrow(out_meta) > 0) fwrite(out_meta, file.path(out_dir, "gwas_outcomes_meta_v3.tsv"), sep = "\t")

get_outcome_n <- function(oname, oid) {
  if (nrow(out_meta) > 0 && "sample_size" %in% names(out_meta)) {
    v <- out_meta[id == oid, sample_size][1]
    if (!is.na(v) && is.finite(as.numeric(v)) && as.numeric(v) > 0) return(as.numeric(v))
  }
  unname(default_out_n[[oname]])
}

# Retry wrapper so API errors are logged explicitly and never confused with 0 SNPs
api_retry <- function(expr_fn, label = "API", max_tries = 3, sleep_sec = 1.5) {
  last_err <- NULL
  for (k in seq_len(max_tries)) {
    res <- tryCatch(
      list(ok = TRUE, val = expr_fn()),
      error = function(e) list(ok = FALSE, err = conditionMessage(e))
    )
    if (res$ok) return(res)
    last_err <- res$err
    message(sprintf("  [Retry %d/%d] %s failed: %s", k, max_tries, label, last_err))
    Sys.sleep(sleep_sec * k)
  }
  list(ok = FALSE, err = last_err, val = NULL)
}

# 3. Four cleanly separated cis-MR specifications
specs <- data.table(
  Spec      = c("Primary_100kb_5e8_r01",
                "Sens_100kb_5e8_r001",
                "Sens_500kb_5e8_r01",
                "Exploratory_100kb_5e6_r01"),
  Window_bp = c(100000L, 100000L, 500000L, 100000L),
  P_Thresh  = c(5e-8, 5e-8, 5e-8, 5e-6),
  Clump_r2  = c(0.1, 0.001, 0.1, 0.1),
  Clump_kb  = c(1000L, 1000L, 1000L, 1000L)
)

# 4. Cache raw ±500 kb cis-eQTL associations once per gene
cis_cache <- list()
query_log <- list()

for (i in seq_len(nrow(target_df))) {
  g     <- target_df$Gene[i]
  eid   <- target_df$eqtl_id[i]
  chr_g <- target_df$Chr_37[i]
  st_g  <- target_df$Start_37[i]
  en_g  <- target_df$End_37[i]

  if (chr_g == "X") {
    message(sprintf("[%2d/15] %s is on chrX (eQTLGen is autosomal-only; skipping).", i, g))
    query_log[[g]] <- data.table(Gene = g, ENSG = target_df$ENSG[i], Chr_37 = chr_g,
                                 Status = "Skipped_chrX_autosomal_only",
                                 n_raw_500kb = 0L, n_p5e8_100kb = 0L, n_p5e8_500kb = 0L, n_p5e6_100kb = 0L)
    next
  }

  reg_500 <- sprintf("%s:%d-%d", chr_g, max(1L, st_g - 500000L), en_g + 500000L)
  message(sprintf("[%2d/15] Querying cis ±500kb for %s (%s | %s)...", i, g, eid, reg_500))
  qres <- api_retry(function() as.data.table(ieugwasr::associations(proxies = 0, variants = reg_500, id = eid)),
                    label = paste0(g, "_cis500kb"))
  if (!qres$ok) {
    query_log[[g]] <- data.table(Gene = g, ENSG = target_df$ENSG[i], Chr_37 = chr_g,
                                 Status = paste0("API_ERROR: ", qres$err),
                                 n_raw_500kb = NA_integer_, n_p5e8_100kb = NA_integer_,
                                 n_p5e8_500kb = NA_integer_, n_p5e6_100kb = NA_integer_)
    next
  }
  dt <- qres$val
  if (is.null(dt) || nrow(dt) == 0) {
    query_log[[g]] <- data.table(Gene = g, ENSG = target_df$ENSG[i], Chr_37 = chr_g,
                                 Status = "No_Variants_in_eQTLGen",
                                 n_raw_500kb = 0L, n_p5e8_100kb = 0L, n_p5e8_500kb = 0L, n_p5e6_100kb = 0L)
    next
  }

  pos_col <- intersect(c("position", "pos"), names(dt))[1]
  if (is.na(pos_col)) stop("No position/pos column in ieugwasr::associations output.")
  dt[, chr_clean := sub("^chr", "", as.character(chr))]
  dt[, pos_num   := as.numeric(get(pos_col))]
  dt[, p_num     := as.numeric(p)]
  dt[, beta_num  := as.numeric(beta)]
  dt[, se_num    := as.numeric(se)]
  dt[, eaf_num   := as.numeric(eaf)]
  dt[, n_num     := if ("n" %in% names(dt)) as.numeric(n) else NA_real_]

  # Strict chromosome & finite value check
  dt <- dt[chr_clean == chr_g & is.finite(pos_num) & is.finite(beta_num) &
           is.finite(se_num) & se_num>0 & is.finite(p_num) & p_num>=0 & p_num<=1 & !is.na(rsid) & nzchar(rsid)]
  dt <- dt[order(p_num)][!duplicated(rsid)]
  dt[, dist_bp := pmax(0, st_g - pos_num, pos_num - en_g)]
  dt[, F_stat  := (beta_num / se_num)^2]

  cis_cache[[g]] <- dt
  query_log[[g]] <- data.table(
    Gene         = g,
    ENSG         = target_df$ENSG[i],
    Chr_37       = chr_g,
    Status       = "OK",
    n_raw_500kb  = nrow(dt),
    n_p5e8_100kb = sum(dt$dist_bp <= 100000 & dt$p_num < 5e-8 & dt$F_stat > 10),
    n_p5e8_500kb = sum(dt$dist_bp <= 500000 & dt$p_num < 5e-8 & dt$F_stat > 10),
    n_p5e6_100kb = sum(dt$dist_bp <= 100000 & dt$p_num < 5e-6 & dt$F_stat > 10)
  )
  Sys.sleep(0.25)
}
query_log_dt <- rbindlist(query_log, fill = TRUE)
fwrite(query_log_dt, file.path(out_dir, "cis_query_availability_log.tsv"), sep = "\t")

# 5. Run all 4 cis-MR specifications
all_iv_list   <- list()
all_mr_list   <- list()
all_sens_list <- list()
all_loo_list  <- list()
all_drop_log  <- list()

for (s_idx in seq_len(nrow(specs))) {
  sp      <- specs$Spec[s_idx]
  win_bp  <- specs$Window_bp[s_idx]
  p_thr   <- specs$P_Thresh[s_idx]
  r2_thr  <- specs$Clump_r2[s_idx]
  kb_thr  <- specs$Clump_kb[s_idx]
  message(sprintf("\n================ Running Spec: %s (±%dkb, P<%g, r2<%g) ================",
                  sp, win_bp / 1000, p_thr, r2_thr))

  for (i in seq_len(nrow(target_df))) {
    g     <- target_df$Gene[i]
    drug  <- target_df$Drug[i]
    msign <- target_df$MoA_Sign[i]
    eid   <- target_df$eqtl_id[i]
    dt    <- cis_cache[[g]]
    if (is.null(dt) || nrow(dt) == 0) next

    sub_cis <- dt[dist_bp <= win_bp & p_num < p_thr & F_stat > 10]
    if (nrow(sub_cis) == 0) {
      all_drop_log[[paste(sp, g, sep = "_")]] <- data.table(
        Spec = sp, Gene = g, n_pre_clump = 0L, n_clumped = 0L, Note = "No_cis_IV_passing_threshold"
      )
      next
    }

    # LD clumping within cis window (skip API clump call if only 1 SNP)
    if (nrow(sub_cis) == 1) {
      kept_snps <- sub_cis$rsid
    } else {
      cl_res <- api_retry(
        function() ieugwasr::ld_clump(
          dplyr::tibble(rsid = sub_cis$rsid, pval = sub_cis$p_num, id = eid),
          clump_kb = kb_thr, clump_r2 = r2_thr, pop = "EUR"
        ),
        label = paste0(sp, "_", g, "_clump")
      )
      if (!cl_res$ok || is.null(cl_res$val) || nrow(cl_res$val) == 0) {
        all_drop_log[[paste(sp, g, sep = "_")]] <- data.table(
          Spec = sp, Gene = g, n_pre_clump = nrow(sub_cis), n_clumped = 0L,
          Note = paste0("Clump_failed_or_empty: ", ifelse(is.null(cl_res$err), "0 rows", cl_res$err))
        )
        next
      }
      kept_snps <- cl_res$val$rsid
    }

    iv_sub <- sub_cis[rsid %in% kept_snps]
    # Hard verification: every single IV MUST be on target chr and within declared cis window
    stopifnot(all(iv_sub$chr_clean == target_df$Chr_37[i]),
              all(iv_sub$dist_bp <= win_bp),
              all(iv_sub$p_num < p_thr),
              all(iv_sub$F_stat > 10))

    exp_dat <- data.frame(
      SNP                    = iv_sub$rsid,
      beta.exposure          = iv_sub$beta_num,
      se.exposure            = iv_sub$se_num,
      effect_allele.exposure = iv_sub$ea,
      other_allele.exposure  = iv_sub$nea,
      eaf.exposure           = iv_sub$eaf_num,
      pval.exposure          = iv_sub$p_num,
      chr.exposure           = iv_sub$chr_clean,
      pos.exposure           = iv_sub$pos_num,
      samplesize.exposure    = ifelse(is.na(iv_sub$n_num), 31684, iv_sub$n_num),
      exposure               = paste0(g, "_eQTLGen"),
      id.exposure            = eid,
      F_stat                 = iv_sub$F_stat,
      dist_bp                = iv_sub$dist_bp,
      stringsAsFactors       = FALSE
    )

    iv_record <- as.data.table(exp_dat)
    iv_record[, `:=`(Spec = sp, Gene = g, Genome_Build = "GRCh37",
                     Window_bp = win_bp, P_Thresh = p_thr, Clump_r2 = r2_thr)]
    all_iv_list[[paste(sp, g, sep = "_")]] <- iv_record

    # Extract 3 UKB outcomes
    out_res <- api_retry(
      function() extract_outcome_data(snps = exp_dat$SNP, outcomes = unname(outcomes), proxies = FALSE),
      label = paste0(sp, "_", g, "_outcomes")
    )
    key <- paste(sp,g,sep="/")
    if (!out_res$ok || is.null(out_res$val) || nrow(out_res$val)==0) {
      audit_event(key,"outcome",if(out_res$ok) "no direct matches" else out_res$err); next
    }
    out_dat <- out_res$val

    harm_all <- tryCatch(harmonise_data(exp_dat,out_dat,action=2),error=function(e){audit_event(key,"harmonise_error",conditionMessage(e)); NULL})
    if(is.null(harm_all)) next
    for (oname in names(outcomes)) {
      oid   <- outcomes[[oname]]
      sub_a <- harm_all[harm_all$id.outcome == oid, ]
      n_matched <- nrow(sub_a)
      n_palin_drop <- if (n_matched > 0) sum(!sub_a$mr_keep & sub_a$palindromic, na.rm = TRUE) else 0L
      sub_h <- sub_a[sub_a$mr_keep == TRUE, ]
      key <- paste(sp,g,oname,sep="/")
      if (!nrow(sub_h)) { audit_event(key,"no_usable_SNP",n_matched); next }
      nsnp <- nrow(sub_h)

      methods_use <- mr_methods(nsnp)
      mr_res <- tryCatch(mr(sub_h,method_list=methods_use),error=function(e){audit_event(key,"MR_error",conditionMessage(e)); NULL})
      if(is.null(mr_res)||!nrow(mr_res)) {audit_event(key,"MR","empty");next}

      mr_dt <- as.data.table(mr_res)
      mr_dt[, `:=`(Spec = sp, Gene = g, Drug = drug, Outcome_Name = oname, MoA_Sign = msign,
                   Window_bp = win_bp, P_Thresh = p_thr, Clump_r2 = r2_thr,
                   Mean_F = round(mean(sub_h$F_stat), 1),
                   Max_Dist_bp = max(sub_h$dist_bp),
                   Drug_Effect_Beta = b * msign)]
      all_mr_list[[paste(sp, g, oname, sep = "_")]] <- mr_dt

      het <- if (nsnp >= 2) tryCatch(mr_heterogeneity(sub_h, method_list = "mr_ivw"), error = function(e) NULL) else NULL
      plt <- if (nsnp >= 3) tryCatch(mr_pleiotropy_test(sub_h), error = function(e) NULL) else NULL
      stg <- tryCatch(directionality_test(sub_h), error = function(e) NULL)
      if (nsnp >= 3) {
        loo <- tryCatch(mr_leaveoneout(sub_h), error = function(e) NULL)
        if (!is.null(loo)) {
          loo_dt <- as.data.table(loo)
          loo_dt[, `:=`(Spec = sp, Gene = g, Outcome_Name = oname)]
          all_loo_list[[paste(sp, g, oname, sep = "_")]] <- loo_dt
        }
      }
      prim_row <- mr_dt[method %in% c("Inverse variance weighted", "Wald ratio")][1]
      if(!is.finite(prim_row$pval)) {audit_event(key,"MR","no valid primary estimate"); next}
      all_sens_list[[paste(sp, g, oname, sep = "_")]] <- data.table(
        Spec            = sp,
        Gene            = g,
        Drug            = drug,
        Outcome_Name    = oname,
        nSNP            = nsnp,
        n_Matched       = n_matched,
        n_Palin_Dropped = n_palin_drop,
        Max_Dist_bp     = max(sub_h$dist_bp),
        Window_bp       = win_bp,
        P_Thresh        = p_thr,
        Clump_r2        = r2_thr,
        Mean_F          = round(mean(sub_h$F_stat), 1),
        Primary_Method  = prim_row$method,
        MR_Beta         = round(prim_row$b, 5),
        MR_SE           = round(prim_row$se, 5),
        MR_P_raw        = prim_row$pval,
        Drug_Beta       = round(prim_row$b * msign, 5),
        Direction       = ifelse(prim_row$b * msign > 0, "Favorable", "Unfavorable"),
        Cochran_Q       = if (!is.null(het) && nrow(het) > 0) round(het$Q[1], 3) else NA_real_,
        Het_P           = if (!is.null(het) && nrow(het) > 0) signif(het$Q_pval[1], 4) else NA_real_,
        Egger_Int       = if (!is.null(plt) && nrow(plt) > 0) round(plt$egger_intercept[1], 4) else NA_real_,
        Egger_P         = if (!is.null(plt) && nrow(plt) > 0) signif(plt$pval[1], 4) else NA_real_,
        Steiger_Dir     = if (!is.null(stg) && nrow(stg) > 0) stg$correct_causal_direction[1] else NA,
        Steiger_P       = if (!is.null(stg) && nrow(stg) > 0) signif(stg$steiger_pval[1], 4) else NA_real_
      )
    }
    Sys.sleep(0.2)
  }
}

iv_dt   <- rbindlist(all_iv_list, fill = TRUE)
mr_all  <- rbindlist(all_mr_list, fill = TRUE)
sens_dt <- rbindlist(all_sens_list, fill = TRUE)
loo_dt  <- rbindlist(all_loo_list, fill = TRUE)
drop_dt <- rbindlist(all_drop_log, fill = TRUE)
if(!nrow(sens_dt)) sens_dt <- data.table(Spec=character(),Gene=character(),Drug=character(),Outcome_Name=character(),MR_P_raw=numeric())
if(!nrow(iv_dt)) iv_dt <- data.table(Spec=character(),Gene=character(),dist_bp=numeric())
if(!nrow(mr_all)) mr_all <- data.table(Spec=character(),Gene=character(),Outcome_Name=character(),pval=numeric())
# Compute BH-FDR on UNROUNDED raw P-values strictly WITHIN each specification!
if (nrow(sens_dt) > 0) {
  sens_dt[, BH_FDR_raw := p.adjust(MR_P_raw, method = "BH"), by = Spec]
  sens_dt[, `:=`(
    MR_P   = signif(MR_P_raw, 4),
    BH_FDR = signif(BH_FDR_raw, 4)
  )]
}

# 6. Fixed Gene-Centered ±500 kb COLOC (true per-outcome N, allele check, NO 0.25 MAF imputation)
coloc_pairs <- sens_dt[is.finite(MR_P_raw) & MR_P_raw < .05,
  .(Trigger=paste(sort(unique(Spec)),collapse="|"),Primary_hit=any(Spec=="Primary_100kb_5e8_r01")),by=.(Gene,Drug,Outcome_Name)]
fwrite(coloc_pairs,file.path(out_dir,"coloc_triggers.tsv"),sep="\t")
all_coloc_list <- list()

if (nrow(coloc_pairs) > 0) {
  message(sprintf("\n================ Running Fixed COLOC on %d Nominal Pairs ================", nrow(coloc_pairs)))
  for (k in seq_len(nrow(coloc_pairs))) {
    g     <- coloc_pairs$Gene[k]
    drug  <- coloc_pairs$Drug[k]
    oname <- coloc_pairs$Outcome_Name[k]
    oid   <- outcomes[[oname]]
    t_row <- target_df[Gene == g]
    reg_str <- sprintf("%s:%d-%d", t_row$Chr_37, max(1L, t_row$Start_37 - 500000L), t_row$End_37 + 500000L)

    reg_e <- cis_cache[[g]]
    key <- paste(g,oname,sep="/")
    if(is.null(reg_e)||nrow(reg_e)<20) {audit_event(key,"coloc","too few exposure variants");next}
    q_o <- api_retry(function() as.data.table(ieugwasr::associations(proxies=0,variants=reg_str,id=oid)),
                     label = paste0("coloc_", g, "_", oname))
    if(!q_o$ok||is.null(q_o$val)||nrow(q_o$val)<20) {audit_event(key,"coloc",if(q_o$ok) "too few outcome variants" else q_o$err);next}
    reg_o <- q_o$val
    reg_o <- reg_o[!duplicated(rsid)]

    m <- merge(
      reg_e[, .(rsid, ea_e = toupper(ea), nea_e = toupper(nea), eaf_e = eaf_num,
                beta_e = beta_num, se_e = se_num, n_e = n_num)],
      reg_o[, .(rsid, ea_o = toupper(ea), nea_o = toupper(nea), eaf_o = as.numeric(eaf),
                beta_o = as.numeric(beta), se_o = as.numeric(se),
                n_o = if ("n" %in% names(reg_o)) as.numeric(n) else NA_real_)],
      by = "rsid"
    )
    n_raw_shared <- nrow(m)
    m <- m[is.finite(beta_e) & is.finite(se_e) & se_e > 0 &
           is.finite(beta_o) & is.finite(se_o) & se_o > 0]

    # Allele compatibility check (keep same or flip; flip beta_o & eaf_o to match ea_e)
    m[, `:=`(
      is_same = (ea_e == ea_o & nea_e == nea_o),
      is_flip = (ea_e == nea_o & nea_e == ea_o)
    )]
    m <- m[is_same | is_flip]
    m[is_flip == TRUE, `:=`(beta_o = -beta_o, eaf_o = 1 - eaf_o)]
    n_allele_ok <- nrow(m)

    # Real MAF only (no 0.25 imputation!): use eaf_e or eaf_o; drop if BOTH invalid
    valid_e <- is.finite(m$eaf_e) & m$eaf_e > 0 & m$eaf_e < 1
    valid_o <- is.finite(m$eaf_o) & m$eaf_o > 0 & m$eaf_o < 1
    m[, maf_e := ifelse(valid_e, pmin(eaf_e, 1 - eaf_e), ifelse(valid_o, pmin(eaf_o, 1 - eaf_o), NA_real_))]
    m[, maf_o := ifelse(valid_o, pmin(eaf_o, 1 - eaf_o), ifelse(valid_e, pmin(eaf_e, 1 - eaf_e), NA_real_))]
    n_maf_drop <- sum(is.na(m$maf_e) | is.na(m$maf_o))
    m <- m[!is.na(maf_e) & !is.na(maf_o)]
    if(nrow(m)<20) {audit_event(key,"coloc_shared_after_QC",nrow(m));next}

    n_eqtl_use <- if (any(is.finite(m$n_e) & m$n_e > 0)) round(median(m$n_e[is.finite(m$n_e) & m$n_e > 0])) else 31684
    n_out_use  <- if (any(is.finite(m$n_o) & m$n_o > 0)) round(median(m$n_o[is.finite(m$n_o) & m$n_o > 0])) else get_outcome_n(oname, oid)

    col_res <- tryCatch(coloc.abf(
      dataset1 = list(beta = m$beta_e, varbeta = m$se_e^2, snp = m$rsid, type = "quant", N = n_eqtl_use, MAF = m$maf_e),
      dataset2 = list(beta = m$beta_o, varbeta = m$se_o^2, snp = m$rsid, type = "quant", N = n_out_use,  MAF = m$maf_o)
    ),error=function(e){audit_event(key,"coloc_error",conditionMessage(e));NULL})

    if (!is.null(col_res)) {
      s <- col_res$summary
      all_coloc_list[[paste(g, oname, sep = "_")]] <- data.table(
        Gene=g, Drug=drug, Outcome_Name=oname, Region_GRCh37=reg_str,
        Trigger=coloc_pairs$Trigger[k], Primary_hit=coloc_pairs$Primary_hit[k],
        N_e_source=if(any(is.finite(m$n_e)&m$n_e>0)) "median" else "fallback",
        N_o_source=if(any(is.finite(m$n_o)&m$n_o>0)) "median" else "metadata_or_default",
        N_eQTL = n_eqtl_use, N_Outcome = n_out_use,
        n_Raw_Shared = n_raw_shared, n_Allele_OK = n_allele_ok,
        n_MAF_Dropped = n_maf_drop, nSNPs_COLOC = nrow(m),
        PP.H0 = round(s["PP.H0.abf"], 4), PP.H1 = round(s["PP.H1.abf"], 4),
        PP.H2 = round(s["PP.H2.abf"], 4), PP.H3 = round(s["PP.H3.abf"], 4),
        PP.H4 = round(s["PP.H4.abf"], 4)
      )
    }
    Sys.sleep(0.2)
  }
}
coloc_dt <- rbindlist(all_coloc_list, fill = TRUE)

# 7. Save outputs
fwrite(iv_dt,    file.path(out_dir, "mr_instruments_Fstat_v3.tsv"), sep = "\t")
fwrite(mr_all,   file.path(out_dir, "mr_all_methods_v3.tsv"), sep = "\t")
fwrite(sens_dt,  file.path(out_dir, "mr_primary_and_sensitivity_v3.tsv"), sep = "\t")
if (nrow(loo_dt) > 0)   fwrite(loo_dt,   file.path(out_dir, "mr_leaveoneout_v3.tsv"), sep = "\t")
if (nrow(coloc_dt) > 0) fwrite(coloc_dt, file.path(out_dir, "mr_coloc_results_v3.tsv"), sep = "\t")
if (nrow(drop_dt) > 0)  fwrite(drop_dt,  file.path(out_dir, "mr_dropped_targets_log.tsv"), sep = "\t")

# 8. Write human-readable audit summary
audit_file <- "./module5_results_v3/step5_3_cis_mr_audit_v3.txt"
sink(audit_file)
options(width = 240)
cat("Whole-blood cis-MR and regional colocalization: analysis summary\n")
cat("\n--- [1] Cis-eQTL Availability Log (GRCh37, strictly same chromosome) ---\n")
print(query_log_dt, row.names = FALSE)

for (sp in specs$Spec) {
  sub_s <- sens_dt[Spec == sp][order(MR_P_raw)]
  sub_iv <- iv_dt[Spec == sp]
  cat(sprintf("\n--- [2.%s] Spec: %s | Genes=%d | Total IVs=%d | Tests=%d | Max Dist=%s bp ---\n",
              match(sp, specs$Spec), sp,
              length(unique(sub_iv$Gene)), nrow(sub_iv), nrow(sub_s),
              if (nrow(sub_iv) > 0) as.character(max(sub_iv$dist_bp)) else "NA"))
  if (nrow(sub_s) > 0) {
    print(sub_s[, .(Gene, Drug, Outcome_Name, nSNP, Max_Dist_bp, Mean_F, Primary_Method,
                    Drug_Beta, MR_SE, MR_P, BH_FDR, Direction, Het_P, Egger_P, Steiger_Dir)],
          row.names = FALSE)
  } else {
    cat("(No valid MR results)\n")
  }
}

cat("\n--- COLOC: sample sizes may use fallback values; inspect events and triggers ---\n")
if (nrow(coloc_dt) > 0) print(coloc_dt[order(-PP.H4)], row.names = FALSE) else cat("No completed COLOC; inspect triggers and events.\n")
sink()

writeLines(as.character(Sys.time()),file.path(out_dir,"COMPLETE"))
cat("Audit:",audit_file,"\n")
