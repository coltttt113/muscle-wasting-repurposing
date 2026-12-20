# ==============================================================================
# Module 5 · Step 3: 药物靶点孟德尔随机化 (eQTLGen -> UKB 肌肉表型) + COLOC
# ==============================================================================
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(coloc); library(data.table)
})

dir.create("./module5_results/mr", recursive = TRUE, showWarnings = FALSE)

# 0. 验证 OpenGWAS Token 是否生效
jwt <- Sys.getenv("OPENGWAS_JWT")
if (nchar(jwt) < 20) stop("未检测到 OPENGWAS_JWT！请先将 Token 写入 ~/.Renviron 并重启 R Session。")
u_info <- tryCatch(ieugwasr::user(), error = function(e) NULL)
cat("OpenGWAS 连接测试:", if (!is.null(u_info)) "成功！" else "失败，请检查 Token 或网络", "\n")

# 1. 15 个 A 级可及靶基因（精准 Ensembl ID + GRCh37/38 窗口 + 药物作用方向）
# 注意：结局均为正向肌肉指标（ALM/握力/步速 越大越好）
#   Inhibitor -> 药物效应方向 = -MR_Beta；Agonist -> 药物效应方向 = +MR_Beta
target_df <- data.table(
  Gene      = c("HDAC1","HDAC4","PPARG","GSK3B","HDAC3","PPARD","HDAC2","ESR1",
                "IKBKB","CHUK","RARG","RARA","HDAC5","RYR1","HDAC6"),
  ENSG      = c("ENSG00000116478","ENSG00000068024","ENSG00000132170","ENSG00000082701",
                "ENSG00000171720","ENSG00000112033","ENSG00000196591","ENSG00000091831",
                "ENSG00000104365","ENSG00000213341","ENSG00000172819","ENSG00000131759",
                "ENSG00000108840","ENSG00000196218","ENSG00000094631"),
  Drug      = c("vorinostat","vorinostat","pioglitazone/genistein","kenpaullone/SB-216763",
                "vorinostat","GW-501516(Ctrl)","vorinostat","genistein",
                "BMS-345541","BMS-345541","tretinoin","tretinoin",
                "vorinostat","dantrolene","vorinostat"),
  MoA_Sign  = c(-1, -1, +1, -1, -1, +1, -1, +1, -1, -1, +1, +1, -1, -1, -1)
)
target_df[, eqtl_id := paste0("eqtl-a-", ENSG)]

# 2. 三个 UK Biobank 肌肉/肌少症相关结局 GWAS
outcomes <- c(
  ALM      = "ebi-a-GCST90000025",  # Appendicular lean mass (Pei 2020, n=450,243)
  Grip_R   = "ukb-b-10215",         # Hand grip strength right (n=461,089)
  WalkPace = "ukb-b-4711"           # Usual walking pace (n=459,915)
)

# 登记结局 GWAS 元数据（供 Table S1）
out_meta <- tryCatch(as.data.table(ieugwasr::gwasinfo(unname(outcomes))), error = function(e) data.table())
if (nrow(out_meta) > 0) fwrite(out_meta, "./module5_results/mr/gwas_outcomes_meta.tsv", sep = "\t")

# 3. 逐基因提取 eQTLGen cis-eQTL 工具变量并运行全套 MR
all_iv_list   <- list()
all_mr_list   <- list()
all_sens_list <- list()
all_loo_list  <- list()
all_coloc_list <- list()

for (i in seq_len(nrow(target_df))) {
  g     <- target_df$Gene[i]
  eid   <- target_df$eqtl_id[i]
  drug  <- target_df$Drug[i]
  msign <- target_df$MoA_Sign[i]
  message(sprintf("[%2d/15] 正在提取 %s (%s)...", i, g, eid))
  
  # B3 阈值：优先 P < 5e-8，不足 3 SNP 则记录并放宽至 5e-6；LD r2 < 0.001, 10000 kb
  p_used <- 5e-8
  exp_dat <- tryCatch(extract_instruments(outcomes = eid, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000),
                      error = function(e) NULL)
  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    p_used <- 5e-6
    exp_dat <- tryCatch(extract_instruments(outcomes = eid, p1 = 5e-6, clump = TRUE, r2 = 0.001, kb = 10000),
                        error = function(e) NULL)
  }
  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    message("   -> 无可用 eQTLGen 工具变量（跳过）")
    next
  }
  
  # 计算单 SNP F 统计量并剔除弱工具 (F <= 10)
  exp_dat$F_stat <- (exp_dat$beta.exposure / exp_dat$se.exposure)^2
  exp_dat <- exp_dat[exp_dat$F_stat > 10, ]
  if (nrow(exp_dat) == 0) next
  exp_dat$Gene <- g; exp_dat$P_Threshold <- p_used
  all_iv_list[[g]] <- as.data.table(exp_dat)
  
  # 提取 3 个结局
  out_dat <- tryCatch(extract_outcome_data(snps = exp_dat$SNP, outcomes = unname(outcomes), proxies = TRUE),
                      error = function(e) NULL)
  if (is.null(out_dat) || nrow(out_dat) == 0) next
  
  harm <- harmonise_data(exp_dat, out_dat, action = 2)
  harm <- harm[harm$mr_keep == TRUE, ]
  if (nrow(harm) == 0) next
  
  for (oname in names(outcomes)) {
    oid <- outcomes[[oname]]
    sub_h <- harm[harm$id.outcome == oid, ]
    if (nrow(sub_h) == 0) next
    nsnp <- nrow(sub_h)
    
    # 主分析（1 SNP 用 Wald ratio；>=2 SNP 用 IVW/Egger/WM）
    methods_use <- if (nsnp == 1) "mr_wald_ratio" else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    mr_res <- tryCatch(mr(sub_h, method_list = methods_use), error = function(e) NULL)
    if (is.null(mr_res) || nrow(mr_res) == 0) next
    
    mr_dt <- as.data.table(mr_res)
    mr_dt[, `:=`(Gene = g, Drug = drug, Outcome_Name = oname, MoA_Sign = msign,
                 P_Threshold = p_used, Mean_F = round(mean(sub_h$F_stat), 1),
                 Drug_Effect_Beta = b * msign)]
    all_mr_list[[paste(g, oname, sep = "_")]] <- mr_dt
    
    # 敏感性分析：异质性、Egger 截距、Steiger 方向性、LOO
    het <- if (nsnp >= 2) tryCatch(mr_heterogeneity(sub_h, method_list = "mr_ivw"), error = function(e) NULL) else NULL
    plt <- if (nsnp >= 3) tryCatch(mr_pleiotropy_test(sub_h), error = function(e) NULL) else NULL
    stg <- tryCatch(directionality_test(sub_h), error = function(e) NULL)
    if (nsnp >= 3) {
      loo <- tryCatch(mr_leaveoneout(sub_h), error = function(e) NULL)
      if (!is.null(loo)) {
        loo_dt <- as.data.table(loo); loo_dt[, `:=`(Gene = g, Outcome_Name = oname)]
        all_loo_list[[paste(g, oname, sep = "_")]] <- loo_dt
      }
    }
    
    prim_row <- mr_dt[method %in% c("Inverse variance weighted", "Wald ratio")][1]
    all_sens_list[[paste(g, oname, sep = "_")]] <- data.table(
      Gene = g, Drug = drug, Outcome_Name = oname, nSNP = nsnp,
      P_Thresh = p_used, Mean_F = round(mean(sub_h$F_stat), 1),
      Primary_Method = prim_row$method,
      MR_Beta = round(prim_row$b, 4), MR_SE = round(prim_row$se, 4), MR_P = signif(prim_row$pval, 3),
      Drug_Beta = round(prim_row$b * msign, 4),
      Direction_Beneficial = ifelse(prim_row$b * msign > 0, "Beneficial", "Adverse"),
      Cochran_Q = if (!is.null(het) && nrow(het)>0) round(het$Q[1], 3) else NA_real_,
      Het_P     = if (!is.null(het) && nrow(het)>0) signif(het$Q_pval[1], 3) else NA_real_,
      Egger_Int = if (!is.null(plt) && nrow(plt)>0) round(plt$egger_intercept[1], 4) else NA_real_,
      Egger_P   = if (!is.null(plt) && nrow(plt)>0) signif(plt$pval[1], 3) else NA_real_,
      Steiger_Dir = if (!is.null(stg) && nrow(stg)>0) stg$correct_causal_direction[1] else NA,
      Steiger_P   = if (!is.null(stg) && nrow(stg)>0) signif(stg$steiger_pval[1], 3) else NA_real_
    )
    
    # 若主分析名义显著 (P < 0.05)，自动做 ±500kb 区域共定位 (COLOC)
    if (!is.na(prim_row$pval) && prim_row$pval < 0.05) {
      top_snp <- sub_h[which.min(sub_h$pval.exposure), ]
      chr_s <- top_snp$chr.exposure[1]; pos_s <- as.numeric(top_snp$pos.exposure[1])
      if (!is.na(chr_s) && !is.na(pos_s)) {
        reg_str <- sprintf("%s:%d-%d", chr_s, max(1, pos_s - 500000), pos_s + 500000)
        message(sprintf("   -> 触发 COLOC 共定位: %s vs %s (%s)", g, oname, reg_str))
        reg_e <- tryCatch(as.data.table(ieugwasr::associations(variants = reg_str, id = eid)), error = function(e) NULL)
        reg_o <- tryCatch(as.data.table(ieugwasr::associations(variants = reg_str, id = oid)), error = function(e) NULL)
        if (!is.null(reg_e) && !is.null(reg_o) && nrow(reg_e) >= 20 && nrow(reg_o) >= 20) {
          m <- merge(reg_e[!duplicated(rsid)], reg_o[!duplicated(rsid)], by = "rsid", suffixes = c("_e", "_o"))
          m <- m[!is.na(beta_e) & !is.na(se_e) & se_e > 0 & !is.na(beta_o) & !is.na(se_o) & se_o > 0]
          if (nrow(m) >= 20) {
            maf_e <- ifelse(is.na(m$eaf_e) | m$eaf_e <= 0 | m$eaf_e >= 1, 0.25, pmin(m$eaf_e, 1 - m$eaf_e))
            maf_o <- ifelse(is.na(m$eaf_o) | m$eaf_o <= 0 | m$eaf_o >= 1, maf_e, pmin(m$eaf_o, 1 - m$eaf_o))
            col_res <- tryCatch(suppressWarnings(coloc.abf(
              dataset1 = list(beta = m$beta_e, varbeta = m$se_e^2, snp = m$rsid, type = "quant", N = 31684, MAF = maf_e),
              dataset2 = list(beta = m$beta_o, varbeta = m$se_o^2, snp = m$rsid, type = "quant", N = 450243, MAF = maf_o)
            )), error = function(e) NULL)
            if (!is.null(col_res)) {
              s <- col_res$summary
              all_coloc_list[[paste(g, oname, sep = "_")]] <- data.table(
                Gene = g, Drug = drug, Outcome_Name = oname, Region = reg_str, nSNPs_Shared = nrow(m),
                PP.H0 = round(s["PP.H0.abf"], 4), PP.H1 = round(s["PP.H1.abf"], 4),
                PP.H2 = round(s["PP.H2.abf"], 4), PP.H3 = round(s["PP.H3.abf"], 4),
                PP.H4 = round(s["PP.H4.abf"], 4)
              )
            }
          }
        }
      }
    }
  }
  Sys.sleep(0.3)
}

# 4. 保存全套结果与审计日志
iv_dt    <- rbindlist(all_iv_list, fill = TRUE)
mr_all   <- rbindlist(all_mr_list, fill = TRUE)
sens_dt  <- rbindlist(all_sens_list, fill = TRUE)
loo_dt   <- rbindlist(all_loo_list, fill = TRUE)
coloc_dt <- rbindlist(all_coloc_list, fill = TRUE)

if (nrow(sens_dt) > 0) sens_dt[, BH_FDR := signif(p.adjust(MR_P, method = "BH"), 3)]

fwrite(iv_dt,    "./module5_results/mr/mr_instruments_Fstat.tsv", sep = "\t")
fwrite(mr_all,   "./module5_results/mr/mr_all_methods.tsv", sep = "\t")
fwrite(sens_dt,  "./module5_results/mr/mr_primary_and_sensitivity.tsv", sep = "\t")
if (nrow(loo_dt) > 0)   fwrite(loo_dt,   "./module5_results/mr/mr_leaveoneout.tsv", sep = "\t")
if (nrow(coloc_dt) > 0) fwrite(coloc_dt, "./module5_results/mr/mr_coloc_results.tsv", sep = "\t")

sink("./step5_3_mr_audit.txt")
cat("================ Module 5 · Step 3 药物靶点 MR & COLOC 审计 ================\n")
cat(sprintf("成功提取工具变量的基因数: %d / 15 | 总工具变量 SNP 数: %d (最低 F = %.1f)\n",
            length(unique(iv_dt$Gene)), nrow(iv_dt), if (nrow(iv_dt)>0) min(iv_dt$F_stat) else NA))
cat("\n--- [1] 结局 GWAS 元数据 (Table S1) ---\n")
options(width = 240)
if (nrow(out_meta) > 0) print(out_meta[, .(id, trait, population, sample_size, pmid, year)], row.names = FALSE)
cat("\n--- [2] 主分析 + 全套敏感性汇总 (按 P 值排序) ---\n")
if (nrow(sens_dt) > 0) print(sens_dt[order(MR_P)], row.names = FALSE)
cat("\n--- [3] 共定位 COLOC (±500 kb) 结果 ---\n")
if (nrow(coloc_dt) > 0) print(coloc_dt[order(-PP.H4)], row.names = FALSE) else cat("无显著配对触发 COLOC\n")
sink()

cat("\nStep 5.3 完成！请把 ./step5_3_mr_audit.txt 发给我审查。\n")
