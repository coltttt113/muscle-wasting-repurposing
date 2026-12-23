# External validation in three independent sarcopenia cohorts.
# Match unique sample IDs, remove samples with at least 50% missing values,
# then estimate differential expression and signature discrimination.

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(pROC); library(GSVA)
  library(data.table); library(org.Hs.eg.db); library(AnnotationDbi)
})

out_dir <- "./module5_results_v3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("./geo_cache/module5_ext", recursive = TRUE, showWarnings = FALSE)

# 1. Read Module 1 signatures (S3 disuse atrophy & S1 chronic exercise)
# Canonical discovery signature files.
read_sig <- function(stem) {
  f <- file.path("signatures", paste0("signature_", stem, ".txt"))
  if(!file.exists(f)) stop("Required signature not found: ", f)
  g <- trimws(readLines(f, warn=FALSE, encoding="UTF-8"))
  g <- sub("^\\ufeff", "", g)
  if(length(g)!=150L || anyNA(g) || any(!nzchar(g)) || anyDuplicated(g) ||
     any(grepl("[[:space:]]",g))) stop("Expected 150 unique gene symbols in ", f)
  message("Signature: ", f, " (", length(g), " genes)")
  g
}
s3_up <- read_sig("S3_up");   s3_dn <- read_sig("S3_down")
s1_up <- read_sig("S1_up");   s1_dn <- read_sig("S1_down")
stopifnot(!length(intersect(s3_up,s3_dn)), !length(intersect(s1_up,s1_dn)))

targets_15 <- c("RYR1","HDAC4","IKBKB","GSK3B","HDAC5","HDAC6","HDAC3","ESR1",
                "HDAC2","HDAC1","RARA","PPARG","RARG","PPARD","CHUK")

run_ssgsea <- function(mat, gset_list) {
  gset_list <- lapply(gset_list, function(g) intersect(g, rownames(mat)))
  if(any(lengths(gset_list)<5)) stop("Too few mapped genes: ",paste(names(gset_list),lengths(gset_list),collapse=", "))
  if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) {
    param <- GSVA::ssgseaParam(exprData = mat, geneSets = gset_list, normalize = TRUE)
    return(GSVA::gsva(param, verbose = FALSE))
  } else {
    return(GSVA::gsva(mat, gset_list, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE))
  }
}

# Strict sample alignment helper (never silently overwrites colnames)
strict_group <- function(x) {
  if(anyNA(x)||!all(x %in% c("yes","no"))) stop("Unexpected status: ", paste(unique(x),collapse=", "))
  factor(ifelse(x=="yes","Sarcopenia","Control"),levels=c("Control","Sarcopenia"))
}
align_expression_to_pdata <- function(mat_raw, pd, gse_id) {
  stopifnot(ncol(mat_raw) == nrow(pd))
  raw_cols  <- colnames(mat_raw)
  raw_title <- as.character(pd$title)
  raw_gsm   <- rownames(pd)
  if(is.null(raw_cols)||anyNA(raw_cols)||any(!nzchar(raw_cols))||anyDuplicated(raw_cols)||anyDuplicated(raw_gsm)) stop("Invalid sample keys")
  method_used <- NA_character_
  idx <- NULL

  if (!anyDuplicated(raw_gsm) && !anyDuplicated(raw_cols) && setequal(raw_gsm, raw_cols)) {
    idx <- match(raw_gsm, raw_cols)
    method_used <- "exact_GSM"
  } else if (!anyDuplicated(raw_title) && !anyDuplicated(raw_cols) && setequal(raw_title, raw_cols)) {
    idx <- match(raw_title, raw_cols)
    method_used <- "exact_title"
  } else {
    tags <- c(GSE111016="sss", GSE111006="hss", GSE111010="jss")
    tag <- unname(tags[gse_id])
    if(is.na(tag)) stop("Unrecognised cohort: ",gse_id)
    suffix <- paste0(" \\[",tag,"\\]$")
    if(anyNA(raw_title) || !all(grepl(suffix,raw_title)) ||
       !all(grepl("^Sample [0-9]+$",raw_cols))) {
      stop(gse_id,": expected 'Sample N [",tag,"]' titles and 'Sample N' columns.")
    }
    title_key <- sub(suffix,"",raw_title)
    if(anyDuplicated(title_key) || !setequal(title_key,raw_cols))
      stop(gse_id,": normalized titles do not uniquely match expression columns")
    idx <- match(title_key,raw_cols)
    method_used <- paste0("exact_title_without_verified_",tag,"_suffix")
  }


  stopifnot(length(idx) == nrow(pd), !anyNA(idx), !anyDuplicated(idx))
  was_already_ordered <- identical(idx, seq_len(ncol(mat_raw)))
  mat_aligned <- mat_raw[, idx, drop = FALSE]
  matched_orig_cols <- raw_cols[idx]
  colnames(mat_aligned) <- raw_gsm

  mapping <- data.frame(GSM=raw_gsm,Title=raw_title,Expr_Col=matched_orig_cols,Method=method_used)
  preview <- data.frame(
    GSM       = head(raw_gsm, 6),
    pData_Title = head(raw_title, 6),
    Expr_Col  = head(matched_orig_cols, 6),
    stringsAsFactors = FALSE
  )
  list(mat = mat_aligned, method = method_used, mapping=mapping,
       was_already_ordered = was_already_ordered, preview = preview)
}

cohorts <- list(
  GSE111016 = list(name = "Singapore (SSS)",     url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111016/suppl/GSE111016_lcpmy1_sss_forGEO.csv.gz"),
  GSE111006 = list(name = "Hertfordshire (HSS)", url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111006/suppl/GSE111006_lcpmy1_hss_forGEO.csv.gz"),
  GSE111010 = list(name = "Jamaica (JSS)",       url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111010/suppl/GSE111010_lcpmy1_jss_forGEO.csv.gz")
)

audit_lines <- c(
  "External cohort validation: sample alignment and quality control",
  sprintf("Signatures loaded: S3_up=%d | S3_dn=%d | S1_up=%d | S1_dn=%d",
          length(s3_up), length(s3_dn), length(s1_up), length(s1_dn))
)

for (gse in names(cohorts)) {
  info <- cohorts[[gse]]
  message("\n>>> Auditing cohort: ", gse, " (", info$name, ")")
  matrix_file <- file.path("./geo_cache/module5_ext",paste0(gse,"_series_matrix.txt.gz"))
  if(file.exists(matrix_file)) {
    eset <- getGEO(filename=matrix_file, getGPL=FALSE, returnType="ExpressionSet")
  } else {
    eset <- getGEO(gse,destdir="./geo_cache/module5_ext",GSEMatrix=TRUE,
                   getGPL=FALSE,returnType="ExpressionSet")[[1]]
  }
  pd <- pData(eset)

  char_cols <- grep("characteristics_ch1", names(pd), value = TRUE)
  sarc_col <- char_cols[sapply(char_cols, function(cc) any(grepl("sarcopenia status", pd[[cc]], ignore.case = TRUE)))][1]
  if(is.na(sarc_col)) stop(gse,": missing status")
  raw_status <- as.character(pd[[sarc_col]])
  if(!all(grepl("sarcopenia status",raw_status,ignore.case=TRUE))) stop(gse,": inconsistent phenotype field")
  grp <- strict_group(tolower(trimws(sub(".*:", "", raw_status))))

  dest_f <- file.path("./geo_cache/module5_ext", basename(info$url))
  if (!file.exists(dest_f)) download.file(info$url, dest_f, mode = "wb", quiet = TRUE)
  dt_expr <- fread(dest_f)
  gene_ids <- as.character(dt_expr[[1]])
  mat_raw <- as.matrix(dt_expr[, -1, with = FALSE])
  storage.mode(mat_raw) <- "double"
  rownames(mat_raw) <- gene_ids

  # Strict sample alignment
  aln <- align_expression_to_pdata(mat_raw, pd, gse)
  mat_raw <- aln$mat

  # Sample-level missingness check BEFORE limma and ssGSEA
  na_frac <- colMeans(is.na(mat_raw))
  bad_samp <- which(na_frac >= 0.50)
  dropped_ids <- if (length(bad_samp) > 0) colnames(mat_raw)[bad_samp] else character(0)
  fwrite(data.table(aln$mapping,group=grp,missing=na_frac,excluded=na_frac>=.5),file.path(out_dir,paste0(gse,"_mapping.tsv")),sep="\t")
  if (length(bad_samp) > 0) {
    mat_raw <- mat_raw[, -bad_samp, drop = FALSE]
    pd      <- pd[-bad_samp, , drop = FALSE]
    grp     <- droplevels(grp[-bad_samp])
  }
  stopifnot(identical(colnames(mat_raw),rownames(pd)),nlevels(grp)==2,all(table(grp)>=2))

  # Ensembl -> HGNC Symbol
  if (mean(grepl("^ENSG", rownames(mat_raw))) > 0.5) {
    ens_clean <- sub("\\..*", "", rownames(mat_raw))
    syms <- mapIds(org.Hs.eg.db, keys = ens_clean, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
    keep <- !is.na(syms) & syms != ""
    mat_k <- mat_raw[keep, , drop = FALSE]
    sym_k <- unname(syms[keep])
    ord <- order(rowMeans(mat_k, na.rm = TRUE), decreasing = TRUE)
    mat_k <- mat_k[ord, , drop = FALSE]; sym_k <- sym_k[ord]
    dedup <- !duplicated(sym_k)
    expr <- mat_k[dedup, , drop = FALSE]
    rownames(expr) <- sym_k[dedup]
  } else {
    expr <- mat_raw
  }

  # Drop genes with any remaining NA for clean modeling & ssGSEA
  n_gene_before_na <- nrow(expr)
  expr <- expr[rowSums(is.na(expr)) == 0, , drop = FALSE]
  n_gene_after_na <- nrow(expr)

  # limma (Sarcopenia vs Control)
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(expr, design))
  tt <- topTable(fit, coef = "grpSarcopenia", number = Inf, sort.by = "P")
  tt$Gene <- rownames(tt)
  fwrite(tt, file.path(out_dir, sprintf("%s_limma_all_v3.tsv", gse)), sep = "\t")

  # Directional concordance
  c_s3u <- intersect(s3_up, rownames(tt)); dir_s3u <- if (length(c_s3u) > 0) mean(tt[c_s3u, "logFC"] > 0) else NA
  c_s3d <- intersect(s3_dn, rownames(tt)); dir_s3d <- if (length(c_s3d) > 0) mean(tt[c_s3d, "logFC"] < 0) else NA
  dir_s3_all <- mean(c(tt[c_s3u, "logFC"] > 0, tt[c_s3d, "logFC"] < 0), na.rm = TRUE)

  c_s1u <- intersect(s1_up, rownames(tt)); dir_s1u_inv <- if (length(c_s1u) > 0) mean(tt[c_s1u, "logFC"] < 0) else NA
  c_s1d <- intersect(s1_dn, rownames(tt)); dir_s1d_inv <- if (length(c_s1d) > 0) mean(tt[c_s1d, "logFC"] > 0) else NA
  dir_s1_inv <- mean(c(tt[c_s1u, "logFC"] < 0, tt[c_s1d, "logFC"] > 0), na.rm = TRUE)

  # ssGSEA + ROC
  ss <- run_ssgsea(expr, list(S3_up = s3_up, S3_dn = s3_dn, S1_up = s1_up, S1_dn = s1_dn))
  stopifnot(identical(colnames(ss),colnames(expr)), all(is.finite(ss)))
  score_s3 <- as.numeric(ss["S3_up", ] - ss["S3_dn", ])
  score_s1 <- as.numeric(ss["S1_dn", ] - ss["S1_up", ])
  roc_s3 <- roc(grp, score_s3, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
  roc_s1 <- roc(grp, score_s1, levels = c("Control", "Sarcopenia"), direction = "<", quiet = TRUE)
  ci_s3  <- as.numeric(ci.auc(roc_s3))
  ci_s1  <- as.numeric(ci.auc(roc_s1))
  paired_test <- pROC::roc.test(roc_s3,roc_s1,paired=TRUE,method="delong")
  fwrite(data.table(GSE=gse,AUC_S3=as.numeric(auc(roc_s3)),AUC_S1_inv=as.numeric(auc(roc_s1)),P_paired=paired_test$p.value),file.path(out_dir,paste0(gse,"_paired_DeLong.tsv")),sep="\t")
  t_sub <- tt[intersect(targets_15, rownames(tt)), c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  fwrite(t_sub, file.path(out_dir, sprintf("%s_targets15_v3.tsv", gse)), sep = "\t")
  saveRDS(list(expr = expr, grp = grp, pd = pd, ss = ss, score_s3 = score_s3, score_s1 = score_s1),
          file.path(out_dir, sprintf("%s_clean_v3.rds", gse)))

  audit_lines <- c(
    audit_lines,
    sprintf("\n--- [%s - %s] ---", gse, info$name),
    sprintf("Alignment: method=%s | already_in_order=%s", aln$method, aln$was_already_ordered),
    capture.output(print(aln$preview, row.names = FALSE)),
    sprintf("Samples: raw=%d | dropped_highNA=%d (%s) | final=%d (Control=%d, Sarcopenia=%d)",
            ncol(mat_raw) + length(dropped_ids), length(dropped_ids),
            if (length(dropped_ids) > 0) paste(dropped_ids, collapse = ",") else "none",
            ncol(expr), sum(grp == "Control"), sum(grp == "Sarcopenia")),
    sprintf("Genes: mapped=%d | complete_noNA=%d", n_gene_before_na, n_gene_after_na),
    sprintf("S3 concordance: %.1f%% (Up=%.1f%% [n=%d], Down=%.1f%% [n=%d])",
            100 * dir_s3_all, 100 * dir_s3u, length(c_s3u), 100 * dir_s3d, length(c_s3d)),
    sprintf("S1 inverse concordance: %.1f%% (Up_down=%.1f%% [n=%d], Down_up=%.1f%% [n=%d])",
            100 * dir_s1_inv, 100 * dir_s1u_inv, length(c_s1u), 100 * dir_s1d_inv, length(c_s1d)),
    sprintf("ssGSEA ROC AUC: S3 = %.3f (95%%CI %.3f-%.3f) | S1_inv = %.3f (95%%CI %.3f-%.3f)",
            as.numeric(auc(roc_s3)), ci_s3[1], ci_s3[3], as.numeric(auc(roc_s1)), ci_s1[1], ci_s1[3]),
    sprintf("Paired DeLong P = %.8g",paired_test$p.value),
    "15 target genes (sorted by P.Value):",
    capture.output(print(t_sub[order(t_sub$P.Value), ], row.names = FALSE))
  )
}

audit_path <- file.path(out_dir, "step5_1_audit_v3.txt")
writeLines(audit_lines, audit_path)
cat("\nExternal cohort validation complete. Summary:", audit_path, "\n")
cat(paste(audit_lines, collapse = "\n"), "\n")
