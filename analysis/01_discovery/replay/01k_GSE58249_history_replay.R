options(timeout = 600)
Sys.setenv(VROOM_CONNECTION_SIZE = 500072)

library(GEOquery)
library(limma)
library(data.table)
library(stringr)
library(AnnotationDbi)
library(org.Hs.eg.db)

dir.create("./deg_S12", showWarnings = FALSE)
# Replay original code using read-only local GEO series matrices and exact platform tables.
# Output is isolated; no changes to original files.
local_geo_cache <- Sys.getenv("BIOINFO_GEO_CACHE", "./geo_cache")
getGEO <- function(GEO, ...) {
  cat("Loading cached", GEO, "\n")
  fn <- file.path(local_geo_cache, paste0(if(GEO=="GSE16907") "GSE16907-GPL2507" else GEO, "_series_matrix.txt.gz"))
  g <- GEOquery::getGEO(filename = fn, getGPL = FALSE, returnType = "ExpressionSet")
  if (is.list(g)) g <- g[[1]]
  stopifnot(inherits(g, "ExpressionSet"))
  gpl <- annotation(g)
  if (gpl == "GPL20880") return(list(g))
  platform_cols <- c(GPL17586="gene_assignment", GPL6884="Symbol", GPL96="Gene Symbol", GPL2700="GB_ACC", GPL2507="GB_ACC", GPL570="Gene Symbol", GPL17692="gene_assignment", GPL6480="GENE_SYMBOL",
                     GPL6398="GENE_SYMBOL", GPL11532="gene_assignment", GPL4133="GENE_SYMBOL",
                     GPL10558="Symbol", GPL6244="gene_assignment", GPL14871="GENE_ID",
                     GPL6104="Symbol", GPL6255="SYMBOL")
  col <- unname(platform_cols[gpl])
  stopifnot(length(col)==1, !is.na(col))
  ann <- fread(file.path("platform_cache", paste0(gpl, "_compact.tsv")),
               sep="\t", header=TRUE, select=c("ID", col), colClasses="character", quote="", na.strings=NULL)
  stopifnot(col %in% names(ann), !anyDuplicated(ann$ID))
  ii <- match(featureNames(g), ann$ID)
  cat("Platform", gpl, "annotation match", sum(!is.na(ii)), "/", length(ii), "\n")
  stopifnot(sum(!is.na(ii)) > length(ii)*0.90)
  fd <- as.data.frame(ann[ii, ..col])
  rownames(fd) <- featureNames(g)
  featureData(g) <- Biobase::AnnotatedDataFrame(fd)
  pd <- pData(g)
  fwrite(data.table(gsm=rownames(pd), pd), file.path("metadata", paste0(GEO, "_all.tsv")), sep="\t")
  list(g)
}
dir.create("metadata", showWarnings=FALSE)
record_selection <- function(id, ex, subject, group, covar_df=NULL) {
  d <- data.table(gsm=colnames(ex), group=as.character(group),
                  subject=if(is.null(subject)) rep(NA_character_, ncol(ex)) else as.character(subject))
  if (!is.null(subject)) {
    valid <- d[!is.na(subject) & group %in% c("Pre","Post"), .(paired=all(c("Pre","Post") %in% group)), by=subject]
    d[, included:=!is.na(subject) & subject %in% valid[paired==TRUE,subject]]
  } else d[, included:=group %in% c("Pre","Post")]
  if(!is.null(covar_df)) d <- cbind(d, as.data.table(covar_df))
  fwrite(d, file.path("metadata", paste0(id,"_selected.tsv")), sep="\t")
}


dir.create("./deg_S12/endurance", showWarnings = FALSE)
dir.create("./deg_S12/resistance", showWarnings = FALSE)

# 1. 解析 Affy ST 芯片 (GPL17586 / GPL6244) 的 gene_assignment
parse_hugene_symbol <- function(ga) {
  ga <- as.character(ga)
  first_hit <- sub(" ///.*", "", ga)
  parts <- strsplit(first_hit, " // ", fixed = TRUE)
  sapply(parts, function(x) if (length(x) >= 2 && x[2] != "---") trimws(x[2]) else "")
}

# 2. RefSeq (NM_xxx.1) -> 官方 Symbol (用于 GPL2700 / GPL2507)
map_refseq_to_symbol <- function(acc) {
  acc_clean <- sub("\\.[0-9]+$", "", trimws(as.character(acc)))
  res <- rep("", length(acc_clean))
  ok <- !is.na(acc_clean) & nzchar(acc_clean)
  if (any(ok)) {
    u <- unique(acc_clean[ok])
    m <- suppressMessages(mapIds(org.Hs.eg.db, keys = u, keytype = "REFSEQ",
                                 column = "SYMBOL", multiVals = "first"))
    mapped <- unname(m[acc_clean[ok]])
    mapped[is.na(mapped)] <- ""
    res[ok] <- mapped
  }
  res
}

# 3. Brainarray Entrez ID (10000_at) -> 官方 Symbol (用于 GPL20880 / GSE117525)
map_entrez_at_to_symbol <- function(ids) {
  ent <- sub("_at$", "", trimws(as.character(ids)))
  res <- rep("", length(ent))
  ok <- grepl("^[0-9]+$", ent)
  if (any(ok)) {
    u <- unique(ent[ok])
    m <- suppressMessages(mapIds(org.Hs.eg.db, keys = u, keytype = "ENTREZID",
                                 column = "SYMBOL", multiVals = "first"))
    mapped <- unname(m[ent[ok]])
    mapped[is.na(mapped)] <- ""
    res[ok] <- mapped
  }
  res
}

# 4. 统一 limma 引擎（支持配对 ~ subject + group 或非配对 + 协变量）
run_limma_s12 <- function(run_name, subdir, ex, sym, group, subject = NULL, covar_df = NULL) {
  record_selection(run_name, ex, subject, group, covar_df)
  keep_g <- !is.na(group) & group %in% c("Pre", "Post")
  ex    <- ex[, keep_g, drop = FALSE]
  group <- group[keep_g]
  if (!is.null(subject))  subject  <- subject[keep_g]
  if (!is.null(covar_df)) covar_df <- covar_df[keep_g, , drop = FALSE]
  
  is_paired <- FALSE
  n_pairs <- NA_integer_
  
  if (!is.null(subject)) {
    tab <- table(subject, group)
    valid_subj <- rownames(tab)[tab[, "Pre"] >= 1 & tab[, "Post"] >= 1]
    keep_p  <- subject %in% valid_subj
    ex      <- ex[, keep_p, drop = FALSE]
    subject <- factor(subject[keep_p])
    group   <- factor(group[keep_p], levels = c("Pre", "Post"))
    # 若同一受试者同组出现重复，取均值避免破坏配对
    if (any(table(subject, group) > 1)) {
      key <- paste(subject, group, sep = "___")
      ukey <- unique(key)
      ex <- sapply(ukey, function(k) rowMeans(ex[, which(key == k), drop = FALSE], na.rm = TRUE))
      ex[is.nan(ex)] <- NA
      ex <- as.matrix(ex)
      subject <- factor(sub("___.*", "", ukey))
      group   <- factor(sub(".*___", "", ukey), levels = c("Pre", "Post"))
    }
    is_paired <- TRUE
    n_pairs <- length(levels(subject))
    design <- model.matrix(~ subject + group)
  } else {
    group <- factor(group, levels = c("Pre", "Post"))
    if (!is.null(covar_df)) {
      df_d <- cbind(covar_df, group = group)
      design <- model.matrix(as.formula(paste("~", paste(colnames(df_d), collapse = " + "))), data = df_d)
    } else {
      design <- model.matrix(~ group)
    }
  }
  
  # 探针过滤 + 统一大写基因名
  sym <- toupper(trimws(sub(" ///.*", "", as.character(sym))))
  valid_probe <- !is.na(sym) & nzchar(sym) & sym != "---"
  ex  <- ex[valid_probe, , drop = FALSE]
  sym <- sym[valid_probe]
  
  ok_na <- rowSums(!is.na(ex[, group == "Pre", drop = FALSE])) >= 3 &
    rowSums(!is.na(ex[, group == "Post", drop = FALSE])) >= 3
  ex  <- ex[ok_na, , drop = FALSE]
  sym <- sym[ok_na]
  
  # 自动 log2 + quantile + 多探针聚合
  did_log2 <- FALSE
  if (max(ex, na.rm = TRUE) > 50 && min(ex, na.rm = TRUE) >= 0) {
    ex <- log2(ex + 1)
    did_log2 <- TRUE
  }
  ex <- normalizeBetweenArrays(ex, method = "quantile")
  ex <- avereps(ex, ID = sym)
  ex[is.nan(ex)] <- NA
  
  aw <- tryCatch(arrayWeights(ex, design), error = function(e) NULL)
  fit <- if (!is.null(aw)) lmFit(ex, design, weights = aw) else lmFit(ex, design)
  fit2 <- eBayes(fit, trend = TRUE, robust = TRUE)
  
  tt <- topTable(fit2, coef = "groupPost", number = Inf, sort.by = "P")
  tt$gene <- rownames(tt)
  tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  
  out_dir <- file.path("deg_S12", subdir)
  fwrite(tt, file.path(out_dir, paste0(run_name, "_full.tsv")), sep = "\t")
  deg <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.58)
  fwrite(deg, file.path(out_dir, paste0(run_name, "_deg.tsv")), sep = "\t")
  
  # 打印精简审计信息
  n_pre <- sum(group == "Pre"); n_post <- sum(group == "Post")
  cat(sprintf("\n[%s | %s] Design=%s (Pre=%d, Post=%d%s) | Genes=%d | log2=%s\n",
              subdir, run_name, ifelse(is_paired, "Paired", "Unpaired"),
              n_pre, n_post, ifelse(is_paired, paste0(", Pairs=", n_pairs), ""),
              nrow(ex), did_log2))
  cat(sprintf("  DEGs(FDR<.05 & |FC|>.58)=%d (Up:%d, Dn:%d) | FDR<.05=%d | P<.05=%d\n",
              nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0),
              sum(tt$adj.P.Val < 0.05, na.rm = TRUE), sum(tt$P.Value < 0.05, na.rm = TRUE)))
  up5 <- head(tt[tt$logFC > 0, ], 5); dn5 <- head(tt[tt$logFC < 0, ], 5)
  cat("  Top5 Up:", paste0(up5$gene, "(", round(up5$logFC, 2), ")", collapse = ", "), "\n")
  cat("  Top5 Dn:", paste0(dn5$gene, "(", round(dn5$logFC, 2), ")", collapse = ", "), "\n")
  
  markers <- c("COL4A1", "SPARC", "VEGFA", "PPARGC1A", "CKMT2", "MSTN")
  mk <- tt[tt$gene %in% markers, ]
  if (nrow(mk) > 0) {
    mk_str <- paste0(mk$gene, "=", round(mk$logFC, 2), "(P=", signif(mk$P.Value, 2), ")", collapse = "; ")
    cat("  Markers:", mk_str, "\n")
  }
}

safe_run <- function(name, expr) {
  tryCatch(expr, error = function(e) cat("\n[ERROR]", name, "->", conditionMessage(e), "\n"))
}

run_all_s12 <- function() {
  # ================= A. 长期耐力 (9 对比) =================
  safe_run("GSE111551", {
    g <- getGEO("GSE111551", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s12("GSE111551", "endurance", exprs(g), parse_hugene_symbol(fd[["gene_assignment"]]),
                  group   = ifelse(grepl("pretraining", pd$source_name_ch1), "Pre", "Post"),
                  subject = sub(".*_([0-9]+)$", "\\1", as.character(pd$title)))
  })
  
  safe_run("GSE72462", {
    g <- getGEO("GSE72462", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s12("GSE72462", "endurance", exprs(g), parse_hugene_symbol(fd[["gene_assignment"]]),
                  group   = ifelse(grepl("^Baseline", pd$title), "Pre", "Post"),
                  subject = str_extract(as.character(pd$source_name_ch1), "subject [0-9]+"))
  })
  
  safe_run("GSE20319", {
    g <- getGEO("GSE20319", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s12("GSE20319", "endurance", exprs(g), fd[["Symbol"]],
                  group   = ifelse(grepl("non-active", pd$characteristics_ch1), "Pre", "Post"),
                  subject = sub("_.*", "", as.character(pd$title)))
  })
  
  safe_run("GSE43760", {
    g <- getGEO("GSE43760", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s12("GSE43760", "endurance", exprs(g), parse_hugene_symbol(fd[["gene_assignment"]]),
                  group   = ifelse(grepl("baseline", pd$characteristics_ch1.3), "Pre", "Post"),
                  subject = as.character(pd$characteristics_ch1))
  })
  
  safe_run("GSE27536", {
    g <- getGEO("GSE27536", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.1 == "disease state: healthy"
    run_limma_s12("GSE27536", "endurance", exprs(g)[, keep], fd[["Gene Symbol"]],
                  group   = ifelse(grepl("sedentary", pd$characteristics_ch1.2[keep]), "Pre", "Post"),
                  subject = as.character(pd$characteristics_ch1.4[keep]))
  })
  
  safe_run("GSE9103", {
    g <- getGEO("GSE9103", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    cov <- data.frame(age = factor(ifelse(grepl("old", pd$source_name_ch1, ignore.case = TRUE), "Old", "Young")))
    run_limma_s12("GSE9103", "endurance", exprs(g), fd[["Gene Symbol"]],
                  group = ifelse(grepl("trained", pd$source_name_ch1, ignore.case = TRUE), "Post", "Pre"),
                  covar_df = cov)
  })
  
  safe_run("GSE1786", {
    g <- getGEO("GSE1786", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- grepl("healthy", pd$title, ignore.case = TRUE)
    run_limma_s12("GSE1786", "endurance", exprs(g)[, keep], fd[["Gene Symbol"]],
                  group = ifelse(grepl("trained", pd$title[keep], ignore.case = TRUE), "Post", "Pre"))
  })
  
  # ================= B. 长期抗阻 (6 独立对比) =================
  safe_run("GSE47881", {
    g <- getGEO("GSE47881", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s12("GSE47881", "resistance", exprs(g), fd[["Gene Symbol"]],
                  group   = ifelse(grepl("pre-training", pd$characteristics_ch1.2), "Pre", "Post"),
                  subject = as.character(pd$characteristics_ch1))
  })
  
  safe_run("GSE8479", {
    g <- getGEO("GSE8479", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.5 %in% c("Sample Group: O", "Sample Group: OE")
    run_limma_s12("GSE8479", "resistance", exprs(g)[, keep], map_refseq_to_symbol(fd[["GB_ACC"]]),
                  group   = ifelse(pd$characteristics_ch1.5[keep] == "Sample Group: O", "Pre", "Post"),
                  subject = sub("EB$", "", as.character(pd$title[keep])))
  })
  
  safe_run("GSE16907", {
    gset <- getGEO("GSE16907", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")
    g <- gset[[which(sapply(gset, annotation) == "GPL2507")[1]]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$source_name_ch1 %in% c("power training: 0month", "power training: 12month")
    run_limma_s12("GSE16907", "resistance", exprs(g)[, keep], map_refseq_to_symbol(fd[["GB_ACC"]]),
                  group   = ifelse(grepl("0month", pd$source_name_ch1[keep]), "Pre", "Post"),
                  subject = sub(".*_[AC]([0-9]+)_new$", "\\1", as.character(pd$title[keep])))
  })
  
  safe_run("GSE106865", {
    g <- getGEO("GSE106865", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.3 == "resistance_exercise_status: pre"
    run_limma_s12("GSE106865", "resistance", exprs(g)[, keep], fd[["Symbol"]],
                  group   = ifelse(grepl("untrained", pd$characteristics_ch1.2[keep]), "Pre", "Post"),
                  subject = str_extract(as.character(pd$title[keep]), "male_[0-9]+"))
  })
  
  safe_run("GSE28422", {
    g <- getGEO("GSE28422", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.3 == "time point: Basal"
    cov <- data.frame(
      age = factor(pd$characteristics_ch1[keep]),
      sex = factor(pd$characteristics_ch1.1[keep])
    )
    run_limma_s12("GSE28422", "resistance", exprs(g)[, keep], fd[["Gene Symbol"]],
                  group = ifelse(grepl("Untrained", pd$characteristics_ch1.2[keep]), "Pre", "Post"),
                  covar_df = cov)
  })
  
  safe_run("GSE117525", {
    g <- getGEO("GSE117525", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); ex <- exprs(g)
    ch_all <- apply(pd[, grep("^characteristics_ch1", colnames(pd)), drop = FALSE], 1, paste, collapse = " | ")
    grp <- ifelse(grepl("after training", ch_all, ignore.case = TRUE), "Post",
                  ifelse(grepl("baseline", ch_all, ignore.case = TRUE), "Pre", NA))
    subj <- trimws(sub("^subjectid:\\s*", "", as.character(pd$characteristics_ch1.2)))
    run_limma_s12("GSE117525", "resistance", ex, map_entrez_at_to_symbol(rownames(ex)),
                  group = grp, subject = subj)
  })
  
  # ================= C. 双臂拆分 (GSE48278 & GSE58249) =================
  safe_run("GSE48278", {
    g <- getGEO("GSE48278", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    # 耐力组：A + C + D
    keep_e <- grepl("exercise group: [ACD] ", pd$characteristics_ch1.1)
    run_limma_s12("GSE48278_Endurance", "endurance", exprs(g)[, keep_e], fd[["Gene Symbol"]],
                  group   = ifelse(grepl("PRE", pd$source_name_ch1[keep_e]), "Pre", "Post"),
                  subject = as.character(pd$characteristics_ch1.5[keep_e]))
    # 抗阻组：F
    keep_r <- grepl("exercise group: F ", pd$characteristics_ch1.1)
    run_limma_s12("GSE48278_Resistance", "resistance", exprs(g)[, keep_r], fd[["Gene Symbol"]],
                  group   = ifelse(grepl("PRE", pd$source_name_ch1[keep_r]), "Pre", "Post"),
                  subject = as.character(pd$characteristics_ch1.5[keep_r]))
  })
  
  safe_run("GSE58249", {
    g <- getGEO("GSE58249", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    subj_all <- sub("^(Pre|Post)-([0-9]+)-.*", "\\2", as.character(pd$title))
    # 耐力组
    keep_e <- grepl("AEROBIC", pd$characteristics_ch1.2)
    run_limma_s12("GSE58249_Endurance", "endurance", exprs(g)[, keep_e], fd[["Symbol"]],
                  group   = ifelse(grepl("PRE", pd$characteristics_ch1.3[keep_e]), "Pre", "Post"),
                  subject = subj_all[keep_e])
    # 抗阻组
    keep_r <- grepl("RESISTANCE", pd$characteristics_ch1.2)
    run_limma_s12("GSE58249_Resistance", "resistance", exprs(g)[, keep_r], fd[["Symbol"]],
                  group   = ifelse(grepl("PRE", pd$characteristics_ch1.3[keep_r]), "Pre", "Post"),
                  subject = subj_all[keep_r])
  })
}

dir.create("deg_S12_history",showWarnings=FALSE)
dir.create("deg_S12_history/endurance",showWarnings=FALSE)
dir.create("deg_S12_history/resistance",showWarnings=FALSE)
# Historical GSE58249 fragment recovered from R console history; NOT independently raw-replayed. Preserved for provenance, do not execute blindly.
g <- getGEO("GSE58249", GSEMatrix = TRUE, getGPL = TRUE,
destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
ex_all <- exprs(g); pd_all <- pData(g); fd <- fData(g)
good_col <- colMeans(is.na(ex_all)) < 0.5
ex_all <- ex_all[, good_col, drop = FALSE]
pd_all <- pd_all[good_col, , drop = FALSE]
run_58249_arm <- function(arm_pattern, run_name, subdir) {
keep <- grepl(arm_pattern, pd_all$characteristics_ch1.2)
ex   <- ex_all[, keep, drop = FALSE]
pd   <- pd_all[keep, , drop = FALSE]
subj <- factor(sub("^(Pre|Post)-([0-9]+)-.*", "\\2", as.character(pd$title)))
grp  <- factor(ifelse(grepl("PRE", pd$characteristics_ch1.3), "Pre", "Post"), levels = c("Pre", "Post"))
record_selection(paste0(run_name,"_history"),ex,subj,grp)
sym <- toupper(trimws(sub(" ///.*", "", as.character(fd[["Symbol"]]))))
ok  <- !is.na(sym) & nzchar(sym) & sym != "---"
ex  <- normalizeBetweenArrays(ex[ok, , drop = FALSE], method = "quantile")
ex  <- avereps(ex, ID = sym[ok])
design <- model.matrix(~ subj + grp)
aw <- tryCatch(arrayWeights(ex, design), error = function(e) NULL)
fit <- if (!is.null(aw)) lmFit(ex, design, weights = aw) else lmFit(ex, design)
fit2 <- eBayes(fit, trend = TRUE, robust = TRUE)
tt <- topTable(fit2, coef = "grpPost", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
fwrite(tt, file.path("deg_S12_history", subdir, paste0(run_name, "_full.tsv")), sep = "\t")
deg <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.58)
fwrite(deg, file.path("deg_S12_history", subdir, paste0(run_name, "_deg.tsv")), sep = "\t")
cat(sprintf("\n[%s | %s] Pairs=%d | Genes=%d | DEGs(FDR<.05 & |FC|>.58)=%d | P<.05=%d\n",
subdir, run_name, length(levels(subj)), nrow(ex), nrow(deg), sum(tt$P.Value < 0.05)))
markers <- c("COL4A1", "SPARC", "VEGFA", "PPARGC1A", "CKMT2", "MSTN")
mk <- tt[tt$gene %in% markers, ]
cat("  Markers:", paste0(mk$gene, "=", round(mk$logFC, 2), "(P=", signif(mk$P.Value, 2), ")", collapse = "; "), "\n")
}
run_58249_arm("AEROBIC",    "GSE58249_Endurance",  "endurance")
run_58249_arm("RESISTANCE", "GSE58249_Resistance", "resistance")
