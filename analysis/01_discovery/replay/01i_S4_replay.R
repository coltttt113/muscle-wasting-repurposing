options(timeout = 600)
Sys.setenv(VROOM_CONNECTION_SIZE = 500072)

library(GEOquery)
library(limma)
library(data.table)
library(stringr)
library(AnnotationDbi)
library(org.Hs.eg.db)

dir.create("./deg_S4", showWarnings = FALSE)
# Replay original code using read-only local GEO series matrices and exact platform tables.
# Output is isolated; no changes to original files.
local_geo_cache <- Sys.getenv("BIOINFO_GEO_CACHE", "./geo_cache")
getGEO <- function(GEO, ...) {
  cat("Loading cached", GEO, "\n")
  fn <- file.path(local_geo_cache, paste0(GEO, "_series_matrix.txt.gz"))
  g <- GEOquery::getGEO(filename = fn, getGPL = FALSE, returnType = "ExpressionSet")
  if (is.list(g)) g <- g[[1]]
  stopifnot(inherits(g, "ExpressionSet"))
  gpl <- annotation(g)
  platform_cols <- c(GPL570="Gene Symbol", GPL17692="gene_assignment", GPL6480="GENE_SYMBOL",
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


parse_hugene_symbol <- function(ga) {
  ga <- as.character(ga)
  first_hit <- sub(" ///.*", "", ga)
  parts <- strsplit(first_hit, " // ", fixed = TRUE)
  sapply(parts, function(x) if (length(x) >= 2 && x[2] != "---") trimws(x[2]) else "")
}

map_entrez_to_symbol <- function(ids) {
  ent <- trimws(as.character(ids))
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

run_limma_s4 <- function(run_name, ex, sym, group, subject = NULL, covar_df = NULL) {
record_selection(run_name, ex, subject, group, covar_df)
  keep_g <- !is.na(group) & group %in% c("Pre", "Post")
  ex    <- ex[, keep_g, drop = FALSE]
  group <- group[keep_g]
  if (!is.null(subject))  subject  <- subject[keep_g]
  if (!is.null(covar_df)) covar_df <- covar_df[keep_g, , drop = FALSE]
  
  is_paired <- FALSE; n_pairs <- NA_integer_
  if (!is.null(subject)) {
    tab <- table(subject, group)
    valid_subj <- rownames(tab)[tab[, "Pre"] >= 1 & tab[, "Post"] >= 1]
    keep_p  <- subject %in% valid_subj
    ex      <- ex[, keep_p, drop = FALSE]
    subject <- factor(subject[keep_p])
    group   <- factor(group[keep_p], levels = c("Pre", "Post"))
    if (any(table(subject, group) > 1)) {
      key <- paste(subject, group, sep = "___"); ukey <- unique(key)
      ex <- sapply(ukey, function(k) rowMeans(ex[, which(key == k), drop = FALSE], na.rm = TRUE))
      ex[is.nan(ex)] <- NA; ex <- as.matrix(ex)
      subject <- factor(sub("___.*", "", ukey))
      group   <- factor(sub(".*___", "", ukey), levels = c("Pre", "Post"))
    }
    is_paired <- TRUE; n_pairs <- length(levels(subject))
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
  
  sym <- toupper(trimws(sub(" ///.*", "", as.character(sym))))
  valid_probe <- !is.na(sym) & nzchar(sym) & sym != "---"
  ex <- ex[valid_probe, , drop = FALSE]; sym <- sym[valid_probe]
  
  ok_na <- rowSums(!is.na(ex[, group == "Pre", drop = FALSE])) >= 3 &
    rowSums(!is.na(ex[, group == "Post", drop = FALSE])) >= 3
  ex <- ex[ok_na, , drop = FALSE]; sym <- sym[ok_na]
  
  did_log2 <- FALSE
  if (max(ex, na.rm = TRUE) > 50 && min(ex, na.rm = TRUE) >= 0) {
    ex <- log2(ex + 1); did_log2 <- TRUE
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
  
  fwrite(tt, file.path("deg_S4", paste0(run_name, "_full.tsv")), sep = "\t")
  deg <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.58)
  fwrite(deg, file.path("deg_S4", paste0(run_name, "_deg.tsv")), sep = "\t")
  
  cat(sprintf("\n[%s] Design=%s (Pre=%d, Post=%d%s) | Genes=%d | log2=%s\n",
              run_name, ifelse(is_paired, "Paired", "Unpaired"),
              sum(group == "Pre"), sum(group == "Post"),
              ifelse(is_paired, paste0(", Pairs=", n_pairs), ""),
              nrow(ex), did_log2))
  cat(sprintf("  DEGs(FDR<.05 & |FC|>.58)=%d (Up:%d, Dn:%d) | FDR<.05=%d | P<.05=%d\n",
              nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0),
              sum(tt$adj.P.Val < 0.05, na.rm = TRUE), sum(tt$P.Value < 0.05, na.rm = TRUE)))
  up5 <- head(tt[tt$logFC > 0, ], 5); dn5 <- head(tt[tt$logFC < 0, ], 5)
  cat("  Top5 Up:", paste0(up5$gene, "(", round(up5$logFC, 2), ")", collapse = ", "), "\n")
  cat("  Top5 Dn:", paste0(dn5$gene, "(", round(dn5$logFC, 2), ")", collapse = ", "), "\n")
  
  markers <- c("NR4A3", "PPARGC1A", "FOS", "EGR1", "PDK4", "HSPA1A")
  mk <- tt[tt$gene %in% markers, ]
  if (nrow(mk) > 0) {
    cat("  Markers:", paste0(mk$gene, "=", round(mk$logFC, 2), "(P=", signif(mk$P.Value, 2), ")", collapse = "; "), "\n")
  }
}

safe_run <- function(name, expr) {
  tryCatch(expr, error = function(e) cat("\n[ERROR]", name, "->", conditionMessage(e), "\n"))
}

run_all_s4 <- function() {
  # 1) GSE41769: 仅保留 exercised leg == biopsied leg
  safe_run("GSE41769", {
    g <- getGEO("GSE41769", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    ex_leg <- sub("^exercised leg:\\s*", "", as.character(pd$characteristics_ch1.4))
    bi_leg <- sub("^biopsied leg:\\s*", "", as.character(pd$characteristics_ch1.6))
    keep <- ex_leg == bi_leg
    run_limma_s4("GSE41769", exprs(g)[, keep], parse_hugene_symbol(fd[["gene_assignment"]]),
                 group   = ifelse(grepl("T0", pd$characteristics_ch1.5[keep]), "Pre", "Post"),
                 subject = as.character(pd$characteristics_ch1[keep]))
  })
  
  # 2) GSE43219
  safe_run("GSE43219", {
    g <- getGEO("GSE43219", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s4("GSE43219", exprs(g), fd[["GENE_SYMBOL"]],
                 group   = ifelse(grepl("before", pd$characteristics_ch1.3), "Pre", "Post"),
                 subject = sub("_.*", "", as.character(pd$title)))
  })
  
  # 3) GSE43856: 仅保留骨骼肌 SMU0 (baseline) vs SMU1 (3h post)
  safe_run("GSE43856", {
    g <- getGEO("GSE43856", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- grepl("SMU[01]$", as.character(pd$title))
    run_limma_s4("GSE43856", exprs(g)[, keep], fd[["Symbol"]],
                 group   = ifelse(grepl("SMU0$", pd$title[keep]), "Pre", "Post"),
                 subject = substr(as.character(pd$title[keep]), 1, 1))
  })
  
  # 4) GSE59088: 拆出耐力 (E) 与抗阻 (S) 的 2.5h vs Pre
  safe_run("GSE59088", {
    g <- getGEO("GSE59088", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g); sym <- parse_hugene_symbol(fd[["gene_assignment"]])
    subj <- sub("[A-Z]_.*", "", as.character(pd$title))
    keep_e <- grepl("_E_(Pre|2\\.5h)$", pd$title)
    run_limma_s4("GSE59088_Endurance", exprs(g)[, keep_e], sym,
                 group = ifelse(grepl("_Pre$", pd$title[keep_e]), "Pre", "Post"), subject = subj[keep_e])
    keep_r <- grepl("_S_(Pre|2\\.5h)$", pd$title)
    run_limma_s4("GSE59088_Resistance", exprs(g)[, keep_r], sym,
                 group = ifelse(grepl("_Pre$", pd$title[keep_r]), "Pre", "Post"), subject = subj[keep_r])
  })
  
  # 5) GSE59363: 仅取 NGT 健康组 0min vs recovery (3h)
  safe_run("GSE59363", {
    g <- getGEO("GSE59363", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- grepl("_NGT_(0min|recovery)_", pd$title)
    run_limma_s4("GSE59363", exprs(g)[, keep], parse_hugene_symbol(fd[["gene_assignment"]]),
                 group   = ifelse(grepl("0min", pd$title[keep]), "Pre", "Post"),
                 subject = str_extract(as.character(pd$title[keep]), "rep[0-9]+"))
  })
  
  # 6) GSE33603: Pre vs 3hrs 未按摩对照腿
  safe_run("GSE33603", {
    g <- getGEO("GSE33603", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    msg_leg <- sub("^massage leg:\\s*", "", as.character(pd$characteristics_ch1.1))
    bio_leg <- sub("^biopsy leg:\\s*",  "", as.character(pd$characteristics_ch1.3))
    keep <- pd$characteristics_ch1.2 == "time: Pre" |
      (pd$characteristics_ch1.2 == "time: 3hrs" & msg_leg != bio_leg)
    run_limma_s4("GSE33603", exprs(g)[, keep], map_entrez_to_symbol(fd[["GENE_ID"]]),
                 group   = ifelse(pd$characteristics_ch1.2[keep] == "time: Pre", "Pre", "Post"),
                 subject = as.character(pd$characteristics_ch1[keep]))
  })
  
  # 7) GSE27285: baseline vs Diet A Control 3h
  safe_run("GSE27285", {
    g <- getGEO("GSE27285", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.2 == "time: baseline" |
      (pd$characteristics_ch1.2 == "time: 3 hours after exercise" & pd$characteristics_ch1.1 == "diet: Diet A - Control")
    run_limma_s4("GSE27285", exprs(g)[, keep], fd[["Symbol"]],
                 group   = ifelse(pd$characteristics_ch1.2[keep] == "time: baseline", "Pre", "Post"),
                 subject = as.character(pd$characteristics_ch1.3[keep]))
  })
  
  # 8) GSE19062: Placebo 组 baseline vs 3hours
  safe_run("GSE19062", {
    g <- getGEO("GSE19062", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.2 == "supplement: Placebo" &
      pd$source_name_ch1 %in% c("vastus lateralis muscle, baseline", "vastus lateralis muscle, post exercise, 3hours")
    run_limma_s4("GSE19062", exprs(g)[, keep], fd[["SYMBOL"]],
                 group   = ifelse(grepl("baseline", pd$source_name_ch1[keep]), "Pre", "Post"),
                 subject = str_extract(as.character(pd$title[keep]), "subject [0-9]+"))
  })
  
  # 9) GSE23697: 对侧未运动 vs 离心运动后 3h
  safe_run("GSE23697", {
    g <- getGEO("GSE23697", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    run_limma_s4("GSE23697", exprs(g), fd[["GENE_SYMBOL"]],
                 group   = ifelse(grepl("not exercised", pd$characteristics_ch1.4), "Pre", "Post"),
                 subject = str_extract(as.character(pd$title), "SS[0-9]+"))
  })
  
  # 10) GSE28422: Untrained 组 Basal vs 4hrs post exercise
  safe_run("GSE28422_Acute", {
    g <- getGEO("GSE28422", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
    pd <- pData(g); fd <- fData(g)
    keep <- pd$characteristics_ch1.2 == "training state: Untrained"
    cov <- data.frame(age = factor(pd$characteristics_ch1[keep]), sex = factor(pd$characteristics_ch1.1[keep]))
    run_limma_s4("GSE28422_Acute", exprs(g)[, keep], fd[["Gene Symbol"]],
                 group    = ifelse(grepl("Basal", pd$characteristics_ch1.3[keep]), "Pre", "Post"),
                 covar_df = cov)
  })
}

out <- capture.output(run_all_s4())
writeLines(out, "step1_S4_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
