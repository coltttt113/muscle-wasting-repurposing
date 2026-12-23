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
fwrite(tt, file.path("deg_S12", subdir, paste0(run_name, "_full.tsv")), sep = "\t")
deg <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.58)
fwrite(deg, file.path("deg_S12", subdir, paste0(run_name, "_deg.tsv")), sep = "\t")
cat(sprintf("\n[%s | %s] Pairs=%d | Genes=%d | DEGs(FDR<.05 & |FC|>.58)=%d | P<.05=%d\n",
subdir, run_name, length(levels(subj)), nrow(ex), nrow(deg), sum(tt$P.Value < 0.05)))
markers <- c("COL4A1", "SPARC", "VEGFA", "PPARGC1A", "CKMT2", "MSTN")
mk <- tt[tt$gene %in% markers, ]
cat("  Markers:", paste0(mk$gene, "=", round(mk$logFC, 2), "(P=", signif(mk$P.Value, 2), ")", collapse = "; "), "\n")
}
run_58249_arm("AEROBIC",    "GSE58249_Endurance",  "endurance")
run_58249_arm("RESISTANCE", "GSE58249_Resistance", "resistance")
