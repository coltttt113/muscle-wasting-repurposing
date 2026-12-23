options(timeout = 600)
Sys.setenv(VROOM_CONNECTION_SIZE = 500072)
library(GEOquery)
library(limma)
library(data.table)
library(stringr)
dir.create("./deg_S3", showWarnings = FALSE)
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

# 解析 GPL17692 (HuGene 2.1 ST) 的 gene_assignment 第二字段
parse_hugene_symbol <- function(ga) {
ga <- as.character(ga)
first_hit <- sub(" ///.*", "", ga)
parts <- strsplit(first_hit, " // ", fixed = TRUE)
sapply(parts, function(x) if (length(x) >= 2 && x[2] != "---") trimws(x[2]) else "")
}
# 核心函数：探针聚合 + 自动 log2/quantile + 严格配对 limma
run_paired_limma_s3 <- function(gse_id, ex, sym, subject, group, avg_techrep = FALSE) {
record_selection(gse_id, ex, subject, group)
# 1. 若存在技术重复，按 (subject, group) 先取均值
if (avg_techrep) {
key <- paste(subject, group, sep = "___")
ukey <- unique(key)
ex_avg <- sapply(ukey, function(k) {
idx <- which(key == k)
if (length(idx) == 1) ex[, idx] else rowMeans(ex[, idx, drop = FALSE], na.rm = TRUE)
})
ex_avg[is.nan(ex_avg)] <- NA
ex <- as.matrix(ex_avg)
subject <- sub("___.*", "", ukey)
group   <- sub(".*___", "", ukey)
}
# 2. 仅保留 Pre 和 Post 都齐全的完整配对受试者
tab <- table(subject, group)
if (!all(c("Pre", "Post") %in% colnames(tab))) stop("Missing Pre or Post group!")
valid_subj <- rownames(tab)[tab[, "Pre"] >= 1 & tab[, "Post"] >= 1]
keep_pair <- subject %in% valid_subj
ex      <- ex[, keep_pair, drop = FALSE]
subject <- factor(subject[keep_pair])
group   <- factor(group[keep_pair], levels = c("Pre", "Post"))
# 3. 过滤空基因名，并处理 " /// " 多基因映射（取首个官方 Symbol）
sym <- trimws(sub(" ///.*", "", as.character(sym)))
valid_probe <- !is.na(sym) & nzchar(sym) & sym != "---"
ex  <- ex[valid_probe, , drop = FALSE]
sym <- sym[valid_probe]
# 4. 过滤缺失值过多的探针（两组各至少保留 3 个非 NA 值）
ok_na <- rowSums(!is.na(ex[, group == "Pre", drop = FALSE])) >= 3 &
rowSums(!is.na(ex[, group == "Post", drop = FALSE])) >= 3
ex  <- ex[ok_na, , drop = FALSE]
sym <- sym[ok_na]
# 5. 自动判断是否需要 log2 + quantile 标准化
did_log2 <- FALSE
if (max(ex, na.rm = TRUE) > 50 && min(ex, na.rm = TRUE) >= 0) {
ex <- log2(ex + 1)
did_log2 <- TRUE
}
ex <- normalizeBetweenArrays(ex, method = "quantile")
# 6. 同基因多探针取均值聚合
ex <- avereps(ex, ID = sym)
ex[is.nan(ex)] <- NA
# 7. 配对线性模型：~ subject + group（系数 groupPost 严格等于 Post - Pre）
design <- model.matrix(~ subject + group)
aw <- tryCatch(arrayWeights(ex, design), error = function(e) NULL)
fit <- if (!is.null(aw)) lmFit(ex, design, weights = aw) else lmFit(ex, design)
fit2 <- eBayes(fit, trend = TRUE, robust = TRUE)
tt <- topTable(fit2, coef = "groupPost", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
# 8. 保存全基因结果（供 Step 2 RRA/Meta）和过滤后 DEG
fwrite(tt, file.path("deg_S3", paste0(gse_id, "_full.tsv")), sep = "\t")
deg <- subset(tt, adj.P.Val < 0.05 & abs(logFC) > 0.58)
fwrite(deg, file.path("deg_S3", paste0(gse_id, "_deg.tsv")), sep = "\t")
# 9. 打印审计信息
cat("\n==================================================\n")
cat(gse_id, "| Pairs:", length(valid_subj), "| Samples:", ncol(ex),
"| Genes:", nrow(ex), "| log2:", did_log2, "| arrayWeights:", !is.null(aw), "\n")
cat("DEGs (FDR<0.05 & |logFC|>0.58):", nrow(deg),
"(Up:", sum(deg$logFC > 0), ", Down:", sum(deg$logFC < 0), ")\n")
cat("DEGs (FDR<0.05, any FC):", sum(tt$adj.P.Val < 0.05, na.rm = TRUE),
"| Raw P<0.05:", sum(tt$P.Value < 0.05, na.rm = TRUE), "\n")
up8 <- head(tt[tt$logFC > 0, ], 8)
dn8 <- head(tt[tt$logFC < 0, ], 8)
cat("Top 8 Up  :", paste0(up8$gene, "(", round(up8$logFC, 2), ")", collapse = ", "), "\n")
cat("Top 8 Down:", paste0(dn8$gene, "(", round(dn8$logFC, 2), ")", collapse = ", "), "\n")
markers <- c("PPARGC1A", "CKMT2", "PDK4", "FBXO32", "TRIM63", "CDKN1A", "GADD45A")
mk <- tt[tt$gene %in% markers, c("gene", "logFC", "P.Value", "adj.P.Val")]
if (nrow(mk) > 0) {
cat("Markers check (Post vs Pre):\n")
print(mk, row.names = FALSE)
}
invisible(tt)
}
run_all_s3 <- function() {
# 1) GSE14901: 14 days cast vs time 0 (precast), paired by Dxx
g <- getGEO("GSE14901", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
pd <- pData(g); fd <- fData(g)
keep <- pd$characteristics_ch1.2 %in% c("time: 0", "time: 14 days")
run_paired_limma_s3(
"GSE14901", exprs(g)[, keep], fd[["Gene Symbol"]],
subject = sub(".*_(D[0-9]+)$", "\\1", as.character(pd$title[keep])),
group   = ifelse(pd$characteristics_ch1.2[keep] == "time: 0", "Pre", "Post")
)
# 2) GSE21496: 48h unloading vs control (0h), paired by leading subject number
g <- getGEO("GSE21496", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
pd <- pData(g); fd <- fData(g)
keep <- pd$characteristics_ch1.1 %in% c("protocol: control", "protocol: unloading")
run_paired_limma_s3(
"GSE21496", exprs(g)[, keep], fd[["Gene Symbol"]],
subject = sub("-.*", "", as.character(pd$title[keep])),
group   = ifelse(pd$characteristics_ch1.1[keep] == "protocol: control", "Pre", "Post")
)
# 3) GSE104999: 21d bedrest Post vs Pre, paired by subject ID
g <- getGEO("GSE104999", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
pd <- pData(g); fd <- fData(g)
keep <- pd$characteristics_ch1.3 %in% c("time: Pre", "time: Post")
run_paired_limma_s3(
"GSE104999", exprs(g)[, keep], parse_hugene_symbol(fd[["gene_assignment"]]),
subject = trimws(sub("^subject:\\s*", "", as.character(pd$characteristics_ch1.2[keep]))),
group   = ifelse(pd$characteristics_ch1.3[keep] == "time: Pre", "Pre", "Post")
)
# 4) GSE24215: 9d bedrest basal Post vs Pre (exclude insulin, re-training, techrep)
g <- getGEO("GSE24215", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
pd <- pData(g); fd <- fData(g)
keep <- pd$source_name_ch1 %in% c("vastus lateralis muscle, pre inactivity, basal",
"vastus lateralis muscle, post inactivity, basal") &
!grepl("techrep", pd$title, ignore.case = TRUE)
run_paired_limma_s3(
"GSE24215", exprs(g)[, keep], fd[["GENE_SYMBOL"]],
subject = str_extract(as.character(pd$title[keep]), "rep[0-9]+"),
group   = ifelse(grepl("pre inactivity", pd$source_name_ch1[keep]), "Pre", "Post")
)
# 5) GSE14798: Control bed rest (Ct_) vastus lateralis Post vs Pre, average _1/_2 tech reps
g <- getGEO("GSE14798", GSEMatrix = TRUE, getGPL = TRUE, destdir = "./geo_cache", returnType = "ExpressionSet")[[1]]
pd <- pData(g); fd <- fData(g)
keep <- grepl("vastus lateralis", pd$source_name_ch1, ignore.case = TRUE) &
grepl(": Ct_", pd$title)
run_paired_limma_s3(
"GSE14798", exprs(g)[, keep], fd[["GENE_SYMBOL"]],
subject = sub(".*: Ct_([A-Z0-9]+)V.*", "\\1", as.character(pd$title[keep])),
group   = ifelse(grepl("^Pre BR", pd$source_name_ch1[keep]), "Pre", "Post"),
avg_techrep = TRUE
)
}
out <- capture.output(run_all_s3())
writeLines(out, "step1_S3_audit.txt")
cat(paste(out, collapse = "\n"), "\n")
