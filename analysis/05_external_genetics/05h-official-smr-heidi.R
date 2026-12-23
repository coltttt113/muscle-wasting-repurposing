# SMR/HEIDI with the official SMR 1.3.1 executable and cached regional inputs; no network queries.
# Run from original project directory, or set M5_PROJECT and M5_SMR_OUT.
suppressPackageStartupMessages(library(data.table))
project <- normalizePath(Sys.getenv("M5_PROJECT",getwd()),winslash="/")
indir <- file.path(project,"module5_results_v3","05fB")
ref <- file.path(project,"LD_tools","EUR")
zip <- file.path(project,"LD_tools","smr-1.3.1-win-x86_64.zip")
out <- Sys.getenv("M5_SMR_OUT",file.path(project,"module5_results_v3","05fB_official_smr"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(out,winslash="/")
toolsdir <- file.path(out,"smr_runtime")
dir.create(toolsdir,showWarnings=FALSE)
items <- unzip(zip,list=TRUE)$Name
items <- items[grepl("^smr-1[.]3[.]1-win-x86_64/[^/]+[.](exe|dll)$",items)]
stopifnot(length(items)==4L)
unzip(zip,files=items,exdir=toolsdir,junkpaths=TRUE)
exe <- normalizePath(file.path(toolsdir,"smr-1.3.1-win.exe"),winslash="/")
q <- function(x) shQuote(x)
base <- ref
bim <- fread(paste0(base,".bim"),header=FALSE,colClasses=c("character","character","numeric","integer","character","character"))
fam <- fread(paste0(base,".fam"),header=FALSE)
k <- ceiling(nrow(fam)/4)
stopifnot(file.size(paste0(base,".bed"))==3+k*nrow(bim))
con <- file(paste0(base,".bed"),"rb")
magic <- readBin(con,"raw",3);stopifnot(identical(as.integer(magic),c(108L,27L,1L)))
subset_bed <- function(idx,wd){
 idx <- sort(idx)
 outcon <- file(file.path(wd,"region.bed"),"wb")
 on.exit(close(outcon))
 writeBin(magic,outcon)
 for(i in idx){
   seek(con,3+(as.double(i)-1)*k)
   buf <- readBin(con,"raw",k);stopifnot(length(buf)==k)
   writeBin(buf,outcon)
 }
 fwrite(bim[idx],file.path(wd,"region.bim"),sep="\t",col.names=FALSE)
 stopifnot(file.copy(paste0(base,".fam"),file.path(wd,"region.fam"),overwrite=TRUE))
}
run <- function(g){
 wd <- file.path(out,g);dir.create(wd,showWarnings=FALSE)
 old <- setwd(wd);on.exit(setwd(old))
 src <- file.path(indir,g)
 if(!file.exists(file.path(src,"x.esd"))) return(data.table(Gene=g,Status="No eligible strong eQTL input"))
 e <- fread(file.path(src,"x.esd"))
 idx <- match(e$SNP,bim$V2)
 stopifnot(!anyDuplicated(e$SNP),!anyNA(idx),all(bim$V4[idx]==e$Bp),all(bim$V1[idx]==as.character(e$Chr)))
 subset_bed(idx,wd)
 for(nm in c("x.esd","y.ma")) stopifnot(file.copy(file.path(src,nm),nm,overwrite=TRUE))
 fl <- fread(file.path(src,"x.flist"))
 fl[,PathOfEsd:="x.esd"];fwrite(fl,"x.flist",sep="\t",na="NA",quote=FALSE)
 cmd <- function(args,log){
   rc <- system2(exe,args,stdout=log,stderr=log)
   if(rc!=0) stop("SMR exit ",rc,"; inspect ",log)
 }
 cmd(c("--eqtl-flist","x.flist","--make-besd","--out","probe","--thread-num","2"),"convert.txt")
 stopifnot(all(file.exists(paste0("probe",c(".epi",".esi",".besd")))))
 cmd(c("--bfile","region","--gwas-summary","y.ma","--beqtl-summary","probe","--peqtl-smr","5e-8","--out","official","--thread-num","2"),"official_log.txt")
 if(!file.exists("official.smr")||!nrow(fread("official.smr"))) return(data.table(Gene=g,Status="No estimate"))
 ans <- fread("official.smr");ans[,Status:="Estimated"];ans
}
rows <- lapply(c("GSK3B","PPARG","PPARD","ESR1","HDAC2"),function(g)tryCatch(run(g),error=function(e)data.table(Gene=g,Status="ERROR",Detail=conditionMessage(e))))
close(con)
d <- rbindlist(rows,fill=TRUE)
for(nm in c("p_SMR","p_HEIDI","nsnp_HEIDI")) if(!nm %in% names(d)) d[,(nm):=NA_real_]
d[,FDR_SMR:=p.adjust(p_SMR,"BH")]
fwrite(d,file.path(out,"official_smr_summary.tsv"),sep="\t")
print(d[,.(Gene,Status,p_SMR,FDR_SMR,p_HEIDI,nsnp_HEIDI)])



