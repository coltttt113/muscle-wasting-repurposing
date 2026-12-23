# LD-summary statistic consistency diagnostics, using cached 05fB regions.
# Null-MLE regularization s, equivalent to susieR::estimate_s_rss for complete genotype LD.
suppressPackageStartupMessages(library(data.table))
project <- normalizePath(Sys.getenv("M5_PROJECT",getwd()),winslash="/")
root <- file.path(project,"module5_results_v3","05fB")
out <- Sys.getenv("M5_DIAG_OUT",file.path(project,"module5_results_v3","05fD_LD_diagnostics"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
base <- file.path(project,"LD_tools","EUR")
bim <- fread(paste0(base,".bim"),header=FALSE,colClasses=c("character","character","numeric","integer","character","character"))
n <- nrow(fread(paste0(base,".fam"),header=FALSE)); k <- ceiling(n/4)
stopifnot(file.size(paste0(base,".bed"))==3+k*nrow(bim))
con <- file(paste0(base,".bed"),"rb");stopifnot(identical(as.integer(readBin(con,"raw",3)),c(108L,27L,1L)))
# Low-rank implementation of the documented null-MLE RSS diagnostic.
get_eig <- function(X) {
 ev <- eigen(tcrossprod(X),symmetric=TRUE)
 ok <- ev$values>1e-8
 d <- ev$values[ok]; V <- sweep(crossprod(X,ev$vectors[,ok,drop=FALSE]),2,sqrt(d),"/")
 list(d=d,V=V)
}
get_s <- function(z,N,ev) {
 z <- z*sqrt((N-1)/(z^2+N-2))
 a <- as.numeric(crossprod(ev$V,z))
 null <- max(0,sum(z^2)-sum(a^2)); r <- length(z)-length(a)
 f <- function(s){v <- (1-s)*ev$d+s; .5*(sum(log(v)+a^2/v)+r*log(s)+null/s)}
 s <- optimize(f,interval=c(1e-9,1))$minimum
 # conditional standardized residuals under regularized null
 inv <- 1/((1-s)*ev$d+s)
 Pz <- z/s+as.numeric(ev$V%*%((inv-1/s)*a))
 Pdiag <- 1/s+as.numeric((ev$V^2)%*%(inv-1/s))
 zz <- Pz/sqrt(Pdiag)
 list(s=s,null_variance=if(r>0)null/r else NA_real_,z_cond=zz)
}
# test equivalence with original package
set.seed(42)
xx <- scale(matrix(rnorm(20*40),20,40))/sqrt(19)
zz <- rnorm(40)
x0 <- get_s(zz,500,get_eig(xx))$s
x1 <- susieR::estimate_s_rss(zz,crossprod(xx),500)
stopifnot(abs(x0-x1)<.001)
targets <- fread(file.path(project,"module5_results_v3","mr","target_grch37_boundaries.tsv"))
diagnose <- function(g){
  wd <- file.path(root,g); a <- as.data.table(readRDS(file.path(wd,"eqtl.rds"))); b <- as.data.table(readRDS(file.path(wd,"alm.rds")))
  m <- merge(a[!duplicated(rsid),.(rsid,bp,ea=toupper(ea),oa=toupper(nea),eaf_e=eaf,b_e=beta,se_e=se,n_e=n)],
             b[!duplicated(rsid),.(rsid,bp,ga=toupper(ea),go=toupper(nea),eaf_g=eaf,b_g=beta,se_g=se,n_g=n)],by=c("rsid","bp"))
  m <- m[ea %in% c("A","C","G","T")&oa %in% c("A","C","G","T")&!paste0(ea,oa)%in%c("AT","TA","CG","GC")]
  m[,flip_g:=ea==go&oa==ga];m <- m[flip_g|(ea==ga&oa==go)]
  m[flip_g==TRUE,`:=`(b_g=-b_g,eaf_g=1-eaf_g)]
  m <- m[is.finite(b_e)&is.finite(b_g)&is.finite(se_e)&is.finite(se_g)&se_e>0&se_g>0&b_e!=0]
  ix <- match(m$rsid,bim$V2); chr <- as.character(targets[Gene==g,Chr_37])
  keep <- !is.na(ix);m <- m[keep];ix <- ix[keep]
  stopifnot(all(m$bp==bim$V4[ix]),all(bim$V1[ix]==chr))
  m[,flip_ld:=ea==bim$V6[ix]&oa==bim$V5[ix]]
  ok <- m$flip_ld|(m$ea==bim$V5[ix]&m$oa==bim$V6[ix])
  m <- m[ok];ix <- ix[ok]
  geno <- matrix(NA_real_,n,nrow(m))
  for(j in seq_along(ix)){
    seek(con,3+(as.double(ix[j])-1)*k)
    bytes <- as.integer(readBin(con,"raw",k))
    code <- as.vector(rbind(bitwAnd(bytes,3L),bitwAnd(bitwShiftR(bytes,2L),3L),bitwAnd(bitwShiftR(bytes,4L),3L),bitwAnd(bitwShiftR(bytes,6L),3L)))[seq_len(n)]
    geno[,j] <- c(2,NA,1,0)[code+1L]
  }
  geno[,m$flip_ld] <- 2-geno[,m$flip_ld,drop=FALSE]
  missing <- mean(is.na(geno))
  # Only complete reference variants included, to retain an exact PSD correlation matrix.
  ok <- colSums(is.na(geno))==0&apply(geno,2,sd,na.rm=TRUE)>0
  m <- m[ok];geno <- geno[,ok,drop=FALSE]
  stopifnot(nrow(m)>=20)
  freq <- colMeans(geno)/2
  X <- scale(geno)/sqrt(n-1)
  ev <- get_eig(X)
  N1 <- round(median(m$n_e,na.rm=TRUE));N2 <- round(median(m$n_g,na.rm=TRUE))
  z1 <- m$b_e/m$se_e;z2 <- m$b_g/m$se_g
  d1 <- get_s(z1,N1,ev);d2 <- get_s(z2,N2,ev)
  tab <- data.table(Gene=g,SNP=m$rsid,GRCh37=m$bp,EA=m$ea,OA=m$oa,Ref_EAF=freq,eQTL_EAF=m$eaf_e,GWAS_EAF=m$eaf_g,Z_e=z1,Z_g=z2,Conditional_Z_e=d1$z_cond,Conditional_Z_g=d2$z_cond)
  fwrite(tab,file.path(out,paste0(g,"_LD_residuals.tsv")),sep="\t")
  data.table(Gene=g,SNPs=nrow(m),Reference_N=n,N_e=N1,N_g=N2,MissingFraction_pre=missing,s_eQTL=d1$s,s_GWAS=d2$s,null_var_e=d1$null_variance,null_var_g=d2$null_variance,FreqDiff_e_gt02=sum(abs(freq-m$eaf_e)>.2,na.rm=TRUE),FreqDiff_g_gt02=sum(abs(freq-m$eaf_g)>.2,na.rm=TRUE),AbsConditionalZ_e_gt5=sum(abs(d1$z_cond)>5),AbsConditionalZ_g_gt5=sum(abs(d2$z_cond)>5))
}
rows <- lapply(c("GSK3B","PPARG","PPARD","ESR1","HDAC2"),function(g){ans<-tryCatch(diagnose(g),error=function(e)data.table(Gene=g,Error=conditionMessage(e))); print(ans);ans})
close(con)
fwrite(rbindlist(rows,fill=TRUE),file.path(out,"LD_diagnostics_summary.tsv"),sep="\t")

