# Regional fine-mapping of eQTLGen and appendicular lean mass (ALM). Run from the project root.
local({
suppressPackageStartupMessages({library(data.table);library(ieugwasr);library(coloc);library(susieR)})
MR_V3_DIR <- "module5_results_v3/mr"
OUT_DIR <- "module5_results_v3/05fB"
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
event_path <- file.path(OUT_DIR,"events.tsv")
audit_event <- function(key, stage, detail) {
  fwrite(data.table(Key=key,Stage=stage,Detail=as.character(detail)),event_path,sep="\t",append=file.exists(event_path))
}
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
OUTCOMES <- c(
  ALM      = "ebi-a-GCST90000025",
  Grip_R   = "ukb-b-10215",
  WalkPace = "ukb-b-4711"
)
OUT_N <- c(ALM = 450243, Grip_R = 461089, WalkPace = 459915)

target_path <- file.path(MR_V3_DIR, "target_grch37_boundaries.tsv")
if (!file.exists(target_path)) stop("Run 05c-blood-cis-mr.R first to generate target_grch37_boundaries.tsv.")
TARGETS_15 <- fread(target_path)
hits <- fread(file.path(MR_V3_DIR,"mr_primary_and_sensitivity_v3.tsv"))[Outcome_Name=="ALM"&is.finite(MR_P_raw)&MR_P_raw<.05]
queue <- unique(hits$Gene)
stopifnot(length(queue)>0,all(queue %in% TARGETS_15$Gene))
queue <- c(intersect("GSK3B",queue),setdiff(queue,"GSK3B"))
message("Queue: ",paste(queue,collapse=", "))
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"session.txt"))
ref <- "LD_tools"
dir.create(ref,showWarnings=FALSE)
options(timeout=max(7200,getOption("timeout")))
fetch <- function(url,dest) {
 if(!file.exists(dest)){
  errs <- character()
  for(u in url){
   message("Downloading ",basename(dest)," from ",u)
   tmp <- tempfile(tmpdir=dirname(dest))
   ok <- tryCatch({
     rc <- download.file(u,tmp,mode="wb",method="libcurl")
     stopifnot(rc==0,file.exists(tmp),file.size(tmp)>0)
     if(grepl("zenodo.org",u,fixed=TRUE)) stopifnot(tolower(unname(tools::md5sum(tmp)))=="75e2350c130f1fbeacf4b1bd840ce0f4")
     stopifnot(file.rename(tmp,dest))
     writeLines(u,paste0(dest,".source.txt"))
     TRUE
   },error=function(e){errs <<- c(errs,paste(u,conditionMessage(e))); FALSE})
   if(file.exists(tmp)) unlink(tmp)
   if(ok) return(dest)
   message("Download failed; trying next source if available.")
  }
  stop("Cannot download ",basename(dest),". Download manually to ",normalizePath(dirname(dest),winslash="/",mustWork=TRUE)," and rerun.\n",paste(errs,collapse="\n"))
 }
 dest
}
tool <- function(key,pattern,url){
 p <- Sys.getenv(key)
 if(nzchar(p)) {stopifnot(file.exists(p));return(normalizePath(p,winslash="/"))}
 locate <- function() list.files(ref,pattern,recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
 if(!length(locate())){
   z <- fetch(url,file.path(ref,basename(url)))
   files <- unzip(z,list=TRUE)$Name
   keep <- files[grepl(pattern,basename(files),ignore.case=TRUE)]
   stopifnot(length(keep)==1)
   unzip(z,files=keep,exdir=ref,junkpaths=TRUE)
 }
 stopifnot(length(locate())==1)
 normalizePath(locate(),winslash="/")
}
setup <- function(){
 base <- Sys.getenv("LD_BFILE",file.path(ref,"EUR"))
 trio <- paste0(base,c(".bed",".bim",".fam"))
 if(!all(file.exists(trio)) && !nzchar(Sys.getenv("LD_BFILE"))){
  z <- fetch(c("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz",
               "https://zenodo.org/records/21422694/files/1kg.v3.tgz?download=1"),file.path(ref,"1kg.v3.tgz"))
  message("Checking reference archive and extracting EUR only...")
  files <- untar(z,list=TRUE)
  keep <- files[basename(files) %in% basename(trio)]
  stopifnot(length(keep)==3,all(grepl("^([.]/)?([a-zA-Z0-9_-]+/)*EUR[.](bed|bim|fam)$",keep)))
  stopifnot(untar(z,files=keep,exdir=ref)==0)
  for(k in keep) if(!file.exists(file.path(ref,basename(k)))) stopifnot(file.copy(file.path(ref,k),ref))
 }
 stopifnot(all(file.exists(trio)),all(file.size(trio)>0))
 base <- sub("[.]bed$","",normalizePath(trio[1],winslash="/"))
 bin <- tool("PLINK_BIN","^plink[.]exe$","https://s3.amazonaws.com/plink1-assets/dev/plink_win64.zip")
 smr <- tryCatch(tool("SMR_BIN","^smr([-._0-9a-z]+)?[.]exe$","https://yanglab.westlake.edu.cn/software/smr/download/smr-1.3.1-win-x86_64.zip"),
   error=function(e){message("Official SMR unavailable: ",conditionMessage(e));""})
 writeLines(c(paste("BFILE",base),paste("PLINK",bin),paste("SMR",smr),
   if(file.exists(file.path(ref,"1kg.v3.tgz.source.txt"))) readLines(file.path(ref,"1kg.v3.tgz.source.txt")) else "Local reference; verify provenance"),
   file.path(OUT_DIR,"reference_source.txt"))
 list(base=base,bin=bin,smr=smr)
}
region <- function(id,reg,path){
 if(file.exists(path)) return(readRDS(path))
 if(!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("OpenGWAS token missing")
 x <- as.data.table(ieugwasr::associations(proxies=0,variants=reg,id=id))
 stopifnot(nrow(x)>0,all(c("rsid","ea","nea","beta","se","p","eaf") %in% names(x)))
 x[,bp:=as.numeric(get(intersect(c("position","pos"),names(x))[1]))]
 x <- x[grepl("^rs[0-9]+$",rsid)&is.finite(bp)]
 x <- x[!duplicated(rsid)&!duplicated(rsid,fromLast=TRUE)]
 stopifnot(nrow(x)>0)
 saveRDS(x,path)
 x
}
official <- function(m,t_row,wd){
 if(!nzchar(cfg$smr)) return("SMR_BIN missing")
 old <- setwd(wd);on.exit(setwd(old))
 x <- m[is.finite(eaf_e)&eaf_e>0&eaf_e<1&is.finite(eaf_g)&eaf_g>0&eaf_g<1&is.finite(p_eqtl)&is.finite(p_gwas)]
 if(!nrow(x)||min(x$p_eqtl)>=5e-8) return("No eligible strong eQTL with frequencies")
 fwrite(x[,.(Chr=t_row$Chr_37,SNP=rsid,Bp=bp,A1=ea_e,A2=nea_e,Freq=eaf_e,Beta=b_eqtl,se=se_eqtl,p=pmax(p_eqtl,1e-300))],"x.esd",sep="\t")
 fwrite(x[,.(SNP=rsid,A1=ea_e,A2=nea_e,freq=eaf_g,b=b_gwas,se=se_gwas,p=pmax(p_gwas,1e-300),N=ifelse(is.finite(n_g)&n_g>0,n_g,450243))],"y.ma",sep="\t")
 fwrite(data.table(Chr=t_row$Chr_37,ProbeID=t_row$ENSG,GeneticDistance=0,ProbeBp=floor((t_row$Start_37+t_row$End_37)/2),Gene=t_row$Gene,Orientation="NA",PathOfEsd=normalizePath("x.esd",winslash="/")),"x.flist",sep="\t")
 run <- function(args,log) if(system2(cfg$smr,args,stdout=log,stderr=log)!=0) stop("See ",log)
 run(c("--eqtl-flist","x.flist","--make-besd","--out","probe"),"convert.txt")
 run(c("--bfile",shQuote(cfg$base),"--gwas-summary","y.ma","--beqtl-summary","probe","--peqtl-smr","5e-8","--out","official"),"official.txt")
 if(!file.exists("official.smr")||!nrow(fread("official.smr"))) return("No official estimate")
 "See official.smr"
}

one <- function(g){
 wd <- file.path(OUT_DIR,g);dir.create(wd,showWarnings=FALSE)
     t_row <- TARGETS_15[Gene == g]
    eid   <- t_row$eqtl_id
    sgn   <- t_row$MoA_Sign
    reg   <- sprintf("%s:%d-%d", t_row$Chr_37, max(1L, t_row$Start_37 - 500000L), t_row$End_37 + 500000L)
    cat(sprintf("\n[SMR-HEIDI & SuSiE v3] Processing %s (%s)...\n", g, reg))
 eq_reg <- region(eid,reg,file.path(wd,"eqtl.rds"))
 gw_reg <- region(OUTCOMES[["ALM"]],reg,file.path(wd,"alm.rds"))
     m <- merge(
      eq_reg[!duplicated(rsid), .(rsid,bp, ea_e = ea, nea_e = nea, eaf_e = as.numeric(eaf),
                                  b_eqtl = as.numeric(beta), se_eqtl = as.numeric(se),
                                  p_eqtl = as.numeric(p), n_e = if ("n" %in% names(eq_reg)) as.numeric(n) else NA_real_)],
      gw_reg[!duplicated(rsid), .(rsid,bp, ea_g = ea, nea_g = nea, eaf_g = as.numeric(eaf),
                                  b_gwas = as.numeric(beta), se_gwas = as.numeric(se),
                                  p_gwas = as.numeric(p), n_g = if ("n" %in% names(gw_reg)) as.numeric(n) else NA_real_)],
      by = c("rsid","bp")
    )
    n_merged <- nrow(m)
    m <- harmonize_locus_alleles(m, drop_palindromic = TRUE)
    n_harm <- nrow(m)
    m <- m[is.finite(b_eqtl)&is.finite(b_gwas)&is.finite(se_eqtl)&is.finite(se_gwas)&se_eqtl>0&se_gwas>0&b_eqtl!=0]
    if(nrow(m)<20) stop("Too few harmonized SNPs")
 # Verify the reference uses the same positions and chromosome as queried.
 bim <- fread(paste0(cfg$base,".bim"),header=FALSE,select=c(1,2,4))
 setnames(bim,c("ref_chr","rsid","ref_bp"))
 bm <- bim[rsid %in% m$rsid]
 rm(bim)
 bm <- bm[!duplicated(rsid)&!duplicated(rsid,fromLast=TRUE)]
 matched <- merge(m,bm,by="rsid")
 if(any(as.character(matched$ref_chr)!=as.character(t_row$Chr_37)|matched$bp!=matched$ref_bp))
   stop("LD reference coordinates differ from GRCh37 query")
 if(nrow(matched)<20) stop("Fewer than 20 SNPs matched in reference")
 # Keep coordinate-verified SNPs for both procedures.
 m <- matched
 sm <- tryCatch(official(m,t_row,wd),error=function(e)paste("ERROR",conditionMessage(e)))
 writeLines(sm,file.path(wd,"SMR_status.txt"))
 cache <- file.path(wd,"susie_summary.rds")
 if(file.exists(cache)) return(cbind(readRDS(cache),SMR=sm))
 R_raw <- ieugwasr::ld_matrix_local(m$rsid,bfile=cfg$base,plink_bin=cfg$bin,with_alleles=TRUE)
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
     n_e_use <- if (any(is.finite(m_aln$n_e) & m_aln$n_e > 0)) round(median(m_aln$n_e[is.finite(m_aln$n_e) & m_aln$n_e > 0])) else 31684
    n_g_use <- if (any(is.finite(m_aln$n_g) & m_aln$n_g > 0)) round(median(m_aln$n_g[is.finite(m_aln$n_g) & m_aln$n_g > 0])) else OUT_N[["ALM"]]

    d_eqtl <- list(beta = m_aln$b_eqtl, varbeta = m_aln$se_eqtl^2, snp = m_aln$rsid,
                   type = "quant", N = n_e_use, sdY = 1, LD = R_aln)
    d_gwas <- list(beta = m_aln$b_gwas, varbeta = m_aln$se_gwas^2, snp = m_aln$rsid,
                   type = "quant", N = n_g_use, sdY = 1, LD = R_aln)
 fitted <- function(d){
  ans <- coloc::runsusie(d,L=10,repeat_until_convergence=FALSE,maxit=500)
  if(!isTRUE(ans$converged)) stop("SuSiE did not converge")
  ans
 }
 s1 <- fitted(d_eqtl);s2 <- fitted(d_gwas)
 cs1 <- length(s1$sets$cs);cs2 <- length(s2$sets$cs)
 h4 <- NA_real_;status <- "NO_CS_ONE_OR_BOTH"
 if(cs1>0 && cs2>0){
   z <- coloc::coloc.susie(s1,s2)$summary
   if(!length(z$PP.H4.abf)||!any(is.finite(z$PP.H4.abf))) stop("No finite pairwise H4")
   fwrite(z,file.path(wd,"signal_pairs.tsv"),sep="\t")
   h4 <- max(z$PP.H4.abf,na.rm=TRUE);status <- "PAIRS_ESTIMATED"
 }
 ans <- data.table(Gene=g,Region=reg,PrimaryHit=any(hits[Gene==g,Spec]=="Primary_100kb_5e8_r01"),Merged=n_merged,LD_SNP=nrow(m_aln),N_e=n_e_use,N_g=n_g_use,CS_e=cs1,CS_g=cs2,MaxH4=h4,Status=status)
 saveRDS(ans,cache);cbind(ans,SMR=sm)
}
if(Sys.getenv("M5_CHECK_ONLY")!="1"){
 cfg <- setup()
 rows <- list()
 for(g in queue){
  rows[[g]] <- tryCatch(one(g),error=function(e){
    audit_event(g,"error",conditionMessage(e))
    f <- file.path(OUT_DIR,g,"SMR_status.txt")
    data.table(Gene=g,Status="ERROR",Detail=conditionMessage(e),SMR=if(file.exists(f)) readLines(f,n=1) else "not run")
  })
  fwrite(rbindlist(rows,fill=TRUE),file.path(OUT_DIR,"audit.tsv"),sep="\t")
  gc()
 }
 print(rbindlist(rows,fill=TRUE))
 message("Inspect module5_results_v3/05fB/audit.tsv and each official.smr")
}
})

