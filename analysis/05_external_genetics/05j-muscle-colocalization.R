# Exploratory colocalization of GTEx v8 skeletal muscle eQTLs with ALM using nominal summary statistics.
# Run from original project root. Uses all reported nominal SNPs for each gene.
# Optional: set M5_MUSCLE_TSV to a locally downloaded Muscle_Skeletal.tsv.gz.
local({
suppressPackageStartupMessages({library(data.table);library(ieugwasr);library(coloc);library(httr);library(jsonlite)})
project <- normalizePath(Sys.getenv("M5_PROJECT",getwd()),winslash="/")
out <- Sys.getenv("M5_MUSCLE_OUT",file.path(project,"module5_results_v3","05fE_muscle_coloc"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source_url <- "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Muscle_Skeletal.tsv.gz"
genes <- c("GSK3B","IKBKB","HDAC1","HDAC2","RARG")
targets <- fread(file.path(project,"module5_results_v3","mr","target_grch37_boundaries.tsv"))[Gene %in% genes]
stopifnot(nrow(targets)==length(genes))
outcome_id <- "ebi-a-GCST90000025"; Ne <- 706L; Ng <- 450243L
writeLines(c(source_url,"GTEx V8 imported nominal eQTL, GRCh38; ALM OpenGWAS GRCh37",
"Match unique rsID + alleles; discard palindromic and ambiguous SNPs; no proxies.",
"GTEx gene bounds +/-1 Mb; GWAS GRCh37 gene bounds +/-1 Mb.",
"N GTEx=706; ALM=450243. sdY estimated using per-study MAF.",
"Primary p1=p2=1e-4 p12=1e-5; sensitivities 1e-6 and 1e-4. Exploratory candidate set."),file.path(out,"analysis_spec_retry.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"session_retry.txt"))
api <- function(fn){
 err <- NULL
 for(i in 1:3){
  a <- tryCatch(list(value=fn()),error=function(e){err<<-conditionMessage(e);NULL})
  if(!is.null(a)) return(a$value)
  Sys.sleep(i*2)
 }
 stop(err)
}
get_gene_bounds <- function(id){
 res <- api(function(){
   r <- httr::GET(paste0("https://rest.ensembl.org/lookup/id/",id,"?content-type=application/json"),timeout(40))
   stop_for_status(r)
   jsonlite::fromJSON(content(r,"text",encoding="UTF-8"))
 })
 stopifnot(identical(res$assembly_name,"GRCh38"),res$start>0,res$end>=res$start)
 res
}
canonical <- function(x){
 setnames(x,sub("^#","",names(x)))
 setnames(x,names(x),tolower(names(x)))
 if(!"molecular_trait_id"%in%names(x)&&"gene_id"%in%names(x)) x[,molecular_trait_id:=gene_id]
 stopifnot(all(c("molecular_trait_id","chromosome","position","ref","alt","rsid","beta","se","pvalue","maf")%in%names(x)))
 x
}
local_extract <- function(path,ids){
 con <- gzfile(path,"rt");on.exit(close(con))
 h <- readLines(con,n=1);stopifnot(length(h)==1)
 cols <- strsplit(sub("^#","",h),"\t")[[1]]
 # In imported ge files molecular_trait_id is the first field. Fail rather than scan incorrectly.
 stopifnot(tolower(cols[1])%in%c("molecular_trait_id","gene_id"))
 acc <- list();i <- 0L
 pat <- paste0("^(",paste(ids,collapse="|"),")([.][0-9]+)?\t")
 repeat{
  lines <- readLines(con,n=100000L)
  if(!length(lines)) break
  keep <- grep(pat,lines,value=TRUE)
  if(length(keep)){i<-i+1L;acc[[i]]<-fread(text=paste(keep,collapse="\n"),sep="\t",header=FALSE,col.names=cols,showProgress=FALSE)}
 }
 if(!length(acc)) stop("No requested gene rows in nominal file")
 canonical(rbindlist(acc,fill=TRUE))
}
# Tabix access retrieves a genomic region without the full tissue download.
get_remote <- function(t){
 stopifnot(requireNamespace("Rsamtools",quietly=TRUE))
 b <- get_gene_bounds(t$ENSG)
 stopifnot(as.character(b$seq_region_name)==as.character(t$Chr_37))
 f <- Rsamtools::TabixFile(source_url)
 head <- Rsamtools::headerTabix(f)
 chr <- as.character(b$seq_region_name)
 seqs <- head$seqnames
 if(!chr %in% seqs && paste0("chr",chr)%in%seqs) chr <- paste0("chr",chr)
 stopifnot(chr %in% seqs)
 h <- head$header
 h <- h[grepl("molecular_trait_id|gene_id",h,fixed=FALSE)]
 if(!length(h)){
   existing <- list.files(out,pattern="^muscle_nominal[.]tsv$",recursive=TRUE,full.names=TRUE)
   if(length(existing)){
     cols <- names(fread(existing[1],nrows=0))
   }else{
     con <- gzcon(url(source_url,open="rb",method="libcurl"))
     h <- tryCatch(readLines(con,n=1),finally=close(con))
     cols <- strsplit(sub("^#","",tail(h,1)),"\\t")[[1]]
   }
 }else cols <- strsplit(sub("^#","",tail(h,1)),"\\t")[[1]]
 stopifnot(length(cols)>8)
 param <- GenomicRanges::GRanges(chr,IRanges::IRanges(max(1,b$start-1e6),b$end+1e6))
 lines <- Rsamtools::scanTabix(f,param=param)[[1]]
 if(!length(lines)) stop("Empty remote tabix response (retryable)")
 if(length(strsplit(lines[1],"\t",fixed=TRUE)[[1]])!=length(cols)) stop("Remote header/field mismatch")
 rows <- fread(text=paste(lines,collapse="\n"),header=FALSE,sep="\t",col.names=cols,showProgress=FALSE)
 rows <- canonical(rows)
 rows[sub("[.].*$","",molecular_trait_id)==t$ENSG]
}
path <- Sys.getenv("M5_MUSCLE_TSV")
if(nzchar(path)){stopifnot(file.exists(path)); local_data <- local_extract(path,targets$ENSG)}else local_data <- NULL
get_eqtl <- function(t,wd){
 p <- file.path(wd,"muscle_nominal.tsv")
 if(file.exists(p)) return(canonical(fread(p)))
 x <- if(!is.null(local_data)) local_data[sub("[.].*$","",molecular_trait_id)==t$ENSG] else {
   ans <- NULL; why <- NULL
   for(k in 1:4){
     message("Remote ",t$Gene," attempt ",k,"/4")
     ans <- tryCatch({z<-get_remote(t);if(!nrow(z)) stop("No gene rows in remote response");z},error=function(e){why<<-conditionMessage(e);NULL})
     if(!is.null(ans)) break
     message(why); if(k<4) Sys.sleep(10*k)
   }
   if(is.null(ans)) stop("Remote nominal retrieval failed after retries: ",why)
   ans
 }
 if(!nrow(x)) stop("No reported nominal data for gene")
 if(!any(x$pvalue>.05,na.rm=TRUE)) stop("Cannot verify nonsignificant SNPs in source; no coloc")
 fwrite(x,p,sep="\t"); x
}
get_gwas <- function(t,wd){
 p <- file.path(wd,"alm_region.rds")
 if(file.exists(p)) return(readRDS(p))
 reg <- sprintf("%s:%d-%d",t$Chr_37,max(1,t$Start_37-1000000L),t$End_37+1000000L)
 z <- api(function()as.data.table(ieugwasr::associations(variants=reg,id=outcome_id,proxies=0)))
 stopifnot(nrow(z)>0,all(c("rsid","ea","nea","beta","se","eaf","p")%in%names(z)))
 saveRDS(z,p);z
}
align <- function(x,y){
 x <- unique(x[,.(SNP=as.character(rsid),EA=toupper(alt),OA=toupper(ref),bp38=position,b_e=as.numeric(beta),se_e=as.numeric(se),p_e=as.numeric(pvalue),maf_e=as.numeric(maf))])
 bpcol <- intersect(c("position","pos"),names(y))[1];stopifnot(!is.na(bpcol))
 y <- unique(y[,.(SNP=as.character(rsid),GA=toupper(ea),GO=toupper(nea),bp37=as.numeric(get(bpcol)),b_g=as.numeric(beta),se_g=as.numeric(se),p_g=as.numeric(p),eaf_g=as.numeric(eaf))])
 x <- x[grepl("^rs[0-9]+$",SNP)&EA%in%c("A","C","G","T")&OA%in%c("A","C","G","T")&EA!=OA&!(paste0(EA,OA)%in%c("AT","TA","CG","GC"))]
 # Distinct rsID matches must be one-to-one. Remove ambiguous multiallelic records.
 x <- x[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 y <- y[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 m <- merge(x,y,by="SNP")
 shared <- nrow(m)
 m[,flip:=EA==GO&OA==GA];m <- m[flip|(EA==GA&OA==GO)]
 m[flip==TRUE,b_g:=-b_g];m[,maf_g:=pmin(eaf_g,1-eaf_g)]
 m <- m[is.finite(b_e)&is.finite(b_g)&is.finite(se_e)&is.finite(se_g)&se_e>0&se_g>0&is.finite(maf_e)&maf_e>0&maf_e<=.5&is.finite(maf_g)&maf_g>0&maf_g<=.5]
 list(m=m,shared=shared)
}
run <- function(g){
 wd <- file.path(out,g);dir.create(wd,showWarnings=FALSE)
 t <- targets[Gene==g]
 x <- get_eqtl(t,wd);y <- get_gwas(t,wd)
 a <- align(x,y);m <- a$m
 fwrite(m,file.path(wd,"harmonized.tsv"),sep="\t")
 if(nrow(m)<100) stop("Fewer than 100 usable shared SNPs")
 if(!any(m$p_e>.05,na.rm=TRUE)||!any(m$p_g>.05,na.rm=TRUE)) stop("Missing nonsignificant overlaps")
 d1 <- list(snp=m$SNP,beta=m$b_e,varbeta=m$se_e^2,type="quant",MAF=m$maf_e,N=Ne)
 d2 <- list(snp=m$SNP,beta=m$b_g,varbeta=m$se_g^2,type="quant",MAF=m$maf_g,N=Ng)
 ans <- rbindlist(lapply(c(1e-6,1e-5,1e-4),function(pr){
   fit <- coloc::coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=pr)
   data.table(Gene=g,Status="Estimated",p12=pr,Primary=pr==1e-5,n_eqtl_all=nrow(x),n_GWAS=nrow(y),n_shared=a$shared,n_usable=nrow(m),
            PP_H0=fit$summary["PP.H0.abf"],PP_H1=fit$summary["PP.H1.abf"],PP_H2=fit$summary["PP.H2.abf"],PP_H3=fit$summary["PP.H3.abf"],PP_H4=fit$summary["PP.H4.abf"])
 }))
 ans
}
if(Sys.getenv("M5_CHECK_ONLY")!="1" && !nzchar(path) && !all(file.exists(file.path(out,genes,"muscle_nominal.tsv")))){
 if(!requireNamespace("Rsamtools",quietly=TRUE)){
  if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos="https://cloud.r-project.org")
  BiocManager::install("Rsamtools",ask=FALSE,update=FALSE)
 }

}
if(Sys.getenv("M5_CHECK_ONLY")=="1"){
 x <- data.table(rsid=paste0("rs",1:200),alt="A",ref="G",position=1:200,beta=rep(.01,200),se=.1,pvalue=.9,maf=.2)
 y <- data.table(rsid=x$rsid,ea="G",nea="A",position=1:200,beta=rep(.02,200),se=.1,p=.9,eaf=.8)
 stopifnot(nrow(align(x,y)$m)==200,all(align(x,y)$m$b_g==-.02))
 message("Mock harmonization passed")
}else{
 prior <- file.path(out,"muscle_coloc_summary.tsv")
 retry <- file.path(out,"muscle_coloc_summary_retry.tsv")
 old <- if(file.exists(retry)) fread(retry) else if(file.exists(prior)) fread(prior) else data.table()
 done <- if(nrow(old)) unique(old[Status=="Estimated",Gene]) else character()
 queue <- setdiff(genes,done)
 results <- if(nrow(old)) split(old,old$Gene) else list()
 message("Retaining completed genes: ",paste(done,collapse=", "))
 message("Retrying: ",paste(queue,collapse=", "))
 for(g in queue){
  message("Muscle coloc: ",g)
  results[[g]] <- tryCatch(run(g),error=function(e){message(conditionMessage(e));data.table(Gene=g,Status="ERROR",Detail=conditionMessage(e))})
  fwrite(rbindlist(results,fill=TRUE),retry,sep="\t")
  Sys.sleep(5)
 }
 if(length(results)) fwrite(rbindlist(results,fill=TRUE),retry,sep="\t")

 print(rbindlist(results,fill=TRUE))
 message("Inspect muscle_coloc_summary_retry.tsv; ERROR means not assessed.")
}
})



