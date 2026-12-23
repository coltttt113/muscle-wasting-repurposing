# Reproduce/check Module B from cached 20-target counts, add donor-aware sensitivity,
# and recompute paired bed-rest summaries from the original exported MuSiC proportions.
# Rscript 03f_module3_donor_pair_audit.R <ModuleB_dir> <module3_results_dir> <out_dir> [replayed_ModuleB_dir]
# Uses Matrix; no network, no input modification.
args <- commandArgs(TRUE)
if (!length(args)) args <- c('ModuleB_Audit_Outputs','module3_results','module3_audit')
stopifnot(length(args) %in% 3:4)
B <- args[1]; M <- args[2]; O <- args[3]; dir.create(O, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages(library(Matrix))
rd <- function(f) read.csv(f, check.names=FALSE, stringsAsFactors=FALSE)
tsv <- function(f) read.delim(f, check.names=FALSE, stringsAsFactors=FALSE)
save_t <- function(d,n) write.table(d,file.path(O,n),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
meta <- rd(file.path(B,'GSE167186_55380_nucleus_meta.csv'))
x <- readRDS(file.path(B,'GSE167186_55380_target20_counts.rds'))
stopifnot(nrow(meta)==55380L,nrow(x)==20L,identical(colnames(x),meta$Barcode),!anyDuplicated(meta$Barcode),
          length(unique(meta$Donor))==17L,all(x@x>=0),all(x@x==floor(x@x)),all(meta$Total_UMI>=300))
if(length(args)==4L){
  raw <- args[4]; xr <- readRDS(file.path(raw,'GSE167186_55380_target20_counts.rds')); mr <- rd(file.path(raw,'GSE167186_55380_nucleus_meta.csv'))
  stopifnot(identical(x,xr),identical(meta,mr))
  files <- list.files(B,pattern='^S10A.*\\.csv$')
  chk <- do.call(rbind,lapply(files,function(f) data.frame(File=f,Match=isTRUE(all.equal(rd(file.path(B,f)),rd(file.path(raw,f)),tolerance=1e-12)))))
  save_t(chk,'Module3_raw_replay_checks.tsv'); stopifnot(all(chk$Match))
}
genes <- rownames(x); lineages <- setdiff(unique(meta$Lineage),'Unassigned')
ds <- function(seed){set.seed(seed); z <- summary(x); y <- rbinom(nrow(z),size=as.integer(z$x),prob=pmin(1,400/meta$Total_UMI[z$j])); k <- y>0
  sparseMatrix(i=z$i[k],j=z$j[k],x=as.numeric(y[k]),dims=dim(x),dimnames=dimnames(x))}
x42 <- ds(42L)
peak <- function(mat,idx,min_n=10L){
  mm <- sapply(lineages,function(ct){j<-idx[meta$Lineage[idx]==ct]; if(length(j)<min_n) rep(NA_real_,length(genes)) else as.numeric(rowMeans(mat[,j,drop=FALSE]>0)*100)})
  top <- apply(mm,1,function(v) if(all(is.na(v))) NA_integer_ else which.max(v))
  n <- vapply(lineages,function(ct) sum(meta$Lineage[idx]==ct),integer(1))
  data.frame(Gene=genes,PeakPct=mm[cbind(seq_along(genes),top)],PeakLineage=lineages[top],PeakNuclei=n[top],OverallPct=as.numeric(rowMeans(mat[,idx,drop=FALSE]>0)*100),row.names=NULL)
}
seed_rows <- list()
for(s in c(42L,101L,202L,303L,404L)){
  mat <- ds(s)
  for(g in c('Young','Old')){a<-peak(mat,which(meta$Group==g));a$Group<-g;a$Seed<-s;seed_rows[[length(seed_rows)+1L]]<-a}
}
seed_df<-do.call(rbind,seed_rows)
old_seed <- rd(file.path(B,'S10A_ModuleB_5_AllSeeds_Long.csv'))
key <- function(d) paste(d$Gene,d$Group,d$Seed,sep='|')
i <- match(key(seed_df),key(old_seed));stopifnot(!anyNA(i),all(abs(seed_df$PeakPct-old_seed$PeakPct[i])<1e-10),all(abs(seed_df$OverallPct-old_seed$OverallPct[i])<1e-10))
# Lineage ordering ties may differ, but both peak percentages are identical.
save_t(seed_df,'Module3_five_seeds_recomputed.tsv')
donors <- unique(meta$Donor)
donor_summary <- do.call(rbind,lapply(donors,function(d){i<-which(meta$Donor==d);data.frame(Donor=d,Group=meta$Group[i[1]],Batch=meta$Batch[i[1]],Nuclei=length(i),MedianUMI=median(meta$Total_UMI[i]),t(as.matrix(table(factor(meta$Lineage[i],levels=c(lineages,'Unassigned'))))),check.names=FALSE)}))
donor_summary$AgeGroupNucleiFraction <- donor_summary$Nuclei / ave(donor_summary$Nuclei,donor_summary$Group,FUN=sum)
save_t(donor_summary,'Module3_donor_QC.tsv')
scenarios <- list(Young_all=which(meta$Group=='Young'),Old_all=which(meta$Group=='Old'),Old_exclude_HM23=which(meta$Group=='Old'&meta$Donor!='HM23'),Young_batch1=which(meta$Group=='Young'&meta$Batch=='Batch1'),Old_batch1=which(meta$Group=='Old'&meta$Batch=='Batch1'))
pooled<-list()
for(nm in names(scenarios)) for(depth in c('Raw','DS400')) for(min_n in c(10L,30L)){
  mat<-if(depth=='Raw')x else x42;i<-scenarios[[nm]];a<-peak(mat,i,min_n);a$Scenario<-nm;a$Depth<-depth;a$MinLineageNuclei<-min_n;a$NDonors<-length(unique(meta$Donor[i]));a$NNuclei<-length(i);pooled[[length(pooled)+1L]]<-a
}
save_t(do.call(rbind,pooled),'Module3_pooled_depth_batch_sensitivity.tsv')
per_donor<-list()
for(d in donors) for(depth in c('Raw','DS400')) for(min_n in c(5L,20L)){
  i<-which(meta$Donor==d);mat<-if(depth=='Raw') x else x42; a<-peak(mat,i,min_n);a$Donor<-d;a$Group<-meta$Group[i[1]];a$Batch<-meta$Batch[i[1]];a$Depth<-depth;a$MinLineageNuclei<-min_n;per_donor[[length(per_donor)+1L]]<-a
}
pd<-do.call(rbind,per_donor);save_t(pd,'Module3_per_donor_peak_sensitivity.tsv')
sum_pd <- do.call(rbind,lapply(split(pd,list(pd$Gene,pd$Group,pd$Depth,pd$MinLineageNuclei),drop=TRUE),function(a){v<-a$PeakPct[is.finite(a$PeakPct)];data.frame(Gene=a$Gene[1],Group=a$Group[1],Depth=a$Depth[1],MinLineageNuclei=a$MinLineageNuclei[1],NDonors=length(v),MedianPeak=if(length(v))median(v)else NA_real_,IQRPeak=if(length(v))IQR(v)else NA_real_,Nge5=sum(v>=5),Nge10=sum(v>=10),MedianOverall=median(a$OverallPct))}))
save_t(sum_pd,'Module3_donor_equalized_thresholds.tsv')
# Supplementary conservative same-lineage donor-level percentages: at least 20 nuclei per donor/lineage,
# at least 3 evaluable donors in a group for the group median. Not a new primary gate.
lin_rows <- list()
for(d in donors) for(ct in lineages){i<-which(meta$Donor==d & meta$Lineage==ct);if(length(i)<20L)next
  for(depth in c('Raw','DS400')){mat<-if(depth=='Raw') x else x42;a<-data.frame(Gene=genes,Donor=d,Group=meta$Group[i[1]],Batch=meta$Batch[i[1]],Lineage=ct,Depth=depth,Nuclei=length(i),Pct=as.numeric(rowMeans(mat[,i,drop=FALSE]>0)*100));lin_rows[[length(lin_rows)+1L]]<-a}}
lin <- do.call(rbind,lin_rows);save_t(lin,'Module3_donor_lineage_detection.tsv')
lsum <- do.call(rbind,lapply(split(lin,list(lin$Gene,lin$Group,lin$Lineage,lin$Depth),drop=TRUE),function(a){n<-nrow(a);data.frame(Gene=a$Gene[1],Group=a$Group[1],Lineage=a$Lineage[1],Depth=a$Depth[1],NDonors=n,MedianPct=if(n>=3L)median(a$Pct)else NA_real_,Nge5=sum(a$Pct>=5),Nge10=sum(a$Pct>=10))}))
save_t(lsum,'Module3_donor_lineage_summary.tsv')
# The original young-clustered reference is different from the marker-labelled 17-donor atlas.
gate<-tsv(file.path(M,'module3_drugability_filter.tsv'))
expected<-with(gate,ifelse(Max_CT_Pct>=10 & Bulk_Mean_CPM>=1,'PASS_High_Accessible',ifelse((Max_CT_Pct>=5|Overall_Pct>=2)&Bulk_Mean_CPM>=0.5,'PASS_Moderate_Restricted','EXCLUDE_Low_Absent')))
gate$Gate_from_rounded_exports<-expected;gate$Matches_original<-expected==gate$Module4_Gate;gate$Bulk_Paired_BH_from_reported_P<-p.adjust(gate$Bulk_Paired_P,'BH');save_t(gate,'Module3_gate_audit_from_exports.tsv')
# Independently verify explicit pairing, and reproduce patient-level paired comparisons.
p<-tsv(file.path(M,'module3_deconv_proportions.tsv')); md<-rd(file.path(B,'GSE113165_pairing_audit.csv'))
md$sample_id<-sub('_.*','',md$Title);md$subject<-sub('subject: ','',md$Char_1,fixed=TRUE);md$group<-ifelse(grepl('post',md$Char_2),'Disuse_Post','Baseline_Pre');md$age_grp<-sub('age: ','',md$Char_3,fixed=TRUE)
stopifnot(!anyDuplicated(md$sample_id),!anyDuplicated(p$sample_id),setequal(md$sample_id,p$sample_id))
md<-md[match(p$sample_id,md$sample_id),];stopifnot(all(md$subject==p$subject),all(md$group==p$group),all(md$age_grp==p$age_grp))
ct<-setdiff(names(p),c('sample_id','subject','group','age_grp'));stopifnot(length(ct)==7L,all(abs(rowSums(p[ct])-1)<0.001),all(as.matrix(p[ct])>=0))
pair<-table(p$subject,p$group);stopifnot(nrow(pair)==28L,all(pair==1L))
save_t(md[,c('GSM','sample_id','subject','group','age_grp','Char_4')],'Module3_GSE113165_verified_pairing.tsv')
sc<-list(All28=unique(p$subject),Exclude2007=setdiff(unique(p$subject),2007),Exclude2012=setdiff(unique(p$subject),2012),ExcludeBoth=setdiff(unique(p$subject),c(2007,2012)))
rr<-list()
for(nm in names(sc)){
  id<-sc[[nm]];pre<-p[p$group=='Baseline_Pre',];post<-p[p$group=='Disuse_Post',];pre<-pre[match(id,pre$subject),];post<-post[match(id,post$subject),];stopifnot(all(pre$subject==post$subject))
  a<-do.call(rbind,lapply(ct,function(z){delta<-post[[z]]-pre[[z]];data.frame(Scenario=nm,Cell_Type=z,NPairs=length(id),PreMean=mean(pre[[z]]),PostMean=mean(post[[z]]),MeanDiff=mean(delta),MedianDiff=median(delta),Paired_d=if(sd(delta)>0)mean(delta)/sd(delta)else NA_real_,P_value=suppressWarnings(wilcox.test(post[[z]],pre[[z]],paired=TRUE)$p.value))}));a$BH_FDR<-p.adjust(a$P_value,'BH');rr[[nm]]<-a
}
save_t(do.call(rbind,rr),'Module3_GSE113165_pair_sensitivity.tsv')
cat('PASS: donor counts/barcodes, historical seeds, and 28 complete sample pairs verified.\n')
print(table(meta$Group,meta$Batch));print(table(gate$Module4_Gate,gate$Matches_original));print(do.call(rbind,rr)[,c('Scenario','Cell_Type','MeanDiff','BH_FDR')],row.names=FALSE)
