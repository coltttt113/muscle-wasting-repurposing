# Audit existing Module 3 S10 workbook against recomputed raw/DS400 values,
# recompute pseudobulk donor-level Welch tests from verified target counts + all-gene UMI totals,
# and recalculate reported bulk functional P-value multiplicity (not original clinical data).
# Rscript 03i_module3_s10_statistical_audit.R <ModuleB_dir> <S10.xlsx> <out_dir>
args<-commandArgs(TRUE);stopifnot(length(args)==3L);B<-args[1];f<-args[2];out<-args[3]
suppressPackageStartupMessages({library(readxl);library(Matrix)})
export<-function(x,n)write.table(x,file.path(out,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
read_s<-function(n)as.data.frame(read_excel(f,sheet=n,skip=3),stringsAsFactors=FALSE)
meta<-read.csv(file.path(B,'GSE167186_55380_nucleus_meta.csv'));x<-readRDS(file.path(B,'GSE167186_55380_target20_counts.rds'));stopifnot(identical(meta$Barcode,colnames(x)))
g<-rownames(x);a<-read_s('S10A_20Target_3Set_Audit');a<-a[a$Gene%in%g,];stopifnot(nrow(a)==20,!anyDuplicated(a$Gene))
s42<-read.csv(file.path(B,'S10A_Seed42_Unified.csv'));ii<-match(a$Gene,s42$Gene);stopifnot(!anyNA(ii))
ck<-data.frame(Gene=rep(a$Gene,2),Group=rep(c('Young','Old'),each=20),S10A_Reported=c(as.numeric(a$DS400_Yng_MaxPct),as.numeric(a$DS400_Old_MaxPct)),Recomputed=c(s42$DS400_Yng_MaxPct[ii],s42$DS400_Old_MaxPct[ii]));ck$Match<-abs(ck$S10A_Reported-ck$Recomputed)<0.00501;export(ck,'Module3_S10A_Seed42_workbook_check.tsv')
sg<-read_s('S10G_5Seed_All200Rows');sg<-sg[sg$Gene%in%g,];old<-read.csv(file.path(B,'S10A_ModuleB_5_AllSeeds_Long.csv'));key<-function(d)paste(d$Gene,d$Group,d$Seed,sep='|');j<-match(key(sg),key(old));stopifnot(nrow(sg)==200,!anyNA(j));ckg<-data.frame(Gene=sg$Gene,Group=sg$Group,Seed=sg$Seed,Reported=as.numeric(sg$PeakPct),Recomputed=old$PeakPct[j]);ckg$Match<-abs(ckg$Reported-ckg$Recomputed)<0.000501;export(ckg,'Module3_S10G_workbook_check.tsv')
# Donor-level pseudobulk log2(CPM+1), min 20 nuclei per donor/compartment; 20-gene BH family per compartment.
comps<-list(All_Myonuclei=meta$Lineage%in%c('Type_I_Myofiber','Type_II_Myofiber'),Type_I_Myofiber=meta$Lineage=='Type_I_Myofiber',Type_II_Myofiber=meta$Lineage=='Type_II_Myofiber',FAPs=meta$Lineage=='FAPs',All_Nuclei=rep(TRUE,nrow(meta)))
dd<-list()
for(z in names(comps)) for(d in unique(meta$Donor)){i<-which(meta$Donor==d&comps[[z]]);if(length(i)<20L)next;v<-as.numeric(rowSums(x[,i,drop=FALSE]));tot<-sum(meta$Total_UMI[i]);dd[[length(dd)+1L]]<-data.frame(Compartment=z,Donor=d,Group=meta$Group[i[1]],Batch=meta$Batch[i[1]],Gene=g,N_Nuclei=length(i),TargetUMI=v,TotalUMI=tot,Log2CPM=log2(v/tot*1e6+1))}
dd<-do.call(rbind,dd);export(dd,'Module3_pseudobulk_donor_expression.tsv')
res<-list()
for(z in names(comps)) for(s in c('AllDonors','Batch1Only')){
  d<-dd[dd$Compartment==z&(s=='AllDonors'|dd$Batch=='Batch1'),];if(length(unique(d$Donor[d$Group=='Old']))<3L||length(unique(d$Donor[d$Group=='Young']))<3L)next
  q<-do.call(rbind,lapply(g,function(k){v1<-d$Log2CPM[d$Gene==k&d$Group=='Old'];v2<-d$Log2CPM[d$Gene==k&d$Group=='Young'];t<-tryCatch(t.test(v1,v2),error=function(e)NULL);data.frame(Compartment=z,Scenario=s,Gene=k,N_Old=length(v1),N_Young=length(v2),LFC=mean(v1)-mean(v2),CI_lo=if(is.null(t))NA_real_ else t$conf.int[1],CI_hi=if(is.null(t))NA_real_ else t$conf.int[2],Welch_P=if(is.null(t))NA_real_ else t$p.value)}));q$BH_FDR<-p.adjust(q$Welch_P,'BH',n=length(g));res[[length(res)+1L]]<-q
}
rr<-do.call(rbind,res);export(rr,'Module3_pseudobulk_donor_tests.tsv')
comp<-do.call(rbind,lapply(c('All_Myonuclei','Type_II_Myofiber'),function(z){r<-rr[rr$Compartment==z&rr$Scenario=='AllDonors',];i<-match(a$Gene,r$Gene);stopifnot(!anyNA(i));data.frame(Gene=a$Gene,Compartment=z,ReportedLFC=as.numeric(if(z=='All_Myonuclei')a$log2FC_Old_vs_Young else a$TypeII_log2FC_Old_vs_Young),RecomputedLFC=r$LFC[i],ReportedP=as.numeric(if(z=='All_Myonuclei')a$Welch_P else a$TypeII_Welch_P),RecomputedP=r$Welch_P[i],RecomputedBH=r$BH_FDR[i])}));export(comp,'Module3_S10A_pseudobulk_check.tsv')
# Recompute BH from the reported P values only, because individual functional measurements are not in this workbook.
b<-read_s('S10B_GSE167186_Bulk_Older');b<-b[b$Gene%in%g,];stopifnot(nrow(b)==20L,!anyDuplicated(b$Gene));ep<-c('Grip','LegPress','SPPB','TUG','Biodex','Walk6m')
pp<-do.call(rbind,lapply(ep,function(k)data.frame(Gene=b$Gene,Endpoint=k,Rho=as.numeric(b[[paste0(k,'_Older_rho')]]),ReportedP=as.numeric(b[[paste0(k,'_Older_P')]]))));stopifnot(nrow(pp)==120L,all(is.finite(pp$ReportedP)));pp$BH_120<-p.adjust(pp$ReportedP,'BH');pp$WithinGene_BH6<-ave(pp$ReportedP,pp$Gene,FUN=function(p)p.adjust(p,'BH'));export(pp,'Module3_S10B_120_reported_p_FDR_audit.tsv')
de<-do.call(rbind,lapply(c('SarcYng_P','SarcOld_P','OldHYng_Welch_P'),function(k){p<-as.numeric(b[[k]]);data.frame(Gene=b$Gene,Contrast=k,ReportedP=p,BH_20=p.adjust(p,'BH'))}));export(de,'Module3_S10B_reported_DE_FDR_audit.tsv')
cat('Workbook S10A seed42 matches:',sum(ck$Match),'/',nrow(ck),'\n');cat('Workbook S10G matches:',sum(ckg$Match),'/',nrow(ckg),'\n');cat('Pseudobulk all-donor max abs LFC difference:',max(abs(comp$ReportedLFC-comp$RecomputedLFC),na.rm=TRUE),'\n');cat('S10B minimum global FDR:',min(pp$BH_120),'\n');print(pp[pp$Gene=='HDAC4',]);print(aggregate(BH_FDR~Compartment+Scenario,rr,min))
