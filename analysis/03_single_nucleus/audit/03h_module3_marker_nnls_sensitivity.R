# One exploratory, fixed-marker, donor-balanced RNA-mixture sensitivity analysis.
# Not a gold-standard assay of cell fractions; uses same reference and bulk data.
# Rscript 03h_module3_marker_nnls_sensitivity.R <project_root> <out_dir>
args<-commandArgs(TRUE);stopifnot(length(args)==2L); root<-args[1];out<-args[2]
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(org.Hs.eg.db);library(AnnotationDbi);library(nnls)})
export<-function(x,n)write.table(x,file.path(out,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
ref<-readRDS(file.path(root,'sc_ref','GSE167186','sc_ref_annotated.rds')); mat<-GetAssayData(ref,layer='counts')
mk<-list(Type_I_Myofiber=c('MYH7','TNNT1','TNNC1','MYL3','ATP2A2','MYH7B','TPM3'),Type_II_Myofiber=c('MYH2','MYH1','TNNT3','TNNC2','ATP2A1','ACTN3','MYLPF'),Satellite_Cells=c('PAX7','MYF5','VCAM1','NCAM1','CALCR','CDH15'),FAPs=c('PDGFRA','DCN','COL1A1','COL3A1','LUM','FBN1','ABCA8'),Endothelial=c('PECAM1','VWF','CDH5','KDR','CLDN5','EMCN','PTPRB'),Pericytes_SMCs=c('RGS5','MYH11','ACTA2','NOTCH3','PDGFRB','TAGLN'),Immune_Cells=c('PTPRC','CD163','MRC1','C1QA','CD74','MS4A6A','F13A1'))
ct<-names(mk);markers<-intersect(unique(unlist(mk)),rownames(mat))
md<-read.csv(file.path(root,'ModuleB_Audit_Outputs','GSE113165_pairing_audit.csv'));md$sample_id<-sub('_.*','',md$Title);md$subject<-sub('subject: ','',md$Char_1,fixed=TRUE);md$group<-ifelse(grepl('post',md$Char_2),'Disuse_Post','Baseline_Pre')
b<-read.delim(gzfile(file.path(root,'geo_cache','GSE113165','GSE113165_counts.txt.gz')),check.names=FALSE);stopifnot(setequal(md$sample_id,names(b)[-1]),!anyDuplicated(md$sample_id))
ens<-sub('\\..*$','',b[[1]]);sym<-mapIds(org.Hs.eg.db,keys=ens,column='SYMBOL',keytype='ENSEMBL',multiVals='first');valid<-!is.na(sym)&sym!='';bulk<-rowsum(as.matrix(b[valid,md$sample_id,drop=FALSE]),group=unname(sym[valid]),reorder=FALSE);bulk<-sweep(bulk,2,colSums(bulk)/1e6,'/');markers<-intersect(markers,rownames(bulk))
support<-list()
A<-sapply(ct,function(z){pr<-list();for(d in unique(ref$donor)){i<-which(ref$donor==d & ref$cell_type==z);support[[length(support)+1L]]<<-data.frame(Cell_Type=z,Donor=d,N_Nuclei=length(i),Used=length(i)>=20L);if(length(i)<20L)next;tot<-rowSums(mat[,i,drop=FALSE]);pr[[d]]<-as.numeric(tot[markers]/sum(tot)*1e6)};stopifnot(length(pr)>=2L);rowMeans(do.call(cbind,pr))});rownames(A)<-markers
support<-do.call(rbind,support);export(support,'Module3_marker_NNLS_reference_support.tsv')
# Equalize marker scale by the maximum reference CPM of each gene, fixed before fitting.
# Exclude unexpressed reference markers; retain the full fixed marker union otherwise.
scale<-apply(A,1,max);keep<-is.finite(scale)&scale>0;A<-A[keep,,drop=FALSE];scale<-scale[keep];Aw<-sweep(A,1,scale,'/');Yw<-sweep(bulk[rownames(A),,drop=FALSE],1,scale,'/');stopifnot(qr(Aw)$rank==length(ct))
export(data.frame(Gene=rownames(A),ReferenceMaxCPM=scale,A,check.names=FALSE),'Module3_marker_NNLS_signature.tsv')
fits<-lapply(seq_len(ncol(Yw)),function(i)nnls(Aw,Yw[,i]));coef<-t(vapply(fits,function(f)f$x,numeric(length(ct))));colnames(coef)<-ct;rownames(coef)<-colnames(Yw);stopifnot(all(rowSums(coef)>0));prop<-coef/rowSums(coef)
export(cbind(md[,c('sample_id','subject','group')],as.data.frame(prop)),'Module3_marker_NNLS_relative_RNA_estimates.tsv')
relerr<-vapply(seq_along(fits),function(i) sqrt(sum((Aw%*%fits[[i]]$x-Yw[,i])^2))/sqrt(sum(Yw[,i]^2)),numeric(1));export(data.frame(Sample=md$sample_id,RelativeResidual=relerr,DesignConditionNumber=kappa(Aw,exact=TRUE),Markers=nrow(Aw)),'Module3_marker_NNLS_fit_quality.tsv')
id<-unique(md$subject);pre<-match(paste(id,'Baseline_Pre'),paste(md$subject,md$group));post<-match(paste(id,'Disuse_Post'),paste(md$subject,md$group));stopifnot(!anyNA(pre),!anyNA(post))
mus<-read.delim(file.path(out,'Module3_MuSiC_exact_unrounded.tsv'));mus<-mus[match(md$sample_id,mus$sample_id),];stopifnot(identical(mus$sample_id,md$sample_id))
rho<-function(x,y)if(sd(x)>0&&sd(y)>0)suppressWarnings(cor(x,y,method='spearman'))else NA_real_
res<-do.call(rbind,lapply(ct,function(z){a<-prop[pre,z];b<-prop[post,z];d<-b-a;m<-mus[[z]][post]-mus[[z]][pre];data.frame(Cell_Type=z,N=length(id),PreMean=mean(a),PostMean=mean(b),MeanDiff=mean(d),P=if(all(d==0))NA_real_ else suppressWarnings(wilcox.test(b,a,paired=TRUE)$p.value),MuSiC_PairedDelta_Spearman=rho(d,m),MuSiC_MeanDiff=mean(m),SameDirection=sign(mean(d))==sign(mean(m)))}));res$BH_FDR<-p.adjust(res$P,'BH',n=length(ct));export(res,'Module3_marker_NNLS_paired_sensitivity.tsv');print(res);cat('Median relative residual:',median(relerr),'\n')
