# From the repository root: Rscript reproduce/06_final_figures.R
# Uses frozen, audited result tables only. Does not update discovery or network analyses.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(pROC); library(scales)})
dir.create("reproduced/figures",recursive=TRUE,showWarnings=FALSE); dir.create("reproduced/evidence",recursive=TRUE,showWarnings=FALSE)
ip <- "data/plot_inputs"
theme_set(theme_bw(base_size=11)+theme(plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=10,color="#45515D"),panel.grid.minor=element_blank(),strip.background=element_rect(fill="#EFF2F5"),strip.text=element_text(face="bold"),legend.position="bottom"))
savefig <- function(p,n,w,h) {
  ggsave(sprintf("reproduced/figures/Figure%d.pdf",n),p,width=w,height=h,device=cairo_pdf,bg="white")
  ggsave(sprintf("reproduced/figures/Figure%d.png",n),p,width=w,height=h,dpi=300,bg="white")
}
sig <- function(l,d) readLines(file.path(ip,"signatures",sprintf("signature_%s_%s.txt",l,d)),warn=FALSE)
layers <- c("S1","S2","S3","S4")
layer_names <- c("S1: Chronic training / activity (18)","S2: Resistance subset (9)","S3: Disuse (6)","S4: Exercise-associated (11)")
meta <- setNames(lapply(layers,function(l) fread(file.path(ip,"signatures",paste0(l,"_meta_full_table.tsv")))),layers)
plot1 <- rbindlist(lapply(seq_along(layers),function(i) {
  l <- layers[i]; x <- copy(meta[[l]])[n_present>=c(10,6,4,7)[i]]
  x[, rra:=ifelse(mean_logFC>=0,RRA_up_score,RRA_dn_score)]
  x <- x[is.finite(rra)&rra>0]
  x[, tier:=fifelse(gene %in% sig(l,"up"),"Selected up",fifelse(gene %in% sig(l,"down"),"Selected down","Other"))]
  x[, .(gene,mean_logFC,score=pmin(-log10(rra),25),tier,layer=layer_names[i])]
}))
plot1[,layer:=factor(layer,levels=layer_names)]
pa <- ggplot(plot1,aes(mean_logFC,score,color=tier))+geom_point(data=plot1[tier=="Other"],alpha=.25,size=.6)+
  geom_point(data=plot1[tier!="Other"],size=1.1,alpha=.85)+geom_vline(xintercept=0,lty=2,color="grey50")+
  scale_color_manual(values=c("Other"="grey75","Selected up"="#BB383D","Selected down"="#2868A4"))+
  facet_wrap(~layer,scales="free",ncol=2)+labs(title="A. Directional rank-aggregated signatures",subtitle="Contrast counts in parentheses; S2 is nested within S1",x="Unweighted mean log2 fold change",y="-log10(direction-specific RRA score), capped at 25",color=NULL)
marks <- c("COL4A1","COL4A2","COL3A1","SPARC","PXDN","CKMT2","UQCRC1","UQCRFS1","HADHB","DECR1","LDHB","ECH1","MSTN","MYH1","SH3RF2","PRKAG3","GADD45A","FBXO32","CSRP3","NR4A3","PPARGC1A","PDK4","FOS","EGR1","HSPA1A")
hm <- rbindlist(lapply(layers,function(l) meta[[l]][gene%in%marks,.(gene,layer=l,mean_logFC)]))
hm[,gene:=factor(gene,levels=rev(marks))]; hm[,layer:=factor(layer,levels=layers)]
pb <- ggplot(hm,aes(layer,gene,fill=mean_logFC))+geom_tile(color="white")+geom_text(aes(label=sprintf("%.2f",mean_logFC)),size=2.7)+
  scale_fill_gradient2(low="#2868A4",mid="white",high="#BB383D",limits=c(-1.2,1.2),oob=squish,name="Mean log2 FC")+
  labs(title="B. Selected marker profiles",subtitle="Descriptive; heatmap colors capped at +/-1.2",x=NULL,y=NULL)+theme(panel.grid=element_blank())
savefig(pa+pb+plot_layout(widths=c(1.6,1)),1,13.2,8.5)

# Figure 2: panel selection, not a top-k procedure.
pool <- fread(file.path(ip,"Module2_full_ranked_pool.tsv")); cmap <- fread(file.path(ip,"CMap_S1_S2_S3_merged_fixed.tsv"))
stopifnot(nrow(pool)==307,sum(pool$selected_panel)==12,sum(pool$selected_panel & pool$score_only_top12)==5)
pair <- cmap[is.finite(S1_mean_z)&is.finite(S2_mean_z)]
rho <- cor(pair$S1_mean_z,pair$S2_mean_z,method="spearman")
pa <- ggplot(pool,aes(pool_rank,dual_score))+geom_line(color="grey65",linewidth=.45)+geom_point(aes(color=selected_panel),size=1.6)+
  geom_vline(xintercept=12.5,lty=2,color="grey55")+scale_color_manual(values=c("FALSE"="#9EA7AF","TRUE"="#B33B35"),labels=c("Not curated","Curated panel"))+
  labs(title="A. Full 307-compound retained ranking",subtitle="12 curated compounds; 5 overlap the score-only top 12",x="Rank in full retained pool",y="Dual connectivity score",color=NULL)
pb <- ggplot(pair,aes(S1_mean_z,S2_mean_z))+geom_point(size=.9,alpha=.35,color="#367692")+geom_hline(yintercept=0,lty=2,color="grey60")+geom_vline(xintercept=0,lty=2,color="grey60")+
  labs(title="B. S1-S2 connectivity concordance",subtitle=sprintf("Matched compounds: %s; Spearman rho = %.3f; S2 nested in S1",format(nrow(pair),big.mark=","),rho),x="S1 mean signed connectivity",y="S2 mean signed connectivity")
sel <- pool[selected_panel==TRUE][order(pool_rank)]
sel[,name:=sprintf("%s (#%d)",pert_name,pool_rank)]
sel[,name:=factor(name,levels=rev(name))]
z <- melt(sel,id.vars=c("name","pool_rank"),measure.vars=c("S1_mimic","S2_mimic","S3_rev","S1_mean_z","S2_mean_z","S3_mean_z"),variable.name="stat",value.name="value")
z[,stat:=factor(stat,levels=c("S1_mimic","S2_mimic","S3_rev","S1_mean_z","S2_mean_z","S3_mean_z"),labels=c("S1 max +","S2 max +","S3 min -","S1 mean","S2 mean","S3 mean"))]
pc <- ggplot(z,aes(stat,name,fill=value))+geom_tile(color="white")+geom_text(aes(label=sprintf("%.1f",value)),size=3.2)+
  scale_fill_gradient2(low="#2868A4",mid="white",high="#BB383D",name="Connectivity z")+labs(title="C. Curated exploratory panel (full-pool ranks)",subtitle="GW-501516 is a mechanistic reference; extrema and means are distinct",x=NULL,y=NULL)+theme(axis.text.x=element_text(angle=25,hjust=1),panel.grid=element_blank())
savefig(((pa/pb)|pc)+plot_layout(widths=c(1,1.18)),2,14.8,8.5)
fwrite(data.table(n_matched=nrow(pair),spearman=rho,retained_pool=nrow(pool),curated=sum(pool$selected_panel),score_top12_overlap=sum(pool$selected_panel&pool$score_only_top12)),"reproduced/evidence/figure2_counts.tsv",sep="\t")

# Figure 6: all three cohorts, fixed discovery signature, no external selection of heatmap genes.
ids <- c("GSE111016","GSE111006","GSE111010"); cohorts <- c("Singapore","Hertfordshire","Jamaica")
objs <- setNames(lapply(ids,function(i)readRDS(file.path(ip,"external",paste0(i,"_clean_v3.rds")))),ids)
o <- objs[[1]]
gu <- head(intersect(sig("S3","up"),rownames(o$expr)),12); gd <- head(intersect(sig("S3","down"),rownames(o$expr)),12)
gg <- c(gu,gd); ord <- order(o$grp,o$score_s3); mat <- t(scale(t(o$expr[gg,ord,drop=FALSE])))
mat[!is.finite(mat)] <- 0
h <- as.data.table(as.table(mat)); setnames(h,c("Gene","Sample","Z"))
h[,Gene:=factor(Gene,levels=rev(gg))]; h[,Sample:=factor(Sample,levels=colnames(mat))]
h[,Group:=o$grp[ord][match(Sample,colnames(mat))]]
pa <- ggplot(h,aes(Sample,Gene,fill=Z))+geom_tile()+facet_grid(~Group,scales="free_x",space="free_x")+
  scale_fill_gradient2(low="#2868A4",mid="white",high="#BB383D",limits=c(-2.2,2.2),oob=squish,name="Row z")+
  labs(title="A. Discovery-ranked S3 genes in Singapore",subtitle="12 up + 12 down, selected without external effect sizes",x=NULL,y=NULL)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),panel.grid=element_blank())
auc <- rbindlist(lapply(seq_along(ids),function(i) {
  o <- objs[[i]]; stopifnot(length(o$grp)==ncol(o$expr))
  chk <- fread(file.path(ip,"external",paste0(ids[i],"_paired_DeLong.tsv")))
  rbindlist(lapply(c("S3","Inverse S1"),function(n){
    r <- roc(o$grp,if(n=="S3")o$score_s3 else o$score_s1,levels=c("Control","Sarcopenia"),direction="<",quiet=TRUE)
    ci <- as.numeric(ci.auc(r))
    data.table(GSE=ids[i],Cohort=cohorts[i],Signature=n,n=length(o$grp),Cases=sum(o$grp=="Sarcopenia"),AUC=ci[2],Lower=ci[1],Upper=ci[3],Paired_DeLong_P=chk$P_paired)
  }))
}))
fwrite(auc,"reproduced/evidence/figure6_auc_all_cohorts.tsv",sep="\t")
auc[,Label:=factor(sprintf("%s (cases %d/%d)",Cohort,Cases,n),levels=rev(unique(sprintf("%s (cases %d/%d)",Cohort,Cases,n))))]
pb <- ggplot(auc,aes(AUC,Label,color=Signature))+geom_vline(xintercept=.5,lty=2,color="grey55")+
  geom_errorbar(aes(xmin=Lower,xmax=Upper),orientation="y",width=.15,position=position_dodge(width=.5))+
  geom_point(position=position_dodge(width=.5),size=2.4)+scale_x_continuous(limits=c(0,1))+
  scale_color_manual(values=c("S3"="#B33B35","Inverse S1"="#2868A4"))+labs(title="B. Discrimination across three cohorts",subtitle="Fixed ROC direction; 95% DeLong confidence intervals",x="AUC",y=NULL,color=NULL)
tt <- fread(file.path(ip,"external","GSE111016_targets15_v3.tsv"))
tt[,Gene:=factor(Gene,levels=rev(tt[order(P.Value),Gene]))]
pc <- ggplot(tt,aes(logFC,Gene,color=P.Value<.05))+geom_vline(xintercept=0,lty=2,color="grey55")+
  geom_point(size=2.5)+scale_color_manual(values=c("TRUE"="#B33B35","FALSE"="#526B81"),labels=c("P >= 0.05","Nominal P < 0.05"))+
  labs(title="C. Singapore target expression contrasts",subtitle=sprintf("%d/%d targets pass all-gene BH-FDR < 0.05",sum(tt$adj.P.Val<.05),nrow(tt)),x="limma log2 fold change (sarcopenia - control)",y=NULL,color=NULL)
savefig(pa+(pb/pc)+plot_layout(widths=c(1,1.2)),6,13.2,9.1)

# Figure 7: v3, full primary MR and all estimated regional posteriors.
mr <- fread(file.path(ip,"mr","mr_primary_and_sensitivity_v3.tsv"))
main <- mr[Spec=="Primary_100kb_5e8_r01"]
stopifnot(nrow(main)==36,uniqueN(main$Gene)==12,sum(main$BH_FDR_raw<.05)==1)
main[,Gene:=factor(Gene,levels=rev(sort(unique(Gene))))]
main[,Outcome_Name:=factor(Outcome_Name,levels=c("ALM","Grip_R","WalkPace"),labels=c("ALM","Grip strength","Walking pace"))]
main[,Significance:=fifelse(BH_FDR_raw<.05,"BH-FDR < 0.05",fifelse(MR_P_raw<.05,"Nominal P < 0.05","Other"))]
pa <- ggplot(main,aes(Drug_Beta,Gene,color=Significance))+geom_vline(xintercept=0,lty=2,color="grey50")+
  geom_errorbar(aes(xmin=Drug_Beta-1.96*MR_SE,xmax=Drug_Beta+1.96*MR_SE),orientation="y",width=.15)+geom_point(size=2)+
  facet_wrap(~Outcome_Name,scales="free_x",nrow=1)+scale_color_manual(values=c("BH-FDR < 0.05"="#B33B35","Nominal P < 0.05"="#DA9C35","Other"="#526B81"))+
  labs(title="A. Primary blood cis-MR: 12 targets, 36 tests",subtitle="Sign-translated genetic association, not a drug effect; magnitudes are not comparable across genes",x="Sign-translated beta (95% CI)",y=NULL,color=NULL)
g <- mr[Gene=="GSK3B"&Outcome_Name=="ALM"]
g[,label:=factor(Spec,levels=rev(c("Primary_100kb_5e8_r01","Sens_100kb_5e8_r001","Sens_500kb_5e8_r01","Exploratory_100kb_5e6_r01")),labels=rev(c("Primary: 100 kb; r2 < 0.1","Strict LD: 100 kb; r2 < 0.001","Wider: 500 kb; r2 < 0.1","Relaxed P: 100 kb; r2 < 0.1")))]
pb <- ggplot(g,aes(Drug_Beta,label))+geom_vline(xintercept=0,lty=2,color="grey50")+
  geom_errorbar(aes(xmin=Drug_Beta-1.96*MR_SE,xmax=Drug_Beta+1.96*MR_SE),orientation="y",width=.15,color="#2868A4")+geom_point(color="#2868A4",size=2.6)+
  labs(title="B. GSK3B-ALM across four specifications",subtitle=sprintf("Primary heterogeneity P = %.4f; strict-LD P = %.3f",g[Spec=="Primary_100kb_5e8_r01",Het_P],g[Spec=="Sens_100kb_5e8_r001",Het_P]),x="Sign-translated beta (95% CI)",y=NULL)
col <- fread(file.path(ip,"mr","mr_coloc_results_v3.tsv"));stopifnot(nrow(col)==10,all(col$PP.H4<.05))
col[,Label:=sprintf("%s / %s%s",Gene,Outcome_Name,ifelse(Primary_hit,""," *"))]
col[,Label:=factor(Label,levels=rev(Label))]
post <- melt(col,id.vars="Label",measure.vars=paste0("PP.H",0:4),variable.name="Hypothesis",value.name="Posterior")
pc <- ggplot(post,aes(Posterior,Label,fill=Hypothesis))+geom_col(width=.75,position=position_stack(reverse=TRUE))+
  scale_fill_manual(values=c("PP.H0"="#C6CBD1","PP.H1"="#7997B6","PP.H2"="#A6C6D2","PP.H3"="#E2B064","PP.H4"="#247D79"))+
  labs(title="C. Single-causal regional colocalization",subtitle="10 estimated pairs; all H4 < 0.05; * sensitivity/exploratory trigger only",x="Posterior probability",y=NULL,fill=NULL)
savefig(pa/(pb+pc+plot_layout(widths=c(1,1.1)))+plot_layout(heights=c(1.15,1)),7,14,10)
fwrite(mr,"reproduced/evidence/MR_blood_all_specifications.tsv",sep="\t")
fwrite(col,"reproduced/evidence/MR_coloc_all10.tsv",sep="\t")

# Figure 8: a descriptive evidence matrix; no summed score, no therapeutic ranking.
anno <- fread(file.path(ip,"module3","Module3_gate_audit_from_exports.tsv"))
seed <- fread(file.path(ip,"module3","Module3_five_seeds_recomputed.tsv"))
mt <- rbindlist(lapply(seq_len(nrow(anno)),function(i){
  d <- trimws(strsplit(anno$Drugs[i],";",fixed=TRUE)[[1]])
  data.table(Gene=anno$Gene[i],pert_key=tolower(sub(" \\(PosCtrl\\)$","",d)))
}))
mt[pert_key=="gw-501516 (posctrl)",pert_key:="gw-501516"]
sel <- pool[selected_panel==TRUE][order(pool_rank)]
musc <- fread(file.path(ip,"mr","GTEx_v8_Muscle_MR_v3.tsv"))
cs <- rbindlist(lapply(seq_len(nrow(sel)),function(i){
  k <- sel$pert_key[i]; genes <- mt[pert_key==k,Gene]; stopifnot(length(genes)>0)
  a <- anno[Gene%in%genes]
  tier <- if(any(grepl("PASS_High",a$Module4_Gate)))"High" else if(any(grepl("PASS_Moderate",a$Module4_Gate)))"Moderate" else "Low"
  ss <- seed[Gene%in%genes,.(peak=max(PeakPct)),by=.(Group,Seed)][,.(N=sum(peak>=5)),by=Group]
  p <- mr[Spec=="Primary_100kb_5e8_r01"&Gene%in%genes]
  m <- musc[Gene%in%genes]
  mrtext <- if(!nrow(p))"Not estimated" else if(any(p$BH_FDR_raw<.05))"FDR signal" else "No FDR signal"
  muscletext <- if(!nrow(m))"Not estimated" else if(any(m$BH_FDR_muscle<.05))"FDR signal" else "No FDR signal"
  note <- if(k=="gw-501516")"Mechanistic reference" else if(tier=="Low")"Low nuclear detectability" else if(k=="vorinostat")"HDAC2: exploratory caution" else if(k=="dantrolene")"Functional testing hypothesis" else if(k%in%c("kenpaullone","sb-216763"))"GSK3B: linkage unresolved" else "Exploratory hypothesis"
  data.table(Drug=sel$pert_name[i],Rank=sel$pool_rank[i],Targets=paste(genes,collapse=", "),Young_gate=tier,Young_seeds=ss[Group=="Young",N],Old_seeds=ss[Group=="Old",N],Blood_MR=mrtext,Muscle_MR=muscletext,Interpretation=note)
}))
fwrite(cs,"reproduced/evidence/figure8_candidate_matrix.tsv",sep="\t")
cs[,DrugLabel:=sprintf("%s (#%d)",Drug,Rank)]
cs[,DrugLabel:=factor(DrugLabel,levels=rev(DrugLabel))]
q <- rbindlist(list(cs[,.(DrugLabel,Domain="Young reference tier",Value=Young_gate)],cs[,.(DrugLabel,Domain="Young thinned seeds",Value=paste0(Young_seeds,"/5"))],cs[,.(DrugLabel,Domain="Aged thinned seeds",Value=paste0(Old_seeds,"/5"))],cs[,.(DrugLabel,Domain="Primary blood MR",Value=Blood_MR)],cs[,.(DrugLabel,Domain="Exploratory muscle MR",Value=Muscle_MR)]))
q[,Domain:=factor(Domain,levels=c("Young reference tier","Young thinned seeds","Aged thinned seeds","Primary blood MR","Exploratory muscle MR"))]
q[,fillclass:=fifelse(Value%in%c("High","5/5"),"High / 5 of 5",fifelse(Value%in%c("Low","0/5"),"Low / 0 of 5",fifelse(Value%in%c("Moderate","1/5","2/5","3/5","4/5"),"Intermediate",fifelse(Value=="FDR signal","Genetic association",fifelse(Value=="Not estimated","Not estimated","No FDR signal")))))]
pa <- ggplot(q,aes(Domain,DrugLabel,fill=fillclass))+geom_tile(color="white",linewidth=1)+geom_text(aes(label=Value),size=3.1)+
  scale_fill_manual(values=c("High / 5 of 5"="#AED7CF","Low / 0 of 5"="#F0D4BB","Intermediate"="#F1E9C9","Genetic association"="#B8D0EC","Not estimated"="#DDDDE1","No FDR signal"="#EEF0F3"))+
  labs(title="A. Evidence by curated compound",subtitle="Rank in the 307-compound pool; multiple targets aggregated by any evidence",x=NULL,y=NULL,fill=NULL)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=25,hjust=1))
pb <- ggplot(cs,aes(x=0,y=DrugLabel,label=Interpretation))+geom_text(hjust=0,size=3.2)+xlim(0,1)+labs(title="B. Interpretation",subtitle="No efficacy ranking",x=NULL,y=NULL)+theme_void()+theme(plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=10),plot.margin=margin(5,10,25,3))
savefig(pa+pb+plot_layout(widths=c(2.5,1.1)),8,15,7.3)
writeLines(capture.output(sessionInfo()),"reproduced/evidence/final_figures_sessionInfo.txt")
