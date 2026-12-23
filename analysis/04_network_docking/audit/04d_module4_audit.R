# Module 4 retrospective audit; no changes to primary input selection.
# Run from the extracted package: Rscript 04d_module4_audit.R
suppressPackageStartupMessages({library(data.table);library(igraph);library(readxl);library(ggplot2);library(ggrepel);library(patchwork)})
dir.create("results",showWarnings=FALSE)
read <- function(n) fread(file.path("inputs",n))
write <- function(x,n) fwrite(x,file.path("results",n),sep="\t",na="NA")
targets <- read("module4_target_list.tsv")
edges <- read("module4_ppi_edges.tsv")
old <- read("module4_ppi_node_stats.tsv")
genes <- targets$Gene
hd <- grep("^HDAC[0-9]+$",genes,value=TRUE)
stopifnot(length(genes)==15, length(hd)==6, all(edges$from_gene %in% genes), all(edges$to_gene %in% genes))
edges[, a:=pmin(from_gene,to_gene)]; edges[, b:=pmax(from_gene,to_gene)]
edges <- edges[a!=b,.(score=max(combined_score)),by=.(a,b)]
topology <- function(gs,threshold,scenario){
 e <- edges[score>=threshold & a %in% gs & b %in% gs]
 g <- graph_from_data_frame(e,directed=FALSE,vertices=gs)
 d <- degree(g); b <- betweenness(g,directed=FALSE,normalized=TRUE)
 m <- vapply(V(g)$name,function(v){sizes <- lengths(Filter(function(cl) v %in% names(cl),max_cliques(g,min=2)));sum(factorial(sizes-1))},numeric(1))
 # Reproduce historical rounding before percentile cutoff
 x <- data.table(scenario,threshold,Gene=V(g)$name,Degree=as.numeric(d),Betweenness=round(as.numeric(b),4),Closeness=round(suppressWarnings(closeness(g,normalized=TRUE)),4),MCC=as.numeric(m))
 x[,Hub_DegBtw:=Degree>=median(Degree) & Betweenness>=quantile(Betweenness,.75)]
 x[,Hub_MCC:=MCC>=quantile(MCC,.75) & MCC>0]
 x[, Hub_union:=Hub_DegBtw | Hub_MCC]
 x[, Hub_both:=Hub_DegBtw & Hub_MCC]
 x[, Hub_positive:=((Hub_DegBtw & Betweenness>0 & Degree>0) | Hub_MCC)]
 x[, HDAC:=Gene %in% hd]
 s <- data.table(scenario,threshold,nodes=vcount(g),edges=ecount(g),components=components(g)$no,isolates=sum(d==0),HDAC_incident_edges=sum(e$a %in% hd | e$b %in% hd),HDAC_within_edges=sum(e$a %in% hd & e$b %in% hd),hubs_union=paste(x[Hub_union==TRUE]$Gene,collapse=";"),hubs_both=paste(x[Hub_both==TRUE]$Gene,collapse=";"),hubs_positive=paste(x[Hub_positive==TRUE]$Gene,collapse=";"))
 list(nodes=x,summary=s)
}
runs <- lapply(c(400,700,900),function(t) list(topology(genes,t,"all15"),topology(setdiff(genes,hd),t,"without6HDAC")))
runs <- unlist(runs,recursive=FALSE)
nodes <- rbindlist(lapply(runs,"[[","nodes")); net <- rbindlist(lapply(runs,"[[","summary"))
re <- merge(nodes[scenario=="all15" & threshold==400],old,by="Gene",suffixes=c("_replay","_original"))
stopifnot(all(re$Degree_replay==re$Degree_original),all(re$Betweenness_replay==re$Betweenness_original),all(re$MCC_replay==re$MCC_original),all(re$Hub_union==re$Hub_Consensus))
write(nodes,"network_sensitivity_nodes.tsv");write(net,"network_sensitivity_summary.tsv")
print(net)
# Persisted enrichment tables: verify hypergeometric arithmetic, describe HDAC contribution.
enr <- rbindlist(lapply(c("KEGG","GO_BP","Reactome"), function(db) {x<-read(paste0("module4_",db,".tsv"));x[,Database:=db];x}),fill=TRUE)
hits <- strsplit(enr$geneID,"/",fixed=TRUE)
enr[,HDAC_count:=lengths(lapply(hits,intersect,y=hd))]
enr[,NonHDAC_count:=Count-HDAC_count]
enr[,recalculated_p:=phyper(Count-1,SetSize,UniverseSize-SetSize,DESize,lower.tail=FALSE)]
stopifnot(all(lengths(hits)==enr$Count),all(vapply(hits,function(h)all(h %in% genes),logical(1))),max(abs(enr$pvalue-enr$recalculated_p))<1e-8)
sig <- enr[p.adjust<0.05]
es <- sig[,.(significant=.N,query_n=unique(DESize),universe_n=unique(UniverseSize),any_HDAC=sum(HDAC_count>0),HDAC_only=sum(NonHDAC_count==0),HDAC_majority=sum(HDAC_count>Count/2)),by=Database]
print(es);write(es,"enrichment_saved_summary.tsv")
write(enr[,.(Database,ID,Description,GeneRatio,BgRatio,Count,geneID,HDAC_count,NonHDAC_count,pvalue,recalculated_p,p.adjust,qvalue)],"enrichment_family_contribution.tsv")
# Offline re-run for GO and Reactome with installed annotations. Full raw test results
# are obtained with cutoffs 1, then original BH and q filters applied.
suppressPackageStartupMessages({library(clusterProfiler);library(org.Hs.eg.db);library(ReactomePA)})
getenr <- function(gs,db,scenario) {
 ids <- unique(bitr(gs,fromType="SYMBOL",toType="ENTREZID",OrgDb=org.Hs.eg.db)$ENTREZID)
 o <- if(db=="GO_BP") enrichGO(ids,OrgDb=org.Hs.eg.db,ont="BP",pvalueCutoff=1,pAdjustMethod="BH",qvalueCutoff=1,readable=TRUE) else enrichPathway(ids,organism="human",pvalueCutoff=1,pAdjustMethod="BH",qvalueCutoff=1,readable=TRUE)
 x <- as.data.table(as.data.frame(o)); x[, `:=`(Database=db,scenario=scenario)]
 x
}
offline <- rbindlist(lapply(c("GO_BP","Reactome"),function(db)rbindlist(list(getenr(genes,db,"all15"),getenr(setdiff(genes,hd),db,"without6HDAC")),fill=TRUE)),fill=TRUE)
write(offline,"offline_GO_Reactome_all_terms.tsv")
os <- offline[,.(tested=.N,BH_significant=sum(p.adjust<.05,na.rm=TRUE),BH_and_q=sum(p.adjust<.05 & qvalue<=.2,na.rm=TRUE),query_n=paste(unique(GeneRatio |> sub(pattern="^[^/]+/",replacement="")),collapse=";"),universe_n=paste(unique(BgRatio |> sub(pattern="^[^/]+/",replacement="")),collapse=";")),by=.(Database,scenario)]
print(os);write(os,"offline_enrichment_summary.tsv")
compare <- rbindlist(lapply(c("GO_BP","Reactome"),function(db){ original <- sig[Database==db]; replay <- offline[Database==db & scenario=="all15" & p.adjust<.05 & qvalue<=.2]; smaller <- offline[Database==db & scenario=="without6HDAC" & p.adjust<.05 & qvalue<=.2]; common <- merge(original[,.(ID,p_original=p.adjust)],replay[,.(ID,p_replay=p.adjust)],by="ID");data.table(Database=db,original_n=nrow(original),replay_n=nrow(replay),shared_n=nrow(common),max_abs_FDR_diff=max(abs(common$p_original-common$p_replay)),shared_with_without6HDAC=length(intersect(original$ID,smaller$ID)))}));print(compare);write(compare,"offline_enrichment_comparison.tsv")
# Docking table audit, not a new docking run.
wb <- "inputs/Supplementary_Tables_S4_to_S7_Module4.xlsx"
z <- as.data.table(suppressMessages(read_excel(wb,sheet=4,col_names=FALSE)))

dock <- z[5:15,1:13]
setnames(dock,c("Drug","CID","Gene","PDB","Resolution_A","Vina_score","Heavy_atoms","LE","Native_ligand","Native_score","Delta","Reported_RMSD_A","Original_contact_labels"))
for(n in c("Resolution_A","Vina_score","Heavy_atoms","LE","Native_score","Delta","Reported_RMSD_A")) set(dock,j=n,value=as.numeric(dock[[n]]))
dock[,LE_recalculated:=-Vina_score/Heavy_atoms]; dock[,Delta_recalculated:=Vina_score-Native_score]
stopifnot(max(abs(dock$LE-dock$LE_recalculated))<1e-8,max(abs(dock$Delta-dock$Delta_recalculated))<1e-8)
dock[,Reported_RMSD_status:=ifelse(Reported_RMSD_A<2,"Below 2 A (reported)","At least 2 A (reported)")]
dock[,Interpretation:=fcase(Gene=="IKBKB","ATP-site comparator; not BMS allosteric mechanism",Gene %in% c("ESR1","HDAC2"),"Same compound as native ligand; no independent target confirmation",Reported_RMSD_A>=2,"Native pose recovery threshold not met; exploratory only",default="Reported pose recovery below threshold; exploratory only; raw pose unavailable")]
dock[,Raw_pose_verified:=FALSE]
red <- unique(dock[,.(Gene,PDB,Native_ligand,Reported_RMSD_A,Reported_RMSD_status)])
stopifnot(nrow(red)==9,sum(red$Reported_RMSD_A<2)==4)
write(dock,"docking_table_audit.tsv"); write(red,"redocking_9_structures.tsv")
print(red)
# Revised Figure 4: association not physical binding; objective top five by BH in each DB.
g <- graph_from_data_frame(edges[,.(a,b,score)],directed=FALSE,vertices=genes)
ordered <- c(sort(hd),sort(setdiff(genes,hd))); theta <- 2*pi*(match(V(g)$name,ordered)-1)/length(ordered)+pi/2; xy <- cbind(cos(theta),sin(theta))
coord <- merge(data.table(Gene=V(g)$name,x=xy[,1],y=xy[,2]),nodes[scenario=="all15" & threshold==400],by="Gene")
el <- merge(edges,coord[,.(a=Gene,x,y)],by="a");el <- merge(el,coord[,.(b=Gene,xend=x,yend=y)],by="b")
coord[,Family:=ifelse(HDAC,"HDAC family","Other targets")]
p1 <- ggplot()+geom_segment(data=el,aes(x=x,y=y,xend=xend,yend=yend,alpha=score),color="#718096",linewidth=.45)+geom_point(data=coord,aes(x=x,y=y,size=Degree,fill=Family,stroke=ifelse(Hub_union,1.2,.4)),shape=21,color="#23364D")+geom_text(data=coord,aes(x=1.17*x,y=1.22*y,label=Gene,hjust=ifelse(x>.25,0,ifelse(x<(-.25),1,.5))),size=3.3)+scale_fill_manual(values=c("HDAC family"="#C57239","Other targets"="#327D8D"))+scale_alpha_continuous(range=c(.18,.7),guide="none")+scale_size_continuous(range=c(3,8))+coord_equal(xlim=c(-1.67,1.67),ylim=c(-1.45,1.45))+theme_void(base_size=11)+theme(legend.position="bottom",legend.box="vertical",plot.title=element_text(face="bold"))+labs(title="A  STRING functional association network",subtitle="15 targets; 55 edges (score >= 400)\nThick borders: union of the two hub rules",fill=NULL)
sel <- sig[order(p.adjust,ID),head(.SD,5),by=Database]
sel[,Label:=paste0(Description," [",ID,"]")]; sel[,Label:=factor(Label,levels=rev(unique(Label)))]
p2 <- ggplot(sel,aes(x=-log10(p.adjust),y=Label,size=Count,color=HDAC_count/Count))+geom_point()+facet_grid(Database~.,scales="free_y",space="free_y")+scale_color_gradient(low="#327D8D",high="#C57239",limits=c(0,1),name="Fraction HDAC")+scale_size(range=c(2.7,7),name="Target count")+labs(title="B  Five lowest BH-FDR terms per database",subtitle="Database-specific annotation backgrounds",x="-log10(BH-FDR)",y=NULL)+theme_bw(base_size=10)+theme(plot.title=element_text(face="bold"),legend.position="bottom",axis.text.y=element_text(size=8),strip.text.y=element_text(angle=0))
p4 <- p1+p2+plot_layout(widths=c(1,1.65))
ggsave("results/Figure4_revised.pdf",p4,width=15,height=8,device=cairo_pdf);ggsave("results/Figure4_revised.png",p4,width=15,height=8,dpi=220)
# Revised Fig5: all 9 native checks, no unverified pose drawings, no score cutoff.
red[,Label:=paste0(Gene," (",PDB,")")];red[,Label:=factor(Label,levels=red[order(-Reported_RMSD_A)]$Label)]
p5a <- ggplot(red,aes(x=Reported_RMSD_A,y=Label,fill=Reported_RMSD_status))+geom_col(width=.65)+geom_vline(xintercept=2,linetype=2)+geom_text(aes(label=sprintf("%.2f",Reported_RMSD_A)),hjust=-.15,size=3.5)+scale_x_continuous(limits=c(0,9))+scale_fill_manual(values=c("Below 2 A (reported)"="#287A75","At least 2 A (reported)"="#B36D40"))+theme_bw(base_size=11)+theme(legend.position="bottom",plot.title=element_text(face="bold"))+labs(title="A  Native-ligand redocking",subtitle="4/9 reported RMSDs below 2 A; raw poses not verified",x="Reported RMSD (angstrom)",y=NULL,fill=NULL)
dock[,Pair:=paste0(Drug," / ",Gene)];dock[,Pair:=factor(Pair,levels=rev(dock[order(Vina_score)]$Pair))]
p5b <- ggplot(dock,aes(y=Pair,x=Vina_score,color=Reported_RMSD_status))+geom_segment(aes(x=Vina_score,xend=Native_score,yend=Pair),color="grey75",linewidth=.7)+geom_point(size=3)+geom_point(aes(x=Native_score),shape=23,fill="white",color="grey30",size=3)+scale_color_manual(values=c("Below 2 A (reported)"="#287A75","At least 2 A (reported)"="#B36D40"),guide="none")+theme_bw(base_size=11)+theme(plot.title=element_text(face="bold"))+labs(title="B  Historical Vina scores",subtitle="Circles: nominated compounds; open diamonds: native ligands\nSame-compound runs: ESR1/genistein and HDAC2/vorinostat",x="Reported Vina score (kcal/mol; not measured affinity)",y=NULL)
p5<-p5a+p5b+plot_layout(widths=c(1,1.3))+plot_annotation(caption="Historical table values only. BMS-345541 ATP-pocket calculation does not test its allosteric mechanism. No inferred chemical contacts shown.")
ggsave("results/Figure5_revised.pdf",p5,width=14,height=7,device=cairo_pdf);ggsave("results/Figure5_revised.png",p5,width=14,height=7,dpi=220)
capture.output(sessionInfo(),file="results/sessionInfo.txt")



