# Figure S13: Tm-induced UPR, based on 0521 Figure 5_tun.R.
# Use original (uncorrected) log2 fold changes. Panel F uses Tm, not Th.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readxl)
  library(ggplot2); library(ggrepel); library(patchwork); library(pheatmap)
  library(openxlsx); library(AnnotationDbi); library(org.Hs.eg.db); library(clusterProfiler)
})
# Input paths: set these if running outside the original R project.
wt_file <- "df3_cv.csv"
ko_file <- "df4_cv.csv"
cc_dir <- "CC"
audit_dir <- "Figure4 audit"
audit_zip <- "Figure4 audit.zip"
output_dir <- "Figure S13 outputs"
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
read_input <- function(path, object_name) {
  if (file.exists(path)) return(read.csv(path, check.names = FALSE))
  if (exists(object_name, envir = .GlobalEnv, inherits = FALSE)) {
    message("Using existing ", object_name, " object.")
    return(get(object_name, envir = .GlobalEnv))
  }
  alt <- file.path(audit_dir, paste0(object_name, "_with_correct_light.csv"))
  if (file.exists(alt)) return(read.csv(alt, check.names = FALSE))
  if (file.exists(audit_zip)) {
    members <- unzip(audit_zip, list = TRUE)$Name
    member <- members[basename(members) == basename(alt)]
    if (length(member) == 1L) {
      dest <- tempfile("figure4_audit_"); dir.create(dest)
      on.exit(unlink(dest, recursive = TRUE), add = TRUE)
      extracted <- unzip(audit_zip, files = member, exdir = dest)
      return(read.csv(extracted[1], check.names = FALSE))
    }
  }
  stop("Missing input: ", path, ". Supply the original CSV or Figure4 audit.zip.")
}
df3_cv <- read_input(wt_file, "df3_cv")
df4_cv <- read_input(ko_file, "df4_cv")
cc_levels <- c("Chromatin", "Cytoplasm", "Cytosol", "Peroxisome", "Proteasome",
               "Lysosome", "Nucleus", "PM", "Golgi", "ER", "Mito", "Cytoribosome")
cc_files <- list.files(cc_dir, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
cc_files <- cc_files[!grepl("^~\\$", basename(cc_files))]
cc_keys <- tolower(tools::file_path_sans_ext(basename(cc_files)))
if (length(cc_keys) != 12L || !setequal(cc_keys, tolower(cc_levels))) {
  stop("Expected the 12 original UniProt compartment .xlsx files in cc_dir. Found: ",
       paste(basename(cc_files), collapse = ", "))
}
cc_entries <- setNames(lapply(cc_files, function(f) {
  dat <- readxl::read_excel(f)
  if (!"Entry" %in% names(dat)) stop("Missing Entry column in ", f)
  unique(as.character(dat$Entry[!is.na(dat$Entry)]))
}), cc_keys)

required <- c("PG.ProteinAccessions", "PG.Genes", paste0(c("light","heavy","total","HL"),"_tun_vs_con"), "total_tun_vs_con_p", "light_thg_vs_con", "heavy_thg_vs_con")
stopifnot(all(required %in% names(df3_cv)), all(required %in% names(df4_cv)))
stopifnot(!anyDuplicated(df3_cv$PG.ProteinAccessions), !anyDuplicated(df4_cv$PG.ProteinAccessions))
metrics <- c(Light="light_tun_vs_con", Heavy="heavy_tun_vs_con", `H+L`="total_tun_vs_con", `H/L`="HL_tun_vs_con")
finite <- function(x) x[is.finite(x)]
med <- function(x) if(length(finite(x))) median(finite(x)) else NA_real_
sem <- function(x) if(length(finite(x))>1L) sd(finite(x))/sqrt(length(finite(x))) else NA_real_
star <- function(p) case_when(is.na(p)~"ns",p<=.001~"***",p<=.01~"**",p<=.05~"*",TRUE~"ns")
paired_p <- function(x,y) tryCatch(t.test(x,y,paired=TRUE,alternative="greater")$p.value,error=function(e) NA_real_)
write_csv <- function(x,nm) write.csv(x,file.path(output_dir,nm),row.names=FALSE,na="")
base_theme <- theme_minimal(base_size=10)+theme(panel.grid=element_blank(),panel.border=element_rect(color="black",fill=NA),axis.line=element_line(color="black"),plot.title=element_text(hjust=.5,face="bold"),legend.position="top")
make_cc <- function(df,g) map_dfr(cc_levels,function(cc) df %>% filter(PG.ProteinAccessions %in% cc_entries[[tolower(cc)]]) %>% transmute(Genotype=g,Compartment=cc,PG.ProteinAccessions,PG.Genes,Light=light_tun_vs_con,Heavy=heavy_tun_vs_con,Total=total_tun_vs_con,HL=HL_tun_vs_con))
cc_values <- bind_rows(make_cc(df3_cv,"WT"),make_cc(df4_cv,"PERK-/-"))
# A: reproduce the original median +/- SEM (SEM across protein groups).
A_stats <- cc_values %>% group_by(Genotype,Compartment) %>% summarise(n_proteins=n(),across(c(Light,Heavy,Total,HL),list(n=~sum(is.finite(.x)),median=med,SEM=sem,SD=~sd(finite(.x)))),.groups="drop")
xlim <- range(c(A_stats$Heavy_median-A_stats$Heavy_SEM,A_stats$Heavy_median+A_stats$Heavy_SEM),na.rm=TRUE)+c(-.035,.035)
ylim <- range(c(A_stats$Light_median-A_stats$Light_SEM,A_stats$Light_median+A_stats$Light_SEM),na.rm=TRUE)+c(-.04,.04)
size_lim <- range(A_stats$HL_median,na.rm=TRUE)
plot_A <- function(g) {
  dat <- filter(A_stats,Genotype==g)
  ggplot(dat,aes(Heavy_median,Light_median))+
    geom_errorbar(aes(xmin=Heavy_median-Heavy_SEM,xmax=Heavy_median+Heavy_SEM),orientation="y",height=.03,color="gray25")+
    geom_errorbar(aes(ymin=Light_median-Light_SEM,ymax=Light_median+Light_SEM),width=.01,color="gray25")+
    geom_point(aes(size=HL_median,color=Total_median),alpha=.8)+
    ggrepel::geom_text_repel(aes(label=Compartment),size=3,seed=13,box.padding=.35,point.padding=.3,max.overlaps=Inf,segment.color="gray60")+
    scale_size_continuous(range=c(4,12),limits=size_lim,name="H/L ratio")+
    scale_color_gradient(low="#6baed6",high="#cb181d",limits=c(0,.4),oob=scales::squish,name=expression("Total log"[2]*"(FC)"))+
    coord_cartesian(xlim=xlim,ylim=ylim)+labs(x=expression("Heavy log"[2]*"(FC)"),y=expression("Light log"[2]*"(FC)"),title=paste(g,"Tm/DMSO"))+base_theme+
    theme(legend.direction="horizontal",legend.box="horizontal",legend.text=element_text(size=8))
}
p_A <- plot_A("WT") | plot_A("PERK-/-")
# B: matched protein-group Heavy fold changes; one-sided paired t-test WT > KO.
B_pairs <- cc_values %>% dplyr::select(Compartment,PG.ProteinAccessions,Genotype,Heavy) %>% pivot_wider(names_from=Genotype,values_from=Heavy) %>% dplyr::rename(KO=`PERK-/-`) %>% filter(is.finite(WT),is.finite(KO)) %>% mutate(Compartment=factor(Compartment,levels=cc_levels))
B_stats <- B_pairs %>% group_by(Compartment) %>% summarise(n_pairs=n(),WT_median=median(WT),KO_median=median(KO),P_value=paired_p(WT,KO),.groups="drop") %>% mutate(Stars=star(P_value))
box_plot <- function(pairs,stats,category,ttl,yl,wrap=FALSE) {
  lev <- if(is.factor(pairs[[category]])) levels(pairs[[category]]) else unique(as.character(pairs[[category]]))
  pdat <- pairs %>% mutate(Category=factor(.data[[category]],levels=lev)) %>% pivot_longer(c(WT,KO),names_to="Group",values_to="log2FC") %>% mutate(Group=factor(if_else(Group=="WT","WT","PERK-/-"),levels=c("WT","PERK-/-")))
  st <- stats %>% mutate(Category=factor(.data[[category]],levels=lev))
  # Coordinate limits preserve all observations in the boxplot statistics.
  ymax <- max(yl[2],max(pdat$log2FC,na.rm=TRUE)+.25)
  ymin <- min(yl[1],min(pdat$log2FC,na.rm=TRUE)-.05)
  st$y <- ymax-.12
  ggplot(pdat,aes(Category,log2FC,fill=Group))+
    geom_boxplot(outlier.shape=NA,width=.6,position=position_dodge(.75))+
    stat_summary(fun=median,geom="point",shape=18,size=2,color="black",position=position_dodge(.75))+
    geom_text(data=st,aes(Category,y,label=Stars),inherit.aes=FALSE,size=4)+
    scale_fill_manual(values=c(WT="#009ADE",`PERK-/-`="#FF1F5B"))+
    scale_x_discrete(labels=function(x) if(wrap) stringr::str_wrap(x,width=16) else x)+
    coord_cartesian(ylim=c(ymin,ymax))+labs(x=NULL,y=expression(log[2]*"(Tm/DMSO)"),title=ttl,fill="Group")+base_theme+
    theme(legend.position="right",axis.text.x=element_text(size=8))
}
p_B <- box_plot(B_pairs,B_stats,"Compartment","Heavy",c(-2.5,2.5))
# C: mitochondrial scatter, original shape and color classification.
Mito_WT <- filter(df3_cv,PG.ProteinAccessions %in% cc_entries[["mito"]])
Mito_KO <- filter(df4_cv,PG.ProteinAccessions %in% cc_entries[["mito"]])
hl_levels <- c("H/L < -5","-5 <= H/L < -2.5","-2.5 <= H/L < 0","H/L >= 0")
C_data <- function(df,g) df %>% transmute(Genotype=g,PG.ProteinAccessions,PG.Genes,Heavy=heavy_tun_vs_con,Light=light_tun_vs_con,Total=total_tun_vs_con,HL=HL_tun_vs_con,Total_P=total_tun_vs_con_p) %>% filter(is.finite(Heavy),is.finite(Light),is.finite(HL)) %>% mutate(HL_bin=cut(HL,c(-Inf,-5,-2.5,0,Inf),labels=hl_levels,right=FALSE),Total_group=factor(case_when(Total>.58 & Total_P<.05~"Up",Total<(-.58)&Total_P<.05~"Down",TRUE~"Not sig"),levels=c("Down","Not sig","Up")),draw_order=if_else(Total_group=="Not sig",1L,2L),Outside_original_axes=!between(Heavy,-2.4,3.3)|!between(Light,-2,3.5)) %>% arrange(draw_order)
C_WT <- C_data(Mito_WT,"WT"); C_KO <- C_data(Mito_KO,"PERK-/-")
# Do not squish data points onto the axis boundaries; expand axes if necessary.
C_all <- bind_rows(C_WT,C_KO)
C_x <- range(c(-2.4,3.3,C_all$Heavy)); C_y <- range(c(-2,3.5,C_all$Light))
plot_C <- function(dat,g) ggplot(dat,aes(Heavy,Light))+
  geom_point(aes(shape=HL_bin,color=Total_group),size=2.5,alpha=.8)+
  scale_shape_manual(values=setNames(c(18,15,16,17),hl_levels),breaks=hl_levels[hl_levels %in% as.character(C_all$HL_bin)],drop=FALSE,name="H/L ratio bin")+
  scale_color_manual(values=c(Up="#C07161",Down="#B9A8D1",`Not sig`="grey80"),drop=FALSE,name="Total")+
  coord_cartesian(xlim=C_x,ylim=C_y)+labs(x=expression(log[2]*"(Heavy Tm/DMSO)"),y=expression(log[2]*"(Light Tm/DMSO)"),title=paste(g,"Tm/DMSO"))+base_theme+
  guides(shape=guide_legend(order=1),color=guide_legend(order=2))+theme(legend.text=element_text(size=8),legend.box="horizontal")
p_C <- (plot_C(C_WT,"WT") | plot_C(C_KO,"PERK-/-"))+plot_layout(guides="collect") & theme(legend.position="top")
# D and G: original GO-BP background, first UniProt accession, BH-adjusted P.
D_input <- Mito_WT %>% filter(total_tun_vs_con>.58,total_tun_vs_con_p<.05)
G_input <- Mito_KO %>% filter(total_tun_vs_con<(-.58),total_tun_vs_con_p<.05)
db <- org.Hs.eg.db::org.Hs.eg.db
ratio_num <- function(x) vapply(strsplit(as.character(x),"/",fixed=TRUE),function(v) as.numeric(v[1])/as.numeric(v[2]),numeric(1))
run_go <- function(dat,panel) {
  ids <- unique(sub(";.*","",dat$PG.ProteinAccessions))
  mapping <- clusterProfiler::bitr(ids,fromType="UNIPROT",toType="ENTREZID",OrgDb=db)
  res <- clusterProfiler::enrichGO(gene=unique(mapping$ENTREZID),OrgDb=db,ont="BP",pAdjustMethod="BH",pvalueCutoff=1,qvalueCutoff=1,readable=TRUE)
  if(is.null(res)||!nrow(res@result)) stop("No GO results for panel ",panel)
  all <- res@result
  if(!"FoldEnrichment" %in% names(all)) all$FoldEnrichment <- ratio_num(all$GeneRatio)/ratio_num(all$BgRatio)
  sig <- all %>% filter(p.adjust<.05) %>% arrange(p.adjust) %>% mutate(log_p=-log10(p.adjust))
  write_csv(dat %>% dplyr::select(PG.ProteinAccessions,PG.Genes,total_tun_vs_con,total_tun_vs_con_p),paste0("S13",panel," GO input proteins.csv"))
  write_csv(mapping,paste0("S13",panel," GO ID mapping.csv")); write_csv(all,paste0("S13",panel," GO all results.csv"))
  writeLines(as.character(res@universe),file.path(output_dir,paste0("S13",panel," GO background Entrez IDs.txt")))
  list(all=all,sig=sig,top=dplyr::slice_head(sig,n=10),mapping=mapping)
}
D_go <- run_go(D_input,"D"); G_go <- run_go(G_input,"G")
plot_go <- function(dat,low,high) ggplot(dat %>% mutate(Description=factor(Description,levels=rev(unique(Description)))),aes(FoldEnrichment,Description,size=Count,fill=log_p))+
  geom_point(shape=21,color="black",alpha=.8)+scale_fill_gradient(low=low,high=high,name="-log10(p.adjust)")+scale_size_continuous(name="Gene Count")+
  labs(x="Fold Enrichment",y="GO Term")+theme_minimal(base_size=10)+theme(panel.grid=element_blank(),axis.line=element_line(color="black"),axis.ticks=element_line(color="black"),legend.title=element_text(size=9),legend.text=element_text(size=8))
p_D <- plot_go(D_go$top,"#e8c7bf","#8F3E31"); p_G <- plot_go(G_go$top,"#e3dbef","#7E68A8")
# E/H: reproduce the original gene-symbol join and first occurrence rule.
go_genes <- function(obj,id) {
  x <- obj$sig %>% filter(ID==id)
  if(nrow(x)!=1) stop("GO term not present in significant results: ",id)
  unique(strsplit(x$geneID,"/",fixed=TRUE)[[1]])
}
make_heat <- function(obj,id,show_names=FALSE) {
  genes <- go_genes(obj,id)
  a <- Mito_WT %>% dplyr::select(PG.Genes,heavy_WT=heavy_tun_vs_con,light_WT=light_tun_vs_con)
  b <- Mito_KO %>% dplyr::select(PG.Genes,heavy_PERK=heavy_tun_vs_con,light_PERK=light_tun_vs_con)
  dat <- suppressWarnings(full_join(a,b,by="PG.Genes")) %>% filter(PG.Genes %in% genes) %>% distinct(PG.Genes,.keep_all=TRUE)
  mat <- dat %>% dplyr::select(PG.Genes,heavy_WT,heavy_PERK,light_WT,light_PERK) %>% tibble::column_to_rownames("PG.Genes") %>% as.matrix()
  stopifnot(nrow(mat)>0)
  colnames(mat) <- c("Heavy_WT","Heavy_PERK-/-","Light_WT","Light_PERK-/-")
  title <- obj$sig$Description[match(id,obj$sig$ID)]
  p <- pheatmap::pheatmap(mat,scale="none",cluster_rows=nrow(mat)>1,cluster_cols=FALSE,show_rownames=show_names,color=colorRampPalette(c("#b9a8d1","white","#C07161"))(100),breaks=seq(-2,2,length.out=101),border_color=NA,fontsize_row=9,fontsize_col=9,main=title,silent=TRUE)
  if(inherits(p$tree_row,"hclust")) mat <- mat[p$tree_row$order,,drop=FALSE]
  list(mat=mat,plot=p$gtable,genes=genes,title=title)
}
# Keep the sequence in the supplied E plotting call.
E_ids <- c("GO:0006520","GO:0140053","GO:0045333")
E_heat <- setNames(lapply(E_ids,function(id) make_heat(D_go,id)),E_ids)
H_heat <- make_heat(G_go,"GO:0006626",TRUE)
p_E <- patchwork::wrap_plots(lapply(E_heat,function(x) patchwork::wrap_elements(full=x$plot)),nrow=1)
p_H <- H_heat$plot
# F: use Tm fold changes, as stated in the legend. The last assignment in the
# supplied original script instead uses Th columns. Export both for comparison.
F_ids <- c("GO:0006520","GO:0045333","GO:0140053")
F_levels <- D_go$sig$Description[match(F_ids,D_go$sig$ID)]
F_map <- map_dfr(F_ids,function(id) tibble::tibble(PG.Genes=go_genes(D_go,id),GO_ID=id,Category=D_go$sig$Description[match(id,D_go$sig$ID)]))
make_F <- function(tr) {
  fields <- c(paste0("heavy_",tr,"_vs_con"),paste0("light_",tr,"_vs_con"))
  gather <- function(dat,g) dat %>% transmute(PG.ProteinAccessions,PG.Genes,Genotype=g,Heavy=.data[[fields[1]]],Light=.data[[fields[2]]])
  x <- bind_rows(gather(Mito_WT,"WT"),gather(Mito_KO,"KO")) %>% inner_join(F_map,by="PG.Genes") %>% pivot_longer(c(Heavy,Light),names_to="Metric",values_to="log2FC") %>% filter(is.finite(log2FC))
  # Original F pairs by gene symbol; fail clearly rather than silently averaging duplicates.
  if(anyDuplicated(x[c("PG.Genes","Category","Genotype","Metric")])) stop("Duplicate gene-level values in F; inspect gene/protein-group mapping before pairing.")
  x %>% dplyr::select(PG.Genes,GO_ID,Category,Genotype,Metric,log2FC) %>% pivot_wider(names_from=Genotype,values_from=log2FC) %>% filter(is.finite(WT),is.finite(KO)) %>% mutate(Category=factor(Category,levels=F_levels))
}
F_pairs <- make_F("tun"); F_Th_pairs <- make_F("thg")
F_stats_fun <- function(x) x %>% group_by(Metric,GO_ID,Category) %>% summarise(n_pairs=n(),WT_median=median(WT),KO_median=median(KO),P_value=paired_p(WT,KO),.groups="drop") %>% mutate(Stars=star(P_value))
F_stats <- F_stats_fun(F_pairs); F_Th_stats <- F_stats_fun(F_Th_pairs)
plot_F <- function(pairs,stats,tr_label) {
  ps <- lapply(c("Heavy","Light"),function(m) box_plot(filter(pairs,Metric==m),filter(stats,Metric==m),"Category",m,c(-1,4),TRUE)+labs(y=paste0("log2(",tr_label,"/DMSO)")))
  ps[[1]] / ps[[2]]
}
p_F <- plot_F(F_pairs,F_stats,"Tm")
p_F_Th <- plot_F(F_Th_pairs,F_Th_stats,"Th")
# Audits against the supplied figure.
write_csv(A_stats,"S13A compartment summary.csv")
write_csv(B_stats,"S13B paired statistics.csv")
write_csv(bind_rows(mutate(F_stats,Treatment="Tm"),mutate(F_Th_stats,Treatment="Th")),"S13F Tm vs Th reproduction check.csv")
expected_D <- c("amino acid metabolic process","mitochondrial gene expression","organic acid catabolic process","carboxylic acid catabolic process","mitochondrial translation","small molecule catabolic process","branched-chain amino acid metabolic process","alpha-amino acid metabolic process","branched-chain amino acid catabolic process","dicarboxylic acid metabolic process")
expected_G <- c("protein import into mitochondrial matrix","protein transmembrane import into intracellular organelle","import into the mitochondrion","protein transmembrane transport","mitochondrial transmembrane transport","protein targeting to mitochondrion","establishment of protein localization to mitochondrion","protein localization to mitochondrion","mitochondrion organization","respiratory chain complex IV assembly")
go_check <- function(dat,expected,panel) tibble::tibble(Panel=panel,Expected_term=expected,Present=expected %in% dat$Description,Observed_rank=match(expected,dat$Description))
write_csv(bind_rows(go_check(D_go$top,expected_D,"D"),go_check(G_go$top,expected_G,"G")),"S13 GO reproduction check.csv")
write_csv(bind_rows(tibble::tibble(Panel="D",n_input=nrow(D_input),n_mapped=length(unique(D_go$mapping$ENTREZID))),tibble::tibble(Panel="G",n_input=nrow(G_input),n_mapped=length(unique(G_go$mapping$ENTREZID)))),"S13 GO input counts.csv")
write_csv(bind_rows(lapply(names(E_heat),function(id) tibble::tibble(Panel="E",GO_ID=id,Gene=rownames(E_heat[[id]]$mat))),tibble::tibble(Panel="H",GO_ID="GO:0006626",Gene=rownames(H_heat$mat))),"S13 heatmap genes.csv")
write_csv(C_all %>% group_by(Genotype) %>% summarise(n_points=n(),n_outside_original_axes=sum(Outside_original_axes),n_HL_below_minus5=sum(HL<(-5)),.groups="drop"),"S13C point counts.csv")
# Source Data: one worksheet per panel, description row 1, blank row 2, wide values.
wb <- openxlsx::createWorkbook()
add_panel <- function(panel,note) {sh <- paste0("Fig. S13",tolower(panel)); openxlsx::addWorksheet(wb,sh); openxlsx::writeData(wb,sh,note,startRow=1,colNames=FALSE); sh}
block <- function(sh,x,row=3L,col=1L) {openxlsx::writeData(wb,sh,as.data.frame(x),startRow=row,startCol=col,keepNA=FALSE)}
wide <- function(x) {k <- max(lengths(x)); as.data.frame(lapply(x,function(v){length(v)<-k;v}),check.names=FALSE)}
sh <- add_panel("A","Tm/DMSO fold changes by compartment and genotype. Median +/- SEM across protein groups; count is all annotated protein groups, metric-specific n recorded. Distributions below are not matched across columns.")
block(sh,A_stats); cols <- list()
for(g in c("WT","PERK-/-")) for(cc in cc_levels) for(m in c("Light","Heavy","Total","HL")) cols[[paste(g,cc,m,sep=" | ")]] <- finite(cc_values[[m]][cc_values$Genotype==g & cc_values$Compartment==cc])
block(sh,wide(cols),nrow(A_stats)+6L)
sh <- add_panel("B","Heavy Tm/DMSO fold changes for matched protein groups; paired one-sided t-tests (WT > PERK-/-), unadjusted. Boxes median and IQR, whiskers 1.5 IQR.")
block(sh,B_stats); cols <- list()
for(cc in cc_levels) {x <- filter(B_pairs,Compartment==cc); for(m in c("PG.ProteinAccessions","WT","KO")) cols[[paste(cc,m,sep=" | ")]] <- x[[m]]}
block(sh,wide(cols),nrow(B_stats)+6L)
sh <- add_panel("C","Mitochondrial protein-level fold changes; shape and color classifications, H+L P values and all finite scatter points. Axes expanded to retain actual coordinates.")
block(sh,C_WT); block(sh,C_KO,col=ncol(C_WT)+2L)
sh <- add_panel("D","GO-BP enrichment of WT mitochondrial proteins with H+L log2FC > 0.58 and unadjusted P < 0.05. Hypergeometric tests, BH-adjusted P; top ten terms.")
block(sh,D_go$top)
sh <- add_panel("E","Tm/DMSO heatmap values for the three selected GO terms from D, in actual clustered row order; no scaling.")
for(i in seq_along(E_heat)) {openxlsx::writeData(wb,sh,paste(names(E_heat)[i],E_heat[[i]]$title),startRow=3,startCol=1+6*(i-1),colNames=FALSE); block(sh,tibble::rownames_to_column(as.data.frame(E_heat[[i]]$mat),"Gene"),4,1+6*(i-1))}
sh <- add_panel("F","Tm/DMSO fold changes for matched gene symbols by GO category; paired one-sided t-tests (WT > PERK-/-), unadjusted. All paired values included.")
block(sh,F_stats); cols <- list()
for(m in c("Heavy","Light")) for(cc in F_levels) {x <- filter(F_pairs,Metric==m,Category==cc); for(k in c("PG.Genes","WT","KO")) cols[[paste(m,cc,k,sep=" | ")]] <- x[[k]]}
block(sh,wide(cols),nrow(F_stats)+6L)
sh <- add_panel("G","GO-BP enrichment of PERK-/- mitochondrial proteins with H+L log2FC < -0.58 and unadjusted P < 0.05. Hypergeometric tests, BH-adjusted P; top ten terms.")
block(sh,G_go$top)
sh <- add_panel("H","Tm/DMSO heatmap values for GO:0006626 from G, in clustered row order; no scaling.")
block(sh,tibble::rownames_to_column(as.data.frame(H_heat$mat),"Gene"))
openxlsx::saveWorkbook(wb,file.path(output_dir,"Figure S13 Source Data.xlsx"),overwrite=TRUE)
# Save individual panels and a comparison-only F panel (not for submission).
plots <- list(A=p_A,B=p_B,C=p_C,D=p_D,E=p_E,F=p_F,G=p_G,H=p_H)
sizes <- list(A=c(13,4),B=c(13,4),C=c(13,4),D=c(7,5),E=c(10,5),F=c(5,8),G=c(8,5),H=c(4,4))
for(nm in names(plots)) ggsave(file.path(output_dir,paste0("Figure S13",nm,".pdf")),plots[[nm]],width=sizes[[nm]][1],height=sizes[[nm]][2],device="pdf")
ggsave(file.path(output_dir,"S13F Th comparison only.pdf"),p_F_Th,width=5,height=8,device="pdf")
combined <- p_A / p_B / p_C / (p_D | p_E) / (p_F | p_G | patchwork::wrap_elements(full=p_H)) + plot_layout(heights=c(1,1,1,1.45,2))
ggsave(file.path(output_dir,"Figure S13.pdf"),combined,width=16,height=21,device="pdf")
capture.output(sessionInfo(),file=file.path(output_dir,"Figure S13 sessionInfo.txt"))
capture.output({for(pkg in c("clusterProfiler","org.Hs.eg.db","GO.db","AnnotationDbi")){cat("\n",pkg," ",as.character(packageVersion(pkg)),"\n",sep="");print(citation(pkg))};print(AnnotationDbi::metadata(db));print(AnnotationDbi::metadata(GO.db::GO.db));print(tools::md5sum(cc_files))},file=file.path(output_dir,"S13 database versions and citations.txt"))
print(A_stats);print(B_stats);print(F_stats);print(F_Th_stats)
message("Saved S13 outputs. Compare F (Tm) with the original figure and the Th comparison-only PDF.")
