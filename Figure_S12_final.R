# Figure S12: Tm-induced UPR, reconstructed from 0330 Figure 4_tun.R.
# Original uncorrected fold changes and P values are retained throughout.
# Cell-division offsets are used only for the red visual reference lines.
# GO panel F restores the H/L > 0 filter in the final figure legend.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(pheatmap)
  library(openxlsx)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

# -------------------- Input and output --------------------
wt_file <- "df3_cv.csv"
ko_file <- "df4_cv.csv"
audit_dir <- "Figure4 audit"
audit_zip <- "Figure4 audit.zip"
output_dir <- "Figure S12 outputs"
# Full precision offsets independently recalculated in Figure4 audit.
wt_offset <- 0.296239175712488
ko_offset <- 0.0528873004215357
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_input <- function(path, object_name) {
  if (file.exists(path)) return(read.csv(path, check.names = FALSE))
  if (exists(object_name, envir = .GlobalEnv, inherits = FALSE)) {
    message("Using existing ", object_name)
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
      return(read.csv(unzip(audit_zip, files = member, exdir = dest)[1], check.names = FALSE))
    }
  }
  stop("Missing input: ", path, "; supply the original CSV or Figure4 audit.zip.")
}
wt <- read_input(wt_file, "df3_cv")
ko <- read_input(ko_file, "df4_cv")
ids <- c("PG.ProteinAccessions", "PG.Genes")
fc <- c("light_tun_vs_con", "heavy_tun_vs_con", "total_tun_vs_con", "HL_tun_vs_con")
required <- c(ids, fc, paste0(fc[1:3], "_p"))
stopifnot(all(required %in% names(wt)), all(required %in% names(ko)))

# -------------------- Original six-group classification --------------------
# Non-significance for the selected channel means P > 0.05, not |FC| <= 0.58.
# Do not use the separate eight-group count function from the original script.
classify <- function(d) {
  d %>% dplyr::transmute(
    PG.ProteinAccessions, PG.Genes,
    Light_FC = light_tun_vs_con, Light_p = light_tun_vs_con_p,
    Heavy_FC = heavy_tun_vs_con, Heavy_p = heavy_tun_vs_con_p,
    Total_FC = total_tun_vs_con, Total_p = total_tun_vs_con_p,
    HL_FC = HL_tun_vs_con
  ) %>% dplyr::mutate(ColorGroup = dplyr::case_when(
    Light_p > .05 & Heavy_FC < -.58 & Heavy_p < .05 & Total_FC < -.58 & Total_p < .05 ~ "D",
    Light_p > .05 & Heavy_FC > .58 & Heavy_p < .05 & Total_FC > .58 & Total_p < .05 ~ "F",
    Light_FC > .58 & Light_p < .05 & Heavy_p > .05 & Total_FC > .58 & Total_p < .05 ~ "B",
    Light_FC > .58 & Light_p < .05 & Heavy_FC < -.58 & Heavy_p < .05 & Total_p > .05 ~ "C",
    Light_FC > .58 & Light_p < .05 & Heavy_FC > .58 & Heavy_p < .05 & Total_FC > .58 & Total_p < .05 ~ "A",
    Light_FC < -.58 & Light_p < .05 & Heavy_FC < -.58 & Heavy_p < .05 & Total_FC < -.58 & Total_p < .05 ~ "E",
    TRUE ~ "NS"
  ))
}
wt_all <- classify(wt); ko_all <- classify(ko)
complete_fc <- function(d) d %>% dplyr::filter(dplyr::if_all(c(Light_FC,Heavy_FC,Total_FC,HL_FC), is.finite))
wt_plot <- complete_fc(wt_all); ko_plot <- complete_fc(ko_all)
colors <- c(A="#FF1F5B", B="#00CD6C", C="#F28522", D="#AF58BA", E="#FFC61E", F="#009ADE", NS="grey80")

# -------------------- A, B, H: scatter plots --------------------
# Exact scientific notation via the log-tail probability avoids underflow.
pearson_stats <- function(d, x, y, offset=NA_real_) {
  tt <- stats::cor.test(d[[x]], d[[y]], method="pearson", alternative="two.sided")
  r <- unname(tt$estimate); n <- nrow(d)
  lp <- stats::pbeta(max(0, 1-r^2), (n-2)/2, .5, log.p=TRUE)/log(10)
  e <- floor(lp)
  p_text <- if (is.finite(lp)) paste0(formatC(10^(lp-e),format="f",digits=12),"e",e) else as.character(lp)
  data.frame(n=n, Pearson_r=r, P_value=if(tt$p.value>0) tt$p.value else NA_real_,
             P_scientific=p_text, log10_P=lp, Test="Two-sided Pearson correlation; unadjusted",
             Cell_division_offset=offset, Light_lower=if(is.na(offset)) NA_real_ else -.58+offset,
             Light_upper=if(is.na(offset)) NA_real_ else .58+offset)
}
A_stats <- pearson_stats(wt_plot,"Total_FC","HL_FC")
B_stats <- pearson_stats(wt_plot,"Heavy_FC","Light_FC",wt_offset)
H_stats <- pearson_stats(ko_plot,"Heavy_FC","Light_FC",ko_offset)
# Include all points in the exported PDF, including points outside the old axes.
scatter <- function(d,x,y,title,s,offset=NA_real_) {
  xlab <- if(x=="Total_FC") expression("Total log"[2]*"(FC)") else expression("Heavy log"[2]*"(FC)")
  ylab <- if(y=="HL_FC") expression("H/L ratio log"[2]*"(FC)") else expression("Light log"[2]*"(FC)")
  xr <- range(c(-4.2,4.2,d[[x]])); yr <- range(c(-4.2,4.2,d[[y]]))
  p_label <- if (s$log10_P < log10(2.2e-16)) "P < 2.2e-16" else paste0("P = ",formatC(s$P_value,format="e",digits=2))
  p <- ggplot(d,aes(x=.data[[x]],y=.data[[y]])) +
    geom_point(data=dplyr::filter(d,ColorGroup=="NS"),color="grey80",alpha=.5,size=1.8) +
    geom_point(data=dplyr::filter(d,ColorGroup!="NS"),aes(color=ColorGroup),alpha=.8,size=1.8) +
    geom_vline(xintercept=c(-.58,.58),linetype="dashed",color="grey50",linewidth=.7) +
    geom_hline(yintercept=if(y=="HL_FC") 0 else c(-.58,.58),linetype="dashed",color="grey50",linewidth=.7) +
    scale_color_manual(values=colors,breaks=LETTERS[1:6]) +
    scale_x_continuous(breaks=seq(-6,6,2)) + scale_y_continuous(breaks=seq(-6,6,2)) +
    coord_cartesian(xlim=xr,ylim=yr) +
    annotate("text",x=xr[1]+.6,y=yr[2]-.45,label=paste0("n = ",s$n),hjust=0,vjust=1,size=3.8) +
    annotate("text",x=xr[1]+.6,y=yr[2]-1.35,label=paste0("R = ",sprintf("%.2f",s$Pearson_r),"\n",p_label),hjust=0,vjust=1,size=3.8,fontface="bold") +
    labs(x=xlab,y=ylab,title=title,color=NULL) + guides(color=guide_legend(nrow=1)) +
    theme_minimal(base_size=12) + theme(panel.grid=element_blank(),panel.border=element_rect(color="black",fill=NA),
      axis.line=element_line(color="black"),legend.position="top",plot.title=element_text(hjust=.5))
  if (!is.na(offset)) p <- p + geom_hline(yintercept=c(-.58,.58)+offset,linetype="longdash",color="red",linewidth=.8) +
    annotate("text",x=xr[2]-.25,y=yr[1]+.4,label=paste0("Cell division offset = ",sprintf("%.3f",offset)),color="red",hjust=1,size=3.4)
  p
}
p_A <- scatter(wt_plot,"Total_FC","HL_FC","WT Tm/DMSO",A_stats)
p_B <- scatter(wt_plot,"Heavy_FC","Light_FC","WT Tm/DMSO",B_stats,wt_offset)
p_H <- scatter(ko_plot,"Heavy_FC","Light_FC",expression(PERK^"-/-"~"Tm/DMSO"),H_stats,ko_offset)

# -------------------- C: group median heatmap --------------------
# Preserve the original heatmap population: all classified rows, with
# metric-wise removal of missing values (including NS with partial coverage).
# Export exact contributing counts for each cell as well as the underlying rows.
C_data <- wt_all
C_summary <- C_data %>% dplyr::group_by(ColorGroup) %>% dplyr::summarise(
  Light_FC_med=median(Light_FC,na.rm=TRUE), Heavy_FC_med=median(Heavy_FC,na.rm=TRUE),
  Total_FC_med=median(Total_FC,na.rm=TRUE), HL_FC_med=median(HL_FC,na.rm=TRUE),
  n_rows=dplyr::n(), n_Light=sum(!is.na(Light_FC)), n_Heavy=sum(!is.na(Heavy_FC)),
  n_Total=sum(!is.na(Total_FC)), n_HL=sum(!is.na(HL_FC)), .groups="drop") %>%
  dplyr::arrange(match(ColorGroup,c(LETTERS[1:6],"NS")))
C_mat <- as.matrix(C_summary[,c("Light_FC_med","Heavy_FC_med","Total_FC_med","HL_FC_med")])
rownames(C_mat) <- C_summary$ColorGroup
C_display <- C_mat; C_display[C_display>2.5] <- 2.5; C_display[C_display< -2.5] <- -2.5
hm <- pheatmap::pheatmap(C_display,cluster_rows=FALSE,cluster_cols=FALSE,scale="none",
  color=grDevices::colorRampPalette(c("#4A90E2","white","#E84A5F"))(100),breaks=seq(-2.5,2.5,length.out=101),
  display_numbers=TRUE,number_format="%.2f",number_color="black",cellwidth=26,cellheight=25,
  fontsize=10,silent=TRUE)
p_C <- patchwork::wrap_elements(full=hm$gtable)

# -------------------- D-G: GO biological-process enrichment --------------------
# Use the same original uncorrected FCs, first UniProt accession, and
# default annotated human gene background as the original enrichGO analysis.
inputs <- list(D=dplyr::filter(wt_all,ColorGroup=="F"), E=dplyr::filter(wt_all,ColorGroup=="D"),
               F=dplyr::filter(wt_all,ColorGroup=="A",HL_FC>0), G=dplyr::filter(wt_all,ColorGroup=="A",HL_FC<0))
expected_terms <- list(
 D=c("extracellular matrix organization","extracellular structure organization","external encapsulating structure organization","basement membrane organization","extracellular matrix assembly","regulation of integrin-mediated signaling pathway","organic acid catabolic process","carboxylic acid catabolic process","dicarboxylic acid metabolic process","ERAD pathway"),
 E=c("nuclear division","chromosome segregation","nuclear chromosome segregation","mitotic nuclear division","positive regulation of cell cycle","sister chromatid segregation","regulation of cell cycle phase transition","mitotic sister chromatid segregation","regulation of mitotic nuclear division","positive regulation of cell cycle process"),
 F=c("amino acid metabolic process","proteinogenic amino acid metabolic process","L-amino acid metabolic process","alpha-amino acid metabolic process","alpha-amino acid biosynthetic process","amino acid biosynthetic process","proteinogenic amino acid biosynthetic process","L-amino acid biosynthetic process","serine family amino acid metabolic process","glutamine family amino acid metabolic process"),
 G=c("mitochondrial translation","mitochondrial gene expression","amino acid metabolic process","regulation of mitochondrial translation","branched-chain amino acid metabolic process","regulation of mitochondrial gene expression"))
expected_go_counts <- c(D=66,E=411,F=75,G=83)
run_go <- function(d,k) {
  mapping <- clusterProfiler::bitr(unique(sub(";.*","",d$PG.ProteinAccessions)),fromType="UNIPROT",toType="ENTREZID",OrgDb=org.Hs.eg.db)
  stopifnot(nrow(mapping)>0)
  go <- clusterProfiler::enrichGO(gene=unique(mapping$ENTREZID),OrgDb=org.Hs.eg.db,ont="BP",
       pAdjustMethod="BH",pvalueCutoff=1,qvalueCutoff=1,readable=TRUE)
  stopifnot(!is.null(go))
  full <- as.data.frame(go@result)
  top <- full %>% dplyr::filter(p.adjust<.05) %>% dplyr::arrange(p.adjust) %>% dplyr::slice_head(n=10) %>%
    dplyr::mutate(log_p=-log10(p.adjust))
  if (!nrow(top)) stop("No significant GO terms for S12",k,"; check database versions.")
  # Keep the reference term order if the term sets match, including tied P values.
  if (setequal(top$Description,expected_terms[[k]])) top <- top[match(expected_terms[[k]],top$Description),,drop=FALSE]
  list(top=top,all=full,mapping=mapping,background=go@universe)
}
go_res <- setNames(lapply(names(inputs),function(k) run_go(inputs[[k]],k)),names(inputs))
go_plot <- function(k) {
  d <- go_res[[k]]$top; d$Description <- factor(d$Description,levels=rev(d$Description))
  palette <- switch(k,D=c("#D6EEF8","#009ADE"),E=c("#F1E0F2","#AF58BA"),c("#FBE0E7","#FF1F5B"))
  ggplot(d,aes(FoldEnrichment,Description,size=Count)) + geom_point(aes(fill=log_p),shape=21,color="black",alpha=.8) +
    scale_fill_gradient(low=palette[1],high=palette[2],name="-log10(p.adjust)") + scale_size_continuous(name="Gene Count") +
    labs(x="Fold Enrichment",y="GO Term") + theme_minimal(base_size=10) +
    theme(panel.grid=element_blank(),axis.ticks=element_line(color="black"),axis.line=element_line(color="black"),
          legend.title=element_text(size=9),legend.text=element_text(size=8),axis.text.y=element_text(size=9))
}
p_D <- go_plot("D"); p_E <- go_plot("E"); p_F <- go_plot("F"); p_G <- go_plot("G")

# -------------------- I: WT group C matched to PERK knockout --------------------
# Match both protein accessions and gene names, exactly as in the old script.
I_selected <- dplyr::filter(wt_all,ColorGroup=="C")
I_matched <- dplyr::inner_join(I_selected,ko_all,by=ids,suffix=c("_WT","_KO"))
metrics <- c(Total="H+L",Light="Light",Heavy="Heavy")
I_data <- setNames(lapply(names(metrics),function(m) {
  I_matched %>% dplyr::transmute(PG.ProteinAccessions,PG.Genes,
      WT_log2FC=.data[[paste0(m,"_FC_WT")]], KO_log2FC=.data[[paste0(m,"_FC_KO")]],
      WT_P=.data[[paste0(m,"_p_WT")]], KO_P=.data[[paste0(m,"_p_KO")]]) %>%
    dplyr::filter(is.finite(WT_log2FC),is.finite(KO_log2FC)) %>%
    dplyr::mutate(Significance=dplyr::case_when(
      WT_P<.05 & KO_P<.05 ~ "Both",
      WT_P<.05 & (is.na(KO_P)|KO_P>=.05) ~ "WT",
      WT_P>=.05 & KO_P<.05 ~ "PERK-/-",
      TRUE ~ "NS"))
}),names(metrics))
I_colors <- c("PERK-/-"="#FF1F5B",NS="grey80",WT="#009ADE",Both="#FFC61E")
plot_I <- function(m) {
  d <- I_data[[m]]; lim <- max(2,abs(d$WT_log2FC),abs(d$KO_log2FC))
  ggplot(d,aes(WT_log2FC,KO_log2FC,color=Significance)) + geom_point(size=1,alpha=.8) +
    geom_vline(xintercept=c(-.58,.58),linetype="dashed",color="grey40") +
    geom_hline(yintercept=c(-.58,.58),linetype="dashed",color="grey40") +
    scale_color_manual(values=I_colors,breaks=names(I_colors)) +
    scale_x_continuous(breaks=-2:2) + scale_y_continuous(breaks=-2:2) + coord_fixed(xlim=c(-lim,lim),ylim=c(-lim,lim)) +
    labs(title=metrics[[m]],x=expression("WT log"[2]*"(Tm/DMSO)"),y=expression(PERK^"-/-"~"log"[2]*"(Tm/DMSO)"),color=NULL) +
    theme_minimal(base_size=9) + theme(panel.grid=element_blank(),axis.ticks=element_line(color="black"),
      axis.line=element_line(color="black"),legend.position="top",legend.text=element_text(size=8),plot.title=element_text(hjust=.5,face="bold"))
}
p_I <- patchwork::wrap_plots(lapply(names(metrics),plot_I),nrow=1)

# -------------------- Reproduction checks --------------------
ref_med <- matrix(c(.91,.98,.98,-.02,1.04,.18,.70,-.89,.68,-.81,.06,-1.51,-.01,-1.35,-.76,-1.35,
                    -.84,-1.73,-1.25,-.80,.45,1.10,.92,.67,.52,-.51,.06,-1.07),nrow=7,byrow=TRUE)
checks <- dplyr::bind_rows(
  data.frame(Panel=c("A","A","B","B","H","H","B","H"),Item=c("n","Pearson r","n","Pearson r","n","Pearson r","Offset","Offset"),
             Reference=c(8929,.32,8929,.41,9317,.38,.296,.053),Actual=c(A_stats$n,round(A_stats$Pearson_r,2),B_stats$n,round(B_stats$Pearson_r,2),H_stats$n,round(H_stats$Pearson_r,2),round(wt_offset,3),round(ko_offset,3))),
  data.frame(Panel="C",Item=paste(rep(c(LETTERS[1:6],"NS"),each=4),rep(colnames(C_mat),7)),Reference=as.vector(t(ref_med)),Actual=as.vector(t(round(C_mat,2)))),
  data.frame(Panel=names(inputs),Item="GO input protein groups (archived data)",Reference=unname(expected_go_counts),Actual=vapply(inputs,nrow,integer(1))),
  data.frame(Panel=names(inputs),Item="GO terms matching original figure",Reference=lengths(expected_terms),Actual=vapply(names(inputs),function(k) sum(expected_terms[[k]] %in% go_res[[k]]$top$Description),integer(1))),
  data.frame(Panel="I",Item=c("WT group C","Matched protein groups","H+L finite pairs","Light finite pairs","Heavy finite pairs"),Reference=c(688,628,619,620,619),Actual=c(nrow(I_selected),nrow(I_matched),vapply(I_data,nrow,integer(1))))
) %>% dplyr::mutate(Matches=abs(Reference-Actual)<1e-8)
print(checks,row.names=FALSE)
if (any(!checks$Matches)) warning("Some checks differ from archived data or the reference figure. Inspect the CSV before submission.")
write.csv(checks,file.path(output_dir,"S12 reproduction check.csv"),row.names=FALSE)
GO_check <- dplyr::bind_rows(lapply(names(inputs),function(k) {
  d <- go_res[[k]]$top; d$Panel <- k; d$In_reference_figure <- d$Description %in% expected_terms[[k]]; d
}))
write.csv(GO_check,file.path(output_dir,"S12 GO reproduction check.csv"),row.names=FALSE)
I_counts <- dplyr::bind_rows(lapply(names(metrics),function(m) I_data[[m]] %>% dplyr::count(Significance,name="n") %>% dplyr::mutate(Metric=metrics[[m]])))
write.csv(I_counts,file.path(output_dir,"S12I counts.csv"),row.names=FALSE)

# -------------------- Export PDF panels --------------------
plots <- list(A=p_A,B=p_B,C=p_C,D=p_D,E=p_E,F=p_F,G=p_G,H=p_H,I=p_I)
sizes <- list(A=c(6,3.6),B=c(6,3.6),C=c(3,3.5),D=c(6,3.5),E=c(6,3.5),F=c(6,3.5),G=c(6,3.5),H=c(6,3.6),I=c(8,3.1))
for(k in names(plots)) ggsave(file.path(output_dir,paste0("Figure S12",k,".pdf")),plots[[k]],width=sizes[[k]][1],height=sizes[[k]][2],device=grDevices::pdf,useDingbats=FALSE)
tag_panel <- function(p,k) patchwork::wrap_elements(full=p)+labs(tag=k)+theme(plot.tag=element_text(face="bold",size=15))
p_all <- (tag_panel(p_A,"A")|tag_panel(p_B,"B")) /
  ((tag_panel(p_C,"C")|tag_panel(p_D,"D")|tag_panel(p_E,"E"))+plot_layout(widths=c(.55,1.2,1.2))) /
  (tag_panel(p_F,"F")|tag_panel(p_G,"G")) / ((tag_panel(p_H,"H")|tag_panel(p_I,"I"))+plot_layout(widths=c(1,1.3)))
ggsave(file.path(output_dir,"Figure S12.pdf"),p_all,width=15,height=14,device=grDevices::pdf,useDingbats=FALSE)

# -------------------- Source Data: one sheet per panel --------------------
wb <- openxlsx::createWorkbook(); header <- openxlsx::createStyle(textDecoration="bold")
add_panel <- function(k,description) {
  s <- paste0("Fig. S12",tolower(k)); openxlsx::addWorksheet(wb,s)
  openxlsx::writeData(wb,s,description,startRow=1,colNames=FALSE); s
}
put_table <- function(s,d,r=3L,col=1L) {
  openxlsx::writeData(wb,s,as.data.frame(d),startRow=r,startCol=col,headerStyle=header,keepNA=FALSE)
  invisible(r+nrow(d)+3L)
}
for(k in c("A","B","H")) {
  d <- if(k=="H") ko_plot else wt_plot
  s <- add_panel(k,paste0(if(k=="H") "PERK knockout" else "WT", " protein-group log2(Tm/DMSO) fold changes and unadjusted two-sided Pearson correlation; A-F grouping based on uncorrected values. Red lines, where applicable, show cell-division-adjusted thresholds."))
  stats <- switch(k,A=A_stats,B=B_stats,H=H_stats)
  r <- put_table(s,stats); put_table(s,d,r)
}
s <- add_panel("C","Original group-wise median log2(Tm/DMSO) fold changes; metric-wise nonmissing counts and all underlying protein-group values (including partially quantified NS rows).")
r <- put_table(s,C_summary); put_table(s,C_data,r)
for(k in names(inputs)) {
  g <- go_res[[k]]
  s <- add_panel(k,paste0("GO biological-process enrichment for ",switch(k,D="WT group F",E="WT group D",F="WT group A, raw H/L log2FC > 0",G="WT group A, raw H/L log2FC < 0"),"; hypergeometric tests, Benjamini-Hochberg adjustment, default annotated human background; up to ten significant terms."))
  r <- put_table(s,g$top); r <- put_table(s,inputs[[k]],r); put_table(s,g$mapping,r)
  write.csv(g$all,file.path(output_dir,paste0("S12",k," GO all results.csv")),row.names=FALSE)
  write.csv(g$mapping,file.path(output_dir,paste0("S12",k," UniProt Entrez mapping.csv")),row.names=FALSE)
  writeLines(as.character(g$background),file.path(output_dir,paste0("S12",k," GO background Entrez IDs.txt")))
}
s <- add_panel("I","WT group C protein groups matched by protein accessions and gene names to PERK knockout; all finite paired fold changes for H+L, Light and Heavy. Colors use original unadjusted P values.")
r <- put_table(s,I_counts); col <- 1L
for(m in names(metrics)) { d <- I_data[[m]]; names(d) <- paste(metrics[[m]],names(d),sep=" | "); put_table(s,d,r,col); col <- col+ncol(d)+1L }
openxlsx::saveWorkbook(wb,file.path(output_dir,"Figure S12 Source Data.xlsx"),overwrite=TRUE)
write.csv(C_summary,file.path(output_dir,"S12C median summary.csv"),row.names=FALSE)
write.csv(I_matched,file.path(output_dir,"S12I matched audit.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,"Figure S12 sessionInfo.txt"))
writeLines(capture.output({for(pkg in c("clusterProfiler","org.Hs.eg.db","GO.db","AnnotationDbi")) {cat("\n",pkg,"version",as.character(packageVersion(pkg)),"\n");print(citation(pkg))};print(AnnotationDbi::metadata(org.Hs.eg.db))}),file.path(output_dir,"S12 database versions and citations.txt"))
message("Finished: ",normalizePath(output_dir))
