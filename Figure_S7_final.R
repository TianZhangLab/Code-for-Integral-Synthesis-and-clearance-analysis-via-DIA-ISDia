# Supplementary Figure S7: ISDia analysis of PERK-knockout cells.
# A-C: figs8.R. D-E: final six-group classification in Figure4_code.R.
# F: reconstruction from the final legend, not a recovered original analysis.
# All statistics use uncorrected Light values; corrected CSVs can be used
# because their original columns are retained unchanged.

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(openxlsx)
library(clusterProfiler)
library(org.Hs.eg.db)

# -------------------- Input and output paths --------------------
wt_file <- "df3_cv.csv"
ko_file <- "df4_cv.csv"
audit_dir <- "Figure4 audit"
audit_zip <- "Figure4 audit.zip"
output_dir <- "Figure S7 outputs"
# F: default requires both fold change and P to define a significant decrease.
# Change to "p_only" only if the original analysis used P >= 0.05 alone.
F_selection <- "fc_and_p"
stopifnot(F_selection %in% c("fc_and_p", "p_only"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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
metrics <- c("light", "heavy", "HL", "total")
metric_labels <- c(light = "Light", heavy = "Heavy", HL = "H/L ratio", total = "H+L")
conditions <- c(con = "DMSO", tun = "Tm", thg = "Th")
colors <- c(DMSO = "#1F81BD", Tm = "#EB8124", Th = "#B9B9B9")
ids <- c("PG.ProteinAccessions", "PG.Genes")
fc_cols <- as.vector(outer(metrics, c("tun_vs_con", "thg_vs_con"), paste, sep = "_"))
mean_cols <- as.vector(outer(names(conditions), paste0(metrics, "_mean"), paste, sep = "_"))
stopifnot(all(c(ids, fc_cols, paste0(fc_cols,"_p"), mean_cols) %in% names(df4_cv)),
          all(c(ids, fc_cols, paste0(fc_cols,"_p")) %in% names(df3_cv)))
# Use finite data. The archived Figure 4 data were checked against the original figure.
metric_factor <- function(x) factor(x, levels = metrics, labels = unname(metric_labels))

# -------------------- A: proteome coverage --------------------
# Means in the original calculation require all three nonmissing replicates.
# Total and H/L are computed only with paired light/heavy intensities.
rep_suffix <- c(light="Channel1", heavy="Channel2", HL="HL", total="total")
coverage_A <- bind_rows(lapply(c("light","heavy","total"), function(m) {
  valid <- lapply(names(conditions), function(cnd) {
    cols <- paste0(cnd, 1:3, "_", rep_suffix[[m]])
    if (all(cols %in% names(df4_cv))) {
      rowSums(!is.na(df4_cv[, cols, drop = FALSE])) == 3L
    } else !is.na(df4_cv[[paste0(cnd,"_",m,"_mean")]])
  })
  tibble::tibble(Metric = c(light="Light",heavy="Heavy",total="H+L (H/L ratio)")[[m]],
                 DMSO = sum(valid[[1]]), Tm = sum(valid[[2]]), Th = sum(valid[[3]]),
                 Overlap = sum(Reduce(`&`, valid)))
}))
coverage_levels <- coverage_A$Metric
coverage_long <- coverage_A %>% pivot_longer(c(DMSO,Tm,Th), names_to="Treatment",values_to="Count") %>%
  mutate(Metric=factor(Metric,levels=coverage_levels),Treatment=factor(Treatment,levels=names(colors)))
p_A_left <- ggplot(coverage_long,aes(Treatment,Count,fill=Treatment)) +
  geom_col(width=.78) + geom_text(aes(label=Count),vjust=-.25,size=3.3) +
  scale_fill_manual(values=colors) + facet_wrap(~Metric,nrow=1) +
  scale_y_continuous(breaks=c(0,5000,10000),limits=c(0,10800),expand=c(0,0)) +
  labs(x=NULL,y="Protein count") + theme_classic(base_size=11) +
  theme(legend.position="none",strip.background=element_blank(),panel.spacing=grid::unit(0.8,"cm"))
p_A_right <- ggplot(coverage_A %>% mutate(Metric=factor(Metric,levels=coverage_levels)),aes(Metric,Overlap)) +
  geom_col(fill="#6C63B5",width=.78) + geom_text(aes(label=Overlap),vjust=-.25,size=3.3) +
  scale_y_continuous(breaks=c(0,5000,10000),limits=c(0,10800),expand=c(0,0)) +
  labs(x=NULL,y=NULL,title="Overlap") + theme_classic(base_size=11) +
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.text.x=element_text(angle=45,hjust=1),
        plot.title=element_text(hjust=.5,size=11))
p_A <- p_A_left | p_A_right
p_A <- p_A + plot_layout(widths=c(3,1))

# -------------------- B: fold-change distributions --------------------
B_long <- bind_rows(lapply(c("tun","thg"),function(tr) {
  bind_rows(lapply(metrics,function(m) {
    col <- paste0(m,"_",tr,"_vs_con")
    tibble::tibble(Protein_group=df4_cv$PG.ProteinAccessions,Metric=m,Treatment=conditions[[tr]],log2FC=df4_cv[[col]])
  }))
})) %>% filter(is.finite(log2FC)) %>%
  mutate(Metric=metric_factor(Metric),Treatment=factor(Treatment,levels=c("Tm","Th")))
B_summary <- B_long %>% group_by(Treatment,Metric) %>%
  summarise(n=n(),Median=median(log2FC),n_within_axes=sum(abs(log2FC)<=5),.groups="drop")
plot_B_one <- function(tr,m) {
  d <- filter(B_long,Treatment==tr,Metric==metric_labels[[m]])
  s <- filter(B_summary,Treatment==tr,Metric==metric_labels[[m]])
  ggplot(d,aes(log2FC)) + geom_histogram(binwidth=.5,fill=colors[[tr]],color="black",linewidth=.3) +
    geom_vline(xintercept=s$Median,linetype="dashed",color="#D94A4A",linewidth=.55) +
    geom_vline(xintercept=0,linetype="dotted",color="grey40",linewidth=.65) +
    annotate("text",x=4.9,y=7450,label=paste0("n = ",s$n,"\nmedian = ",round(s$Median,2)),hjust=1,vjust=1,size=3.2) +
    scale_x_continuous(limits=c(-5,5),breaks=c(-4,-2,0,2,4)) +
    scale_y_continuous(breaks=c(0,2000,4000,6000)) + coord_cartesian(ylim=c(0,7500)) +
    labs(title=if(tr=="Tm") metric_labels[[m]] else NULL,x=paste0(metric_labels[[m]]," log2(",tr,"/DMSO)"),
         y=if(m=="light") "Protein count" else NULL) + theme_classic(base_size=10) +
    theme(panel.border=element_rect(fill=NA,color="black",linewidth=.5),plot.title=element_text(hjust=.5,size=11))
}
p_B <- wrap_plots(lapply(c("Tm","Th"),function(tr) wrap_plots(lapply(metrics,function(m) plot_B_one(tr,m)),nrow=1)),ncol=1)

# -------------------- C: Tm vs Th linear regression --------------------
# Export exact P in scientific notation using the log-tail probability to
# avoid floating-point underflow. For simple regression, the two-sided slope
# test is equivalent to the two-sided Pearson correlation test.
p_from_r <- function(r,n) {
  lp <- pbeta(max(0,1-r^2),(n-2)/2,0.5,log.p=TRUE)/log(10)
  if (!is.finite(lp)) return(list(text=as.character(lp),log10=lp))
  e <- floor(lp)
  list(text=paste0(formatC(10^(lp-e),format="f",digits=12),"e",e),log10=lp)
}
C_data <- setNames(lapply(metrics,function(m) {
  tibble::tibble(Protein_group=df4_cv$PG.ProteinAccessions,Gene=df4_cv$PG.Genes,
                Tm=df4_cv[[paste0(m,"_tun_vs_con")]],Th=df4_cv[[paste0(m,"_thg_vs_con")]]) %>%
    filter(is.finite(Tm),is.finite(Th)) %>% mutate(Within_displayed_axes=abs(Tm)<=4 & abs(Th)<=4)
}),metrics)
C_summary <- bind_rows(lapply(metrics,function(m) {
  d <- C_data[[m]]; fit <- lm(Th~Tm,data=d); r <- cor(d$Tm,d$Th); ep <- p_from_r(r,nrow(d))
  tibble::tibble(Metric=metric_labels[[m]],n=nrow(d),n_displayed=sum(d$Within_displayed_axes),
                 R_squared=summary(fit)$r.squared,Pearson_r=r,Slope=coef(fit)[[2]],Intercept=coef(fit)[[1]],
                 Exact_P=ep$text,log10_P=ep$log10,Test="Two-sided linear regression slope test; unadjusted")
}))
plot_C_one <- function(m) {
  d <- C_data[[m]]; s <- filter(C_summary,Metric==metric_labels[[m]])
  p_label <- if(s$log10_P<log10(2.2e-16)) "P < 2.2e-16" else paste0("P = ",s$Exact_P)
  ggplot(d,aes(Tm,Th)) + geom_point(alpha=.6,size=1,color="#00718b") +
    # Fit all tested data, consistent with reported R-squared and P.
    geom_smooth(method="lm",formula=y~x,se=FALSE,color="grey60",linetype="dashed",linewidth=.9) +
    annotate("text",x=-3.9,y=3.9,label=paste0("R\u00b2 = ",round(s$R_squared,3),"\n",p_label,"\nn = ",s$n),hjust=0,vjust=1,size=3.2) +
    scale_x_continuous(breaks=seq(-4,4,2)) + scale_y_continuous(breaks=seq(-4,4,2)) +
    coord_cartesian(xlim=c(-4,4),ylim=c(-4,4),expand=FALSE) +
    labs(title=metric_labels[[m]],x=expression(log[2]*"(Tm/DMSO)"),y=expression(log[2]*"(Th/DMSO)")) +
    theme_classic(base_size=10) + theme(panel.border=element_rect(fill=NA,color="black",linewidth=.5),plot.title=element_text(hjust=.5))
}
p_C <- wrap_plots(lapply(metrics,plot_C_one),nrow=1)

# -------------------- D/E: final Figure 4 classification --------------------
get_fc_cols <- function(treatment) {
  list(
    light_fc = paste0("light_", treatment, "_vs_con"),
    light_p  = paste0("light_", treatment, "_vs_con_p"),
    heavy_fc = paste0("heavy_", treatment, "_vs_con"),
    heavy_p  = paste0("heavy_", treatment, "_vs_con_p"),
    total_fc = paste0("total_", treatment, "_vs_con"),
    total_p  = paste0("total_", treatment, "_vs_con_p"),
    hl       = paste0("HL_", treatment, "_vs_con")
  )
}

select_rename_fc <- function(df, cols) {
  df %>%
    dplyr::select(PG.ProteinAccessions, PG.Genes,
                  !!rlang::sym(cols$light_fc), !!rlang::sym(cols$light_p),
                  !!rlang::sym(cols$heavy_fc), !!rlang::sym(cols$heavy_p),
                  !!rlang::sym(cols$total_fc), !!rlang::sym(cols$total_p),
                  !!rlang::sym(cols$hl)) %>%
    dplyr::rename(
      Light_FC = !!rlang::sym(cols$light_fc), Light_p = !!rlang::sym(cols$light_p),
      Heavy_FC = !!rlang::sym(cols$heavy_fc), Heavy_p = !!rlang::sym(cols$heavy_p),
      Total_FC = !!rlang::sym(cols$total_fc), Total_p = !!rlang::sym(cols$total_p),
      HL_FC    = !!rlang::sym(cols$hl)
    )
}

classify_plot <- function(df, treatment = c("thg", "tun")) {
  treatment <- match.arg(treatment)
  cols <- get_fc_cols(treatment)
  select_rename_fc(df, cols) %>%
    dplyr::mutate(
      ColorGroup = dplyr::case_when(
        Light_p > 0.05 & Heavy_FC < -0.58 & Heavy_p < 0.05 & Total_FC < -0.58 & Total_p < 0.05 ~ "D",
        Light_p > 0.05 & Heavy_FC >  0.58 & Heavy_p < 0.05 & Total_FC >  0.58 & Total_p < 0.05 ~ "F",
        Light_FC >  0.58 & Light_p < 0.05 & Heavy_p > 0.05 & Total_FC >  0.58 & Total_p < 0.05 ~ "B",
        Light_FC >  0.58 & Light_p < 0.05 & Heavy_FC < -0.58 & Heavy_p < 0.05 & Total_p > 0.05 ~ "C",
        Light_FC >  0.58 & Light_p < 0.05 & Heavy_FC >  0.58 & Heavy_p < 0.05 & Total_FC >  0.58 & Total_p < 0.05 ~ "A",
        Light_FC < -0.58 & Light_p < 0.05 & Heavy_FC < -0.58 & Heavy_p < 0.05 & Total_FC < -0.58 & Total_p < 0.05 ~ "E",
        TRUE ~ "NS"
      )
    ) %>%
    dplyr::filter(!is.na(Light_FC), !is.na(Heavy_FC), !is.na(HL_FC), !is.na(Total_FC))
}

D_data <- classify_plot(df4_cv,"thg") %>%
  filter(if_all(c(Light_FC,Heavy_FC,Total_FC,HL_FC),is.finite)) %>%
  mutate(ColorGroup=factor(ColorGroup,levels=c("A","B","C","D","E","F","NS")),
         Within_displayed_axes=abs(Total_FC)<=4 & abs(HL_FC)<=4)
color_map_6 <- c(A="#FF1F5B",B="#00CD6C",C="#F28522",D="#AF58BA",E="#FFC61E",F="#009ADE",NS="grey80")
r_D <- cor(D_data$Total_FC,D_data$HL_FC)
ep_D <- p_from_r(r_D,nrow(D_data))
D_stats <- tibble::tibble(n=nrow(D_data),n_displayed=sum(D_data$Within_displayed_axes),Pearson_r=r_D,
                         Exact_P=ep_D$text,log10_P=ep_D$log10,Test="Two-sided Pearson correlation; unadjusted")
p_D <- ggplot(D_data,aes(Total_FC,HL_FC,color=ColorGroup)) +
  geom_point(data=filter(D_data,ColorGroup=="NS"),alpha=.5,size=1.1) +
  geom_point(data=filter(D_data,ColorGroup!="NS"),alpha=.8,size=1.1) +
  geom_hline(yintercept=0,linetype="dashed",color="grey50") +
  geom_vline(xintercept=c(-.58,.58),linetype="dashed",color="grey50") +
  scale_color_manual(values=color_map_6,drop=FALSE) +
  scale_x_continuous(breaks=seq(-4,4,2)) + scale_y_continuous(breaks=seq(-4,4,2)) +
  coord_cartesian(xlim=c(-4,4),ylim=c(-4,4),expand=FALSE) +
  annotate("text",x=-3.8,y=3.8,label=paste0("n = ",nrow(D_data),"\nR = ",round(r_D,2),", ",if(ep_D$log10<log10(2.2e-16)) "P < 2.2e-16" else paste0("P = ",ep_D$text)),hjust=0,vjust=1,size=3.3) +
  labs(title=expression(PERK^"-/-"),x=expression("H+L "*log[2]*"(Th/DMSO)"),y=expression("H/L ratio "*log[2]*"(Th/DMSO)"),color=NULL) +
  guides(color=guide_legend(nrow=1,override.aes=list(size=2,alpha=1))) +
  theme_classic(base_size=10) + theme(legend.position="top",panel.border=element_rect(fill=NA,color="black",linewidth=.5),plot.title=element_text(hjust=.5))
E_summary <- D_data %>% group_by(ColorGroup) %>% summarise(Light=median(Light_FC),Heavy=median(Heavy_FC),`H+L`=median(Total_FC),`H/L`=median(HL_FC),n=n(),.groups="drop")
E_long <- E_summary %>% pivot_longer(c(Light,Heavy,`H+L`,`H/L`),names_to="Metric",values_to="Median") %>%
  mutate(Metric=factor(Metric,levels=c("Light","Heavy","H+L","H/L")),Group=factor(ColorGroup,levels=rev(levels(D_data$ColorGroup))))
p_E <- ggplot(E_long,aes(Metric,Group,fill=Median)) + geom_tile(color="black",linewidth=.35) +
  geom_text(aes(label=sprintf("%.2f",Median)),size=3.1) +
  geom_text(data=E_summary %>% mutate(Group=factor(ColorGroup,levels=rev(levels(D_data$ColorGroup)))),
            aes(x=4.8,y=Group,label=n),inherit.aes=FALSE,hjust=0,size=3.1) +
  annotate("text",x=4.8,y=7.65,label="n",hjust=0,size=3.1) +
  scale_fill_gradient2(low="#4A90E2",mid="white",high="#E84A5F",midpoint=0,limits=c(-2.5,2.5),oob=scales::squish,breaks=-2:2,name=NULL) +
  scale_y_discrete(position="right") + scale_x_discrete(expand=expansion(add=c(.5,1.25))) +
  guides(fill=guide_colorbar(direction="horizontal",barwidth=grid::unit(2.8,"cm"),barheight=grid::unit(.25,"cm"))) +
  labs(title=expression(PERK^"-/-"),x=NULL,y=NULL) + coord_cartesian(clip="off") + theme_minimal(base_size=10) +
  theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1),legend.position="top",plot.title=element_text(hjust=.5))

# -------------------- F: reconstructed GO biological-process enrichment --------------------
# The original S7F code is unavailable. The default is the literal legend:
# WT Group C; matched KO proteins with finite Heavy FC and P that do not
# meet the significant decrease criteria (FC < -0.58 AND P < 0.05).
# Match accession + gene as in Figure 4k. No missing KO measurements are
# interpreted as evidence of a lack of significant decrease.
wt_C <- classify_plot(df3_cv,"thg") %>% filter(ColorGroup=="C") %>%
  dplyr::select(all_of(ids),Light_FC,Light_p,Heavy_FC,Heavy_p,Total_FC,Total_p,HL_FC)
ko_heavy <- df4_cv %>% dplyr::select(all_of(ids),heavy_thg_vs_con,heavy_thg_vs_con_p) %>%
  dplyr::rename(KO_Heavy_FC=heavy_thg_vs_con,KO_Heavy_P=heavy_thg_vs_con_p)
F_matched <- inner_join(wt_C,ko_heavy,by=ids) %>% mutate(
  Assessable=is.finite(KO_Heavy_FC)&is.finite(KO_Heavy_P),
  KO_significant_decrease=if_else(Assessable,KO_Heavy_FC < -.58 & KO_Heavy_P < .05,NA),
  Selected=Assessable & (if(F_selection=="fc_and_p") !coalesce(KO_significant_decrease,TRUE) else KO_Heavy_P>=.05))
F_input <- filter(F_matched,Selected) %>% mutate(UniProt=sub(";.*","",PG.ProteinAccessions))
F_ids <- unique(F_input$UniProt[!is.na(F_input$UniProt)&nzchar(F_input$UniProt)])
if (!length(F_ids)) stop("S7F: no selected proteins.")
F_mapping <- clusterProfiler::bitr(F_ids,fromType="UNIPROT",toType="ENTREZID",OrgDb=org.Hs.eg.db)
if (!nrow(F_mapping)) stop("S7F: no mapped genes.")
# Same enrichment settings/background as the Figure 4 GO workflow.
F_go <- clusterProfiler::enrichGO(gene=unique(F_mapping$ENTREZID),OrgDb=org.Hs.eg.db,keyType="ENTREZID",
                                 ont="BP",pAdjustMethod="BH",pvalueCutoff=1,qvalueCutoff=1,readable=TRUE)
if (is.null(F_go)) stop("S7F: enrichGO returned no result.")
F_all <- as.data.frame(F_go@result)
ratio_num <- function(x) vapply(strsplit(as.character(x),"/",fixed=TRUE),function(v) as.numeric(v[1])/as.numeric(v[2]),numeric(1))
if (!"FoldEnrichment" %in% names(F_all)) F_all$FoldEnrichment <- ratio_num(F_all$GeneRatio)/ratio_num(F_all$BgRatio)
F_sig <- F_all %>% filter(is.finite(p.adjust),p.adjust<.05,is.finite(FoldEnrichment)) %>% arrange(p.adjust)
F_top <- F_sig %>% slice_head(n=10) %>% mutate(Neg_log10_adjusted_P=-log10(p.adjust))
p_F <- if(nrow(F_top)) {
  ggplot(F_top %>% mutate(Description=factor(Description,levels=rev(unique(Description)))),aes(FoldEnrichment,Description)) +
    geom_point(aes(size=Count,fill=Neg_log10_adjusted_P),shape=21,color="black",alpha=.85) +
    scale_fill_gradient(low="#DFD8EA",high="#49468F",name=expression(-log[10]*"(p.adjust)")) +
    scale_size_continuous(name="Gene Count",range=c(1,6)) + labs(x="Fold enrichment",y=NULL) +
    theme_classic(base_size=10) + theme(axis.text.y=element_text(size=9),legend.position="right")
} else {
  ggplot() + annotate("text",x=0,y=0,label="No GO terms with adjusted P < 0.05") + theme_void()
}
# Compare top terms with the supplied figure. Never substitute reference values.
F_reference <- c("RNA splicing","RNA splicing, via transesterification reactions with bulged adenosine as nucleophile",
                 "mRNA splicing, via spliceosome","nucleocytoplasmic transport","nuclear transport",
                 "RNA splicing, via transesterification reactions","RNA localization","nucleic acid transport",
                 "RNA transport","establishment of RNA localization")
F_check <- tibble::tibble(Original_term=F_reference,Original_rank=seq_along(F_reference),
                           Reproduced_rank=match(F_reference,F_top$Description)) %>%
  left_join(F_top %>% dplyr::select(Description,Count,FoldEnrichment,p.adjust),by=c("Original_term"="Description"))
if (!identical(as.character(F_top$Description),F_reference)) warning("S7F: GO term order/list differs from reference. Check F_selection and database version; do not treat reconstruction as confirmed.")

# -------------------- Reproduction checks (A-E) --------------------
A_expected <- c(9442,9425,9434,9324,9425,9400,9379,9254,9417,9395,9379,9245)
A_actual <- as.vector(t(as.matrix(coverage_A[,c("DMSO","Tm","Th","Overlap")])))
B_expected <- c(9364,9328,9317,9317,9375,9315,9308,9308)
B_actual <- B_summary %>% arrange(Treatment,Metric) %>% pull(n)
C_expected <- c(9324,9254,9245,9245)
E_expected <- c(169,36,58,209,25,86,8719)
E_actual <- E_summary$n[match(c("A","B","C","D","E","F","NS"),as.character(E_summary$ColorGroup))]
checks <- bind_rows(
  tibble::tibble(Panel="A",Item=paste(rep(coverage_levels,each=4),rep(c("DMSO","Tm","Th","Overlap"),3)),Reference=A_expected,Actual=A_actual),
  tibble::tibble(Panel="B",Item=paste(rep(c("Tm","Th"),each=4),rep(unname(metric_labels),2)),Reference=B_expected,Actual=B_actual),
  tibble::tibble(Panel="C",Item=unname(metric_labels),Reference=C_expected,Actual=C_summary$n),
  tibble::tibble(Panel="C",Item=paste(unname(metric_labels),"R squared (3 decimal places)"),Reference=c(.425,.700,.576,.670),Actual=round(C_summary$R_squared,3)),
  tibble::tibble(Panel="D",Item=c("n","Pearson r (2 decimal places)"),Reference=c(9308,.42),Actual=c(nrow(D_data),round(r_D,2))),
  tibble::tibble(Panel="E",Item=c("A","B","C","D","E","F","NS"),Reference=E_expected,Actual=E_actual)
) %>% mutate(Matches=abs(Reference-Actual)<1e-8)
print(checks,n=Inf)
if(any(!checks$Matches,na.rm=TRUE)) warning("Some reference labels differ from calculated data; see reproduction check CSV. Actual data are preserved.")

# -------------------- Export PDF panels and combined figure --------------------
plots <- list(A=p_A,B=p_B,C=p_C,D=p_D,E=p_E,F=p_F)
size <- list(A=c(9,2.6),B=c(11,5),C=c(11,3),D=c(5.4,3.7),E=c(3.0,3.7),F=c(6.5,3.7))
for (k in names(plots)) ggsave(file.path(output_dir,paste0("Figure S7",k,".pdf")),plots[[k]],width=size[[k]][1],height=size[[k]][2],device=grDevices::pdf,useDingbats=FALSE)
tag_panel <- function(p, tag) wrap_elements(full=p) + labs(tag=tag) + theme(plot.tag=element_text(face="bold",size=16))
p_all <- tag_panel(p_A,"A") / tag_panel(p_B,"B") / tag_panel(p_C,"C") /
  ((tag_panel(p_D,"D")|tag_panel(p_E,"E")|tag_panel(p_F,"F"))+plot_layout(widths=c(1.15,.7,1.45))) +
  plot_layout(heights=c(1.1,2,1.3,1.7))
# The separate panels are intended for the final manuscript assembly.
ggsave(file.path(output_dir,"Figure S7.pdf"),p_all,width=13,height=14,device=grDevices::pdf,useDingbats=FALSE)

# -------------------- Source Data workbook: one sheet per panel --------------------
wb <- createWorkbook()
head_style <- createStyle(textDecoration="bold")
add_panel <- function(k,description) {
  sheet <- paste0("Fig. S7",tolower(k)); addWorksheet(wb,sheet)
  writeData(wb,sheet,description,startRow=1,colNames=FALSE); sheet
}
put_table <- function(sheet,data,startRow=3,startCol=1) {
  writeData(wb,sheet,as.data.frame(data),startRow=startRow,startCol=startCol,headerStyle=head_style,keepNA=FALSE)
  invisible(startRow+nrow(data)+3)
}
# Wide, independently padded columns for distributions; no implied pairing.
wide_vectors <- function(vectors) {
  n <- max(lengths(vectors)); as.data.frame(lapply(vectors,function(x) {length(x)<-n;x}),check.names=FALSE)
}
s <- add_panel("A","Protein-group counts in three replicates per condition and overlap across all three conditions; uncorrected data.")
put_table(s,coverage_A)
s <- add_panel("B","All finite protein-level log2 fold changes for Tm and Th versus DMSO, with medians and sample sizes. Columns are independent distributions, not paired rows.")
r <- put_table(s,B_summary)
v <- list(); for(tr in c("Tm","Th")) for(m in metrics) v[[paste(tr,metric_labels[[m]],sep=" | ")]] <- B_long$log2FC[B_long$Treatment==tr & B_long$Metric==metric_labels[[m]]]
put_table(s,wide_vectors(v),r)
s <- add_panel("C","Paired protein-level Tm/DMSO and Th/DMSO log2FC; two-sided regression slope P values (unadjusted), including points outside displayed axes.")
r <- put_table(s,C_summary); col <- 1L
for(m in metrics) { d <- C_data[[m]]; names(d) <- paste(metric_labels[[m]],names(d),sep=" | "); put_table(s,d,r,col); col <- col+ncol(d)+1L }
s <- add_panel("D","H+L and H/L log2FC in PERK-knockout cells, final Figure 4 A-F/NS grouping, all tested values and unadjusted two-sided Pearson correlation.")
r <- put_table(s,D_stats); put_table(s,D_data,r)
s <- add_panel("E","Median protein-group log2FC per group, group size and all underlying protein-level values; same classification as S7D.")
r <- put_table(s,E_summary); put_table(s,D_data %>% dplyr::select(PG.ProteinAccessions,PG.Genes,ColorGroup,Light_FC,Heavy_FC,Total_FC,HL_FC),r)
s <- add_panel("F",paste0("Reconstructed GO enrichment for WT Group C proteins without a significant Heavy decrease in PERK knockout; selection = ",F_selection,"; hypergeometric test, BH adjustment, default annotated human background. Original analysis not yet confirmed."))
r <- put_table(s,F_top); r <- put_table(s,F_input,r); put_table(s,F_mapping,r)
saveWorkbook(wb,file.path(output_dir,"Figure S7 Source Data.xlsx"),overwrite=TRUE)
write.csv(checks,file.path(output_dir,"S7 A-E reproduction check.csv"),row.names=FALSE)
write.csv(F_check,file.path(output_dir,"S7F reproduction check.csv"),row.names=FALSE)
write.csv(F_all,file.path(output_dir,"S7F GO all results.csv"),row.names=FALSE)
write.csv(F_matched,file.path(output_dir,"S7F WT group C matched audit.csv"),row.names=FALSE)
write.csv(F_mapping,file.path(output_dir,"S7F UniProt Entrez mapping.csv"),row.names=FALSE)
writeLines(as.character(F_go@universe),file.path(output_dir,"S7F GO background Entrez IDs.txt"))
writeLines(c(paste("Selection:",F_selection),paste("WT group C:",nrow(wt_C)),paste("Matched:",nrow(F_matched)),paste("Assessable:",sum(F_matched$Assessable)),paste("Selected:",nrow(F_input)),paste("Mapped unique Entrez genes:",length(unique(F_mapping$ENTREZID))),"F is reconstructed; compare with original figure before submission."),file.path(output_dir,"S7F selection audit.txt"))
writeLines(capture.output(sessionInfo()),file.path(output_dir,"Figure S7 sessionInfo.txt"))
message("Finished: ",normalizePath(output_dir))
