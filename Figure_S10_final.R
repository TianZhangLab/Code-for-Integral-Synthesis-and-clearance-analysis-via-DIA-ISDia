# Figure S10: ISDia manuscript revision. Run in the repository directory.
# A/B: archived model effects (not refitted); C: original 1012_VCP.R calculation.
# D: original Fig. 6.R normalization reconstructed from the KO protein report.
# E: original AlphaFold3 model/rendering must be retained separately.
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(cowplot); library(openxlsx); library(readr); library(ggrepel)
})
complex_file <- "complex_results_Fig6.xlsx"
ko_file <- "20250420_162456_H730_SILAC_IT3.5_combined_Report.tsv"
reich_path <- "A multi-omics analysis reveals the unfolded protein response regulon and stress-induced resistance to folate-based_Supplementary Data 3.xlsx"
gonen_path <- "Gonen_2019_TableS5.xlsx"
out_dir <- "Figure S10 outputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(complex_file), file.exists(ko_file))
complex_data <- read_excel(complex_file, sheet = "Complex Th intensity results")
# Retain the original q-values and standard errors; test families are the full table.
make_effect_data <- function(x, y, collapse_single = FALSE) {
  cols <- c("complex_name", "n", paste0(x, c("_effect", "_se", "_pval", "_qval")),
            paste0(y, c("_effect", "_se", "_pval", "_qval")))
  z <- complex_data %>% dplyr::select(all_of(cols)) %>%
    filter(is.finite(.data[[paste0(x,"_effect")]]), is.finite(.data[[paste0(y,"_effect")]]))
  stopifnot(all(is.finite(z[[paste0(x,"_qval")]])), all(is.finite(z[[paste0(y,"_qval")]])))
  sx <- z[[paste0(x,"_qval")]] < 0.05; sy <- z[[paste0(y,"_qval")]] < 0.05
  z$Significance <- if (collapse_single) ifelse(sx & sy, "Both", "None") else
    case_when(sx & sy ~ "Both", sx ~ "WT only", sy ~ "KO only", TRUE ~ "None")
  z
}
a <- make_effect_data("ThLight_WT", "ThLight_KO")
b <- make_effect_data("ThHL_WT", "ThTotal_WT", TRUE)
stopifnot(nrow(a) == 271L, nrow(b) == 271L)
labels_AB <- c("p97/VCP-VIMP-DERL1-DERL2-HRD1-SEL1L complex", "PAM complex", "ubiquitin ligase ERAD-L complex")
plot_effect <- function(d, x, y, xlab, ylab, labels, colors, cap, legend_pos) {
  # Add display columns locally; Source Data retains the original column names.
  d <- d %>% mutate(x = .data[[paste0(x,"_effect")]], y = .data[[paste0(y,"_effect")]],
                     xse = .data[[paste0(x,"_se")]], yse = .data[[paste0(y,"_se")]],
                     Significance = factor(Significance, levels = names(colors)))
  lab <- d %>% filter(complex_name %in% labels) %>%
    mutate(label = ifelse(grepl("^p97/",complex_name), "p97/VCP-VIMP-DERL1-DERL\n2-HRD1-SEL1L complex", complex_name))
  ggplot(d, aes(x,y, color = Significance)) +
    geom_errorbar(aes(ymin=y-yse,ymax=y+yse), width=cap, linewidth=.35, alpha=.75) +
    geom_errorbar(aes(xmin=x-xse,xmax=x+xse), orientation="y", width=cap, linewidth=.35, alpha=.75) +
    geom_point(size=2.6, alpha=.85) +
    geom_abline(slope=1,intercept=0,linetype="dashed",color="grey35") +
    geom_hline(yintercept=0, linewidth=.45, color="black") +
    geom_vline(xintercept=0, linewidth=.45, color="black") +
    ggrepel::geom_text_repel(data=lab,aes(label=label),color="black",size=3.2,
      seed=61, max.overlaps=Inf, min.segment.length=0, segment.color="grey45", show.legend=FALSE) +
    scale_color_manual(values=colors,drop=FALSE) +
    labs(x=xlab,y=ylab,color="Significance") + theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(), legend.position="inside",
      legend.position.inside=legend_pos,legend.background=element_rect(fill="white",color=NA),
      legend.title=element_text(size=9),legend.text=element_text(size=9))
}
p_A <- plot_effect(a,"ThLight_WT","ThLight_KO","Th Light Effect in WT",
  expression("Th Light Effect in PERK"^"-/-"), c(labels_AB,"Spliceosome-Sm"),
  c(None="#B09C85",Both="orange",`KO only`="#00A087",`WT only`="#4DBBD5"), .025,c(.84,.70))
p_B <- plot_effect(b,"ThHL_WT","ThTotal_WT","Th H/L WT Effect","Th H+L WT Effect", labels_AB,
  c(None="grey55",Both="orange"), .018,c(.16,.80))
# Match the manuscript's displayed x-axis range, without excluding data from analysis.
p_B <- p_B + coord_cartesian(xlim=c(-.5,.5)) + scale_x_continuous(breaks=seq(-.5,.5,.25))
# A/B data checks: each q-value family is recalculated using all valid entries.
bh_check <- function(prefix) {
  p <- complex_data[[paste0(prefix,"_pval")]]; q <- complex_data[[paste0(prefix,"_qval")]]
  ok <- is.finite(p) & is.finite(q)
  data.frame(Metric=prefix,n_tests=sum(ok),Max_difference=max(abs(p.adjust(p[ok],"BH")-q[ok])))
}
write_csv(bind_rows(lapply(c("ThLight_WT","ThLight_KO","ThHL_WT","ThTotal_WT"),bh_check)),file.path(out_dir,"S10AB BH check.csv"))
write_csv(bind_rows(count(a,Significance,name="Count") %>% mutate(Panel="A"),
                    count(b,Significance,name="Count") %>% mutate(Panel="B")),file.path(out_dir,"S10AB counts.csv"))
# Panel D: protein group intensities. Exact accession token matching avoids false matches.
accessions <- c("A0A7P0T8A3","P55072","Q9BUN8","Q86TM6","Q9BQE4","Q9GZP9","Q9UBV2")
raw_ko <- read.delim(ko_file,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("NA","NaN",""))
find_group <- function(id) {
  hit <- vapply(strsplit(raw_ko$PG.ProteinAccessions,";",fixed=TRUE),function(v) id %in% v,logical(1))
  if(sum(hit)!=1L) stop("Expected one protein group for ",id)
  raw_ko[hit,,drop=FALSE]
}
find_col <- function(cond,rep,channel) {
  hit <- grep(paste0("_",cond,rep,"_.*\\.PG\\.MS2Channel",channel,"$"),names(raw_ko),value=TRUE)
  if(length(hit)!=1L) stop("Unexpected sample mapping: ",cond,rep,channel)
  hit
}
d_raw <- bind_rows(lapply(accessions,function(id) {
  r <- find_group(id)
  bind_rows(lapply(c("con","thg"),function(cond) {
    bind_rows(lapply(1:3,function(rep) {
      lcol <- find_col(cond,rep,1); hcol <- find_col(cond,rep,2)
      light <- as.numeric(r[[lcol]]); heavy <- as.numeric(r[[hcol]])
      data.frame(Accession=id,Protein_group=r$PG.ProteinAccessions,Gene=r$PG.Genes,
        Treatment=if(cond=="con") "DMSO" else "Th",Replicate=rep,
        Light=light,Heavy=heavy,Total=light+heavy,Light_report_column=lcol,Heavy_report_column=hcol)
    }))
  }))
}))
d_long <- d_raw %>% pivot_longer(c(Light,Heavy,Total),names_to="Metric",values_to="Intensity") %>%
  mutate(log_intensity=if_else(is.finite(Intensity)&Intensity>0,log2(Intensity),NA_real_)) %>%
  group_by(Accession,Metric) %>% mutate(log2_relative=log_intensity-mean(log_intensity[Treatment=="DMSO"],na.rm=TRUE)) %>% ungroup() %>%
  mutate(Treatment=factor(Treatment,levels=c("DMSO","Th")),
    label=factor(paste0(Gene,"\n(",Accession,")"),levels=unique(paste0(d_raw$Gene,"\n(",d_raw$Accession,")"))))
d_n <- d_long %>% group_by(Accession,Metric,Treatment) %>% summarise(n=sum(is.finite(log2_relative)),.groups="drop")
stopifnot(nrow(d_long)==126L,all(d_n$n==3L))
d_wide <- d_long %>% dplyr::select(Accession,Protein_group,Gene,Replicate,Metric,Treatment,log2_relative) %>%
  pivot_wider(names_from=c(Metric,Treatment),values_from=log2_relative) %>% arrange(match(Accession,accessions),Replicate)
plot_D_row <- function(metric,color,legend_label,top=FALSE,bottom=FALSE) {
  ggplot(filter(d_long,Metric==metric),aes(Treatment,log2_relative,fill=legend_label)) +
    geom_boxplot(width=.65,outlier.shape=NA,linewidth=.4) +
    geom_point(position=position_jitter(width=.075,height=0,seed=61),shape=16,color="black",size=1.6,alpha=.8) +
    facet_wrap(~label,scales="free_y",ncol=7) +
    scale_fill_manual(values=setNames(color,legend_label),name=NULL) + labs(x=NULL,y=NULL) +
    theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),legend.position="right",
      legend.key.size=grid::unit(.35,"cm"),strip.text=if(top) element_text(size=10) else element_blank(),
      axis.text.x=if(bottom) element_text(size=10) else element_blank(),
      plot.margin=margin(3,4,3,4))
}
p_D_rows <- plot_grid(plot_D_row("Total","#5e4c5f","H+L",top=TRUE),
                      plot_D_row("Heavy","#999999","Heavy"),
                      plot_D_row("Light","#ffbb6f","Light",bottom=TRUE),ncol=1,align="v")
p_D <- ggdraw() + draw_plot(p_D_rows,x=.035,width=.965,y=0,height=.95) +
  draw_label(expression("PERK"^"-/-"),x=.5,y=.98,fontface="bold",size=12) +
  draw_label(expression(log[2]*" Relative Abundance"),x=.012,y=.49,angle=90,size=11)
write_csv(d_raw,file.path(out_dir,"S10D raw protein intensities.csv")); write_csv(d_n,file.path(out_dir,"S10D n.csv"))
save_pdf <- function(p,name,w,h) ggsave(file.path(out_dir,name),p,width=w,height=h,device=grDevices::pdf,useDingbats=FALSE)
save_pdf(p_A,"Figure S10A.pdf",7,5); save_pdf(p_B,"Figure S10B.pdf",7,5); save_pdf(p_D,"Figure S10D.pdf",13,6)
# Panel C is optional until the two original published spreadsheets are present.
# Preserve the original average-rank definition (including ties) and filter/floor.
c_ready <- all(file.exists(c(reich_path,gonen_path)))
if(c_ready) {
# genes of interest, with older aliases (SELENOS = VIMP = SELS)
gene_levels <- c("SYVN1 (HRD1)", "SEL1L", "SELENOS (VIMP)", "HSPA5 (BiP)")
gene_cols   <- c("SYVN1 (HRD1)" = "#D7301F", "SEL1L" = "#2B6CB0",
                 "SELENOS (VIMP)" = "#2E8B57", "HSPA5 (BiP)" = "black")
genes <- tibble(
  label = gene_levels,
  alias = list(c("SYVN1", "HRD1"), c("SEL1L"), c("SELENOS", "VIMP", "SELS"), c("HSPA5"))
) %>% unnest(alias) %>% mutate(alias_up = toupper(alias))

ds_levels <- c("Reich et al.", "Gonen et al.")
pct <- function(x) 100 * rank(x) / length(x)   # percentile among all genes

# ---- Reich: human LN-308, Th 6 h ------------------------------------
MO <- read_excel(reich_path, sheet = 1)
reich <- MO %>%
  filter(gene_type == "protein_coding") %>%
  transmute(symbol = as.character(gene_name),
            log2FC = suppressWarnings(as.numeric(RDE.thaps.6h.log2FoldChange)),
            pvalue = suppressWarnings(as.numeric(RDE.thaps.6h.pvalue))) %>%
  filter(is.finite(log2FC)) %>%
  mutate(percentile = pct(log2FC), dataset = ds_levels[1])

# ---- Gonen: mouse MEF WT, Th 8 h -------------------------------------
Gonen <- read_excel(gonen_path, sheet = "A", skip = 1)
sample_cols <- names(Gonen)[vapply(Gonen, is.numeric, logical(1))]
gonen <- Gonen %>%
  filter(rowMeans(as.matrix(Gonen[sample_cols]), na.rm = TRUE) >= 2) %>%   # authors' filter
  transmute(symbol = as.character(Gene_Id),
            ctrl = pmax(as.numeric(PERK_WT_Control), 4),                    # authors' floor
            tg   = pmax(as.numeric(PERK_WT_Tg8hr),   4)) %>%
  transmute(symbol, log2FC = log2(tg / ctrl), pvalue = NA_real_) %>%
  filter(is.finite(log2FC)) %>%
  mutate(percentile = pct(log2FC), dataset = ds_levels[2])

all_genes <- bind_rows(reich, gonen) %>%
  mutate(dataset = factor(dataset, levels = ds_levels),
         top_percent = 100 - percentile)

# ---- genes of interest -----------------------------------------------
hits <- all_genes %>%
  mutate(alias_up = toupper(symbol)) %>%
  inner_join(genes, by = "alias_up") %>%
  mutate(label = factor(label, levels = gene_levels),
         # original authors' criteria, kept in the table only
         meets_criterion = case_when(
           dataset == ds_levels[1] ~ percentile >= 95 & pvalue < 0.05,   # Reich
           dataset == ds_levels[2] ~ log2FC >= 1),                        # Gonen
         text = sprintf("%+.2f\ntop %.1f%%", log2FC, top_percent)) %>%
  dplyr::select(dataset, label, symbol, log2FC, top_percent, pvalue, meets_criterion, text)

cat("\nRibosome footprint changes:\n")
print(hits %>% transmute(dataset, label, log2FC = round(log2FC, 2),
                         top_percent = round(top_percent, 1), meets_criterion) %>%
        arrange(dataset, label), width = Inf)
write_csv(dplyr::select(hits, -text), file.path(out_dir, "ERAD_RPF_changes_Reich_Gonen.csv"))

base_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        legend.position = "top", axis.text = element_text(colour = "black"))
x_lab <- expression("Ribosome footprints, log"[2]*"(Th/control)")

# =====================================================================
# (1) Rank plot: all genes ordered by fold change; genes of interest marked.
#     Shows log2FC (y) and rank (x) at once.
# =====================================================================
rank_dat <- all_genes %>% arrange(dataset, desc(log2FC))

fig_rank <- ggplot(rank_dat, aes(top_percent, log2FC)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_vline(xintercept = 5, linetype = 3, colour = "grey50") +
  geom_line(colour = "grey55", linewidth = 0.6) +
  geom_point(data = hits, aes(colour = label), size = 3) +
  scale_colour_manual(values = gene_cols, name = NULL) +
  scale_x_continuous(breaks = c(0, 5, 25, 50, 75, 100),
                     labels = function(x) paste0(x, "%")) +
  facet_wrap(~dataset, nrow = 1) +
  labs(x = "Rank among all protein-coding genes (top x%)", y = x_lab) +
  base_theme +
  theme(axis.title = element_text(size = 9),
        axis.text  = element_text(size = 9, colour = "black"))

if (requireNamespace("ggrepel", quietly = TRUE)) {
  fig_rank <- fig_rank +
    ggrepel::geom_text_repel(data = hits, aes(label = text, colour = label),
                             size = 3, nudge_x = 18, direction = "y",
                             segment.colour = "grey60", seed = 61, max.overlaps = Inf, show.legend = FALSE)
}
save_pdf(fig_rank, "Figure S10C.pdf", 9, 4.5)
print(fig_rank)
  # Check the eight annotations against the original manuscript panel.
  expected <- data.frame(dataset=rep(ds_levels,each=4),label=rep(gene_levels,2),
    Expected_log2FC=c(2.61,1.34,1.15,2.94,2.61,1.63,.89,2.40),
    Expected_top_percent=c(.3,2.7,4.2,.1,.3,1.5,8.8,.5))
  check_C <- expected %>% left_join(hits %>% mutate(dataset=as.character(dataset),label=as.character(label)),by=c("dataset","label")) %>%
    mutate(FC_matches=round(log2FC,2)==Expected_log2FC,Rank_matches=round(top_percent,1)==Expected_top_percent)
  write_csv(check_C,file.path(out_dir,"S10C reproduction check.csv"))
  # All ranked genes, including ties/overlapping points, plus highlighted labels.
  c_source <- rank_dat %>% left_join(hits %>% dplyr::select(dataset,symbol,log2FC,top_percent,label),
    by=c("dataset","symbol","log2FC","top_percent")) %>%
    dplyr::select(dataset,symbol,log2FC,top_percent,pvalue,label)
  write_csv(rank_dat,file.path(out_dir,"S10C all ranked genes.csv"))
  if(any(!check_C$FC_matches | !check_C$Rank_matches,na.rm=TRUE) || anyNA(check_C$FC_matches)) warning("S10C annotations differ from original: inspect reproduction check.")
} else {
  warning("S10C not generated: place both external workbooks in the working directory and rerun. A/B/D still exported.")
}
# One sheet per quantitative panel; first row description, second blank, third headers.
wb <- createWorkbook()
add_sheet <- function(sheet,description,data) {
  addWorksheet(wb,sheet); writeData(wb,sheet,description,startRow=1,colNames=FALSE)
  writeData(wb,sheet,data,startRow=3); setColWidths(wb,sheet,cols=seq_len(ncol(data)),widths=21)
}
add_sheet("S10A","Complex-level light-intensity model effects, standard errors, raw and BH-adjusted P values in WT and PERK-/- cells (n = subunits).",a)
add_sheet("S10B","WT complex-level H/L and H+L model effects, standard errors, raw and BH-adjusted P values; Both = both q < 0.05; None = not significant in both (n = subunits).",b)
if(c_ready) add_sheet("S10C","All ranked ribosome-footprint log2 fold changes from Reich and Gonen; top_percent uses the original average-rank calculation; labels identify highlighted genes.",c_source)
add_sheet("S10D","Individual biological replicate log2 relative abundances, centered on the mean log2 DMSO intensity per protein group and metric in PERK-/- cells.",d_wide)
setColWidths(wb,"S10A",1,55); setColWidths(wb,"S10B",1,55)
saveWorkbook(wb,file.path(out_dir,if(c_ready) "Figure S10 Source Data.xlsx" else "Figure S10 Source Data PARTIAL.xlsx"),overwrite=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"Figure S10 sessionInfo.txt"))
writeLines(c("A/B: archived complex_results_Fig6.xlsx; no model refitting.",
 "C: Reich et al. 2020 Supplementary Data 3, GSE129757; Gonen et al. 2019 Table S5 sheet A, GSE118660.",
 "D: original Fig. 6.R normalization; exact accession tokens in KO report; 3 biological replicates per condition.",
 "E: original AlphaFold3 hexamer rendering, corrected accession A0A7P0T8A3. Archive original model coordinates, input sequences, settings and visualization details; not regenerated here."),file.path(out_dir,"S10 data sources and limitations.txt"))
