# Supplementary Figure S9. Regulation of ER protein synthesis and clearance.
# Reconstructed from All code for suppplementary.R (former Figure S6 ER section).
# A, B, E preserve the original analysis; C extends B to PERK-/-.
# D uses WT-up enrichment (S9B) for all three terms, as requested.
# Run from the R Project directory. Adjust paths below as needed.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readxl)
  library(patchwork)
  library(openxlsx)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
})

# -------------------- Input and output settings --------------------
wt_file <- "df3_cv.csv"
ko_file <- "df4_cv.csv"
audit_dir <- "Figure4 audit"
audit_zip <- "Figure4 audit.zip"
er_file <- file.path("CC", "ER.xlsx")
output_dir <- "Figure S9 updated outputs"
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
if (!file.exists(er_file) && file.exists("ER.xlsx")) er_file <- "ER.xlsx"
if (!file.exists(er_file)) stop("Missing original ER annotation file: ", er_file)
ER <- readxl::read_excel(er_file)
stopifnot("Entry" %in% names(ER))
required_cols <- c("PG.ProteinAccessions", "PG.Genes", "light_thg_vs_con",
                   "heavy_thg_vs_con", "total_thg_vs_con", "total_thg_vs_con_p", "HL_thg_vs_con")
stopifnot(all(required_cols %in% names(df3_cv)), all(required_cols %in% names(df4_cv)))
# Exact accession-group matching, as in the original code. Do not use corrected light values.
ER_WT <- df3_cv %>% filter(PG.ProteinAccessions %in% ER$Entry)
ER_730 <- df4_cv %>% filter(PG.ProteinAccessions %in% ER$Entry)
db <- org.Hs.eg.db::org.Hs.eg.db

# -------------------- S9A: ER protein scatter/bubble plots --------------------
hl_levels <- c("H/L < -5", "-5 <= H/L < -2.5", "-2.5 <= H/L < 0", "H/L >= 0")
# The original figure contains only the last three bins. Map shapes explicitly.
shape_values <- setNames(c(18, 15, 16, 17), hl_levels)
make_A_data <- function(dat) {
  dat %>%
    dplyr::select(all_of(required_cols)) %>%
    filter(is.finite(HL_thg_vs_con), is.finite(heavy_thg_vs_con), is.finite(light_thg_vs_con)) %>%
    mutate(HL_bin = cut(HL_thg_vs_con, breaks = c(-Inf,-5,-2.5,0,Inf),
                        labels = hl_levels, right = FALSE),
           Total_group = case_when(total_thg_vs_con > .58 & total_thg_vs_con_p < .05 ~ "Up",
                                   total_thg_vs_con < -.58 & total_thg_vs_con_p < .05 ~ "Down",
                                   TRUE ~ "Not sig"),
           draw_order = if_else(Total_group == "Not sig", 1L, 2L),
           Inside_original_axis_limits = between(heavy_thg_vs_con,-2.4,3.3) &
             between(light_thg_vs_con,-2,6)) %>% arrange(draw_order)
}
A_WT <- make_A_data(ER_WT)
A_KO <- make_A_data(ER_730)
plot_A <- function(dat, title) {
  ggplot(dat, aes(heavy_thg_vs_con, light_thg_vs_con)) +
    geom_point(aes(shape = HL_bin, color = Total_group), size = 2.5, alpha = .8) +
    scale_shape_manual(values = shape_values, name = NULL) +
    scale_color_manual(values = c(Up = "#C07161", Down = "#B9A8D1", `Not sig` = "grey80"), name = "Total") +
    scale_x_continuous(limits = c(-2.4,3.3)) +
    scale_y_continuous(limits = c(-2,6), breaks = c(-2,0,2,4)) +
    labs(title = title, x = expression("Heavy log"[2]*"(Th/DMSO)"),
         y = expression(log[2]*"(Light Th/DMSO)")) +
    guides(shape = guide_legend(order = 1, nrow = 1), color = guide_legend(order = 2, nrow = 1)) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA),
          axis.line = element_line(color = "black"), axis.text = element_text(size = 9, color = "black"),
          legend.position = "top", legend.direction = "horizontal", legend.text = element_text(size = 7),
          legend.key.width = grid::unit(.25,"cm"), legend.spacing.x = grid::unit(.04,"cm"),
          plot.title = element_text(face = "bold", hjust = .5))
}
p_A_WT <- plot_A(A_WT, "WT")
p_A_KO <- plot_A(A_KO, expression(PERK^"-/-"))
p_A <- p_A_WT | p_A_KO

# -------------------- S9B/C/E: GO biological process enrichment --------------------
# The original code uses the first accession, all GO-BP annotated genes as the
# default background, and BH adjustment. No extra Heavy-channel filter is applied.
select_input <- function(dat, direction) {
  dat %>% filter(is.finite(total_thg_vs_con), is.finite(total_thg_vs_con_p),
                 direction * total_thg_vs_con > .58, total_thg_vs_con_p < .05) %>%
    dplyr::select(all_of(required_cols))
}
B_input <- select_input(ER_WT, 1)
C_input <- select_input(ER_730, 1)
E_input <- select_input(ER_WT, -1)
ratio_value <- function(x) vapply(strsplit(as.character(x), "/", fixed = TRUE),
                                  function(v) as.numeric(v[1])/as.numeric(v[2]), numeric(1))
run_go <- function(dat, panel) {
  ids <- sub(";.*", "", dat$PG.ProteinAccessions)
  id_map <- clusterProfiler::bitr(ids, fromType = "UNIPROT", toType = "ENTREZID", OrgDb = db)
  if (!nrow(id_map)) stop("No mapped genes for S9", panel)
  res <- clusterProfiler::enrichGO(gene = id_map$ENTREZID, OrgDb = db, ont = "BP",
                                    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                                    readable = TRUE)
  if (is.null(res)) stop("No GO enrichment results for S9", panel)
  full <- as.data.frame(res@result)
  if (!"FoldEnrichment" %in% names(full)) {
    full$FoldEnrichment <- ratio_value(full$GeneRatio)/ratio_value(full$BgRatio)
  }
  sig <- full %>% filter(p.adjust < .05) %>% arrange(p.adjust)
  top <- sig %>% slice_head(n = 10) %>%
    mutate(log_p = -log10(p.adjust), Description = factor(Description, levels = rev(unique(Description))))
  write.csv(dat, file.path(output_dir, paste0("S9",panel," GO input proteins.csv")), row.names = FALSE)
  write.csv(id_map, file.path(output_dir,paste0("S9",panel," UniProt Entrez mapping.csv")),row.names = FALSE)
  write.csv(full, file.path(output_dir,paste0("S9",panel," GO all results.csv")),row.names = FALSE)
  writeLines(as.character(res@universe), file.path(output_dir,paste0("S9",panel," GO background Entrez IDs.txt")))
  list(top=top, sig=sig, full=full, mapping=id_map)
}
B_go <- run_go(B_input,"B")
C_go <- run_go(C_input,"C")
E_go <- run_go(E_input,"E")
plot_go <- function(top,title,low,high,xlim,breaks) {
  # Match the original viewing range; extend it only if needed to retain a top term.
  if (nrow(top)) xlim <- range(c(xlim, top$FoldEnrichment), na.rm=TRUE)
  ggplot(top,aes(FoldEnrichment,Description,size=Count)) +
    geom_point(aes(fill=log_p),shape=21,color="black",alpha=.8) +
    scale_fill_gradient(low=low,high=high,name="-log10(p.adjust)") +
    scale_size_continuous(name="Gene Count") +
    scale_x_continuous(breaks=breaks) + coord_cartesian(xlim=xlim) +
    labs(title=title,x="Fold Enrichment",y=NULL) + theme_minimal(base_size=11) +
    theme(panel.grid=element_blank(),axis.ticks=element_line(color="black"),
          axis.line=element_line(color="black"),axis.text=element_text(color="black"),
          plot.title=element_text(face="bold",hjust=.5),
          legend.title=element_text(size=9),legend.text=element_text(size=9))
}
p_B <- plot_go(B_go$top,"WT","#e8c7bf","#8F3E31",c(5,65),c(20,40,60))
p_C <- plot_go(C_go$top,expression(PERK^"-/-"),"#e8c7bf","#8F3E31",c(5,65),c(20,40,60))
p_E <- plot_go(E_go$top,"WT","#e3dbef","#7E68A8",c(5,70),c(20,40,60))

# -------------------- S9D: three GO-term heatmaps --------------------
# All three heatmaps use the WT-up enrichment from S9B.
# Reference gene lists are audit targets, not selection inputs.
# D1 is newly clustered; D2 and D3 retain the original row order.
D_specs <- list(
  list(id="GO:0034976", title="Response to endoplasmic reticulum stress", source="B",
       cluster_rows=TRUE, expected=strsplit("THBS1 HSPA5 PDIA4 HSP90B1 ATP2A2 PDIA3 MAN1A1 MANF UFM1 PDIA6 SYVN1 UBXN4 CCDC47 DDRGK1 SELENOS SDF2L1 FAM8A1 SEL1L TMCO1 UBE2J1 HYOU1"," ")[[1]]),
  list(id="GO:0036503", title="ERAD pathway", source="B",
       expected=strsplit("HSPA5 MAN1A1 FAM8A1 UBXN4 CCDC47 SEL1L SELENOS SDF2L1 SYVN1 HSP90B1 UBE2J1"," ")[[1]]),
  list(id="GO:0006457", title="Protein folding", source="B",
       expected=strsplit("HSPA5 HYOU1 SIL1 CCDC47 HSPBP1 PDIA4 SDF2L1 DNAJC25 HSPA13 DNAJB11 DNAJC1 PDIA6 HSP90B1 PDIA3"," ")[[1]])
)
# Preserve the original exact gene-symbol join and first-match logic. Missing values
# remain NA (grey in the heatmap), not zero or imputed. Record ambiguous matches.
heatmap_wt <- ER_WT %>% dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
  dplyr::rename(Heavy_WT=heavy_thg_vs_con, Light_WT=light_thg_vs_con)
heatmap_ko <- ER_730 %>% dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
  dplyr::rename(Heavy_PERK=heavy_thg_vs_con, Light_PERK=light_thg_vs_con)
heatmap_joined <- full_join(heatmap_wt,heatmap_ko,by="PG.Genes",relationship="many-to-many")
D_duplicates <- heatmap_joined %>% count(PG.Genes,name="n_joined") %>% filter(n_joined>1)
write.csv(D_duplicates,file.path(output_dir,"S9D duplicate gene labels audit.csv"),row.names=FALSE)
heatmap_joined <- heatmap_joined %>% distinct(PG.Genes,.keep_all=TRUE)
heatmap_cols <- c("Heavy_WT","Heavy_PERK","Light_WT","Light_PERK")
make_D <- function(spec) {
  go <- B_go
  term <- go$sig %>% filter(ID==spec$id)
  if (!nrow(term)) warning("S9D: term not significant or absent: ",spec$id)
  genes <- unique(unlist(strsplit(as.character(term$geneID),"/",fixed=TRUE)))
  vals <- heatmap_joined %>% filter(PG.Genes %in% genes) %>%
    dplyr::select(PG.Genes,all_of(heatmap_cols))
  actual <- as.character(vals$PG.Genes)
  order <- c(intersect(spec$expected,actual),setdiff(actual,spec$expected))
  # Recluster only the corrected heatmap using the original pheatmap defaults:
  # Euclidean distance and complete linkage. Retain raw values for export.
  if (isTRUE(spec$cluster_rows) && nrow(vals) > 1L) {
    mat <- as.matrix(vals[,heatmap_cols,drop=FALSE])
    distances <- stats::dist(mat, method="euclidean")
    if (all(is.finite(distances))) {
      order <- as.character(vals$PG.Genes[stats::hclust(distances,method="complete")$order])
    } else {
      warning("Non-finite row distances; using gene-name order for ",spec$id)
      order <- sort(actual)
    }
  }
  vals <- vals[match(order,vals$PG.Genes),,drop=FALSE]
  check <- tibble(GO_ID=spec$id, Source_panel=spec$source, Gene=union(spec$expected,actual)) %>%
    mutate(In_reference=Gene %in% spec$expected, In_reconstructed=Gene %in% actual,
           Match=In_reference==In_reconstructed)
  if (!setequal(actual,spec$expected)) warning("S9D gene list differs from expected membership for ",spec$id,
                                               ". See S9D reproduction check.csv.")
  if (!nrow(vals)) {
    p <- ggplot() + labs(title=spec$title,subtitle="No matched genes from enrichment") + theme_void()
  } else {
    long <- vals %>% pivot_longer(all_of(heatmap_cols),names_to="Channel",values_to="log2FC") %>%
      mutate(PG.Genes=factor(PG.Genes,levels=rev(order)), Channel=factor(Channel,levels=heatmap_cols))
    p <- ggplot(long,aes(Channel,PG.Genes,fill=log2FC)) + geom_tile() +
      scale_fill_gradient2(low="#B9A8D1",mid="white",high="#C07161",midpoint=0,
                           limits=c(-2,2),breaks=-2:2,oob=scales::squish,na.value="grey85",name="log2FC") +
      scale_x_discrete(labels=c("Heavy_WT","Heavy_PERK-/-","Light_WT","Light_PERK-/-"),expand=c(0,0)) +
      scale_y_discrete(position="right",expand=c(0,0)) +
      labs(title=spec$title,x=NULL,y=NULL) + theme_minimal(base_size=10) +
      theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1,color="black",size=8),
            axis.text.y=element_text(color="black",size=8),plot.title=element_text(face="bold",hjust=.5,size=10))
  }
  list(plot=p, data=vals,check=check,term=term)
}
D_results <- lapply(D_specs,make_D)
p_D <- wrap_plots(lapply(D_results, function(x)x$plot),nrow=1,guides="collect") & theme(legend.position="right")
D_check <- bind_rows(lapply(D_results,function(x)x$check))
write.csv(D_check,file.path(output_dir,"S9D reproduction check.csv"),row.names=FALSE)

# -------------------- Reproduction checks --------------------
# Expected values are audit targets, not input to the statistics.
input_counts <- tibble(Panel=c("B","C","E"), Reference_input_n=c(120L,79L,49L),
                      Actual_input_n=c(nrow(B_input),nrow(C_input),nrow(E_input))) %>%
  mutate(Match=Reference_input_n==Actual_input_n)
write.csv(input_counts,file.path(output_dir,"S9 GO input counts.csv"),row.names=FALSE)
A_check <- tibble(Genotype=c("WT","PERK-/-"),Reference_n=c(818L,848L),
                  Actual_n=c(nrow(A_WT),nrow(A_KO)),
                  Points_inside_original_limits=c(sum(A_WT$Inside_original_axis_limits),sum(A_KO$Inside_original_axis_limits))) %>%
  mutate(Match=Reference_n==Actual_n)
write.csv(A_check,file.path(output_dir,"S9A reproduction check.csv"),row.names=FALSE)
B_expected <- c("response to endoplasmic reticulum stress","ERAD pathway","protein folding",
                "establishment of protein localization to membrane","protein targeting to membrane",
                "endoplasmic reticulum to Golgi vesicle-mediated transport","COPII-coated vesicle budding",
                "ER overload response","ER-nucleus signaling pathway","protein localization to endoplasmic reticulum")
C_expected <- c("response to endoplasmic reticulum stress","regulation of response to endoplasmic reticulum stress",
                "negative regulation of response to endoplasmic reticulum stress","ERAD pathway",
                "response to topologically incorrect protein","retrograde protein transport, ER to cytosol",
                "endoplasmic reticulum to cytosol transport","protein folding",
                "intrinsic apoptotic signaling pathway in response to endoplasmic reticulum stress",
                "extracellular matrix organization")
E_expected <- c("sterol metabolic process","steroid metabolic process","cholesterol metabolic process",
                "secondary alcohol metabolic process","regulation of amyloid-beta clearance",
                "phospholipid biosynthetic process","sterol biosynthetic process","phospholipid metabolic process",
                "positive regulation of protein transport","regulation of response to endoplasmic reticulum stress")
normalize_term <- function(x) tolower(trimws(gsub("[–−]","-",as.character(x))))
check_go <- function(top,expected,panel) {
  actual <- as.character(top$Description)
  keys <- union(normalize_term(expected),normalize_term(actual))
  tibble(Panel=panel,Term=keys,Expected_rank=match(keys,normalize_term(expected)),
         Observed_rank=match(keys,normalize_term(actual))) %>%
    mutate(Present_in_both=!is.na(Expected_rank)&!is.na(Observed_rank)) %>%
    left_join(top %>% transmute(Term=normalize_term(Description),FoldEnrichment,Count,BH_adjusted_P=p.adjust),by="Term")
}
GO_check <- bind_rows(check_go(B_go$top,B_expected,"B"),check_go(C_go$top,C_expected,"C"),check_go(E_go$top,E_expected,"E"))
write.csv(GO_check,file.path(output_dir,"S9 BCE reproduction check.csv"),row.names=FALSE)
if (!all(input_counts$Match) || !all(A_check$Match)) warning("S9 input or scatter counts differ from the audit data.")
if (!all(GO_check$Present_in_both)) warning("S9 GO terms differ from the reference figure. Check the saved database versions and inputs.")

# -------------------- PDF outputs --------------------
plots <- list(A=p_A,B=p_B,C=p_C,D=p_D,E=p_E)
sizes <- list(A=c(13,3.2),B=c(7,4),C=c(7.5,4),D=c(13,5),E=c(7,4))
for (nm in names(plots)) {
  ggsave(file.path(output_dir,paste0("Figure S9",nm,".pdf")),plots[[nm]],
         width=sizes[[nm]][1],height=sizes[[nm]][2],units="in",device="pdf")
}
# Wrap nested panels so tags apply to the five actual figure panels, not subplots.
combined <- (wrap_elements(full=p_A) / (p_B | p_C) / wrap_elements(full=p_D) /
               (p_E | plot_spacer())) + plot_layout(heights=c(1,1.45,1.8,1.45)) +
  plot_annotation(tag_levels="A")
ggsave(file.path(output_dir,"Figure S9.pdf"),combined,width=14,height=17,device="pdf")

# -------------------- Source Data workbook --------------------
# One sheet per panel; description in row 1, blank row 2, headers in row 3.
# All numerical data are unrounded. Heatmap colors alone are clipped at +/-2.
wb <- openxlsx::createWorkbook()
add_panel <- function(panel,description) {
  sh <- paste0("Fig. S9",tolower(panel))
  openxlsx::addWorksheet(wb,sh)
  openxlsx::writeData(wb,sh,description,startRow=1,colNames=FALSE)
  sh
}
write_block <- function(sh,dat,row=3L,col=1L) {
  openxlsx::writeData(wb,sh,as.data.frame(dat),startRow=row,startCol=col,keepNA=FALSE)
}
A_table <- function(d) d %>% dplyr::select(PG.ProteinAccessions,PG.Genes,
  Heavy_log2FC=heavy_thg_vs_con,Light_log2FC=light_thg_vs_con,H_plus_L_log2FC=total_thg_vs_con,
  H_plus_L_P=total_thg_vs_con_p,H_L_log2FC=HL_thg_vs_con,HL_bin,Total_group,Inside_original_axis_limits)
sh <- add_panel("A","ER protein groups in WT (left) and PERK-/- (right): Th/DMSO log2 fold changes, H/L shape bins, H+L significance classes, and display-range flag. All eligible pairs are included, even those outside the original plot limits.")
aw <- A_table(A_WT); ak <- A_table(A_KO)
names(aw) <- paste0("WT | ",names(aw)); names(ak) <- paste0("PERK-/- | ",names(ak))
write_block(sh,aw); write_block(sh,ak,col=ncol(aw)+2L)
go_table <- function(x) x %>% transmute(GO_ID=ID,Term=as.character(Description),FoldEnrichment,
                                        Gene_count=Count,GeneRatio,BgRatio,P_value=pvalue,BH_adjusted_P=p.adjust,
                                        `-log10(adjusted P)`=log_p,Enriched_genes=geneID)
sh <- add_panel("B","Top significant GO biological processes for WT ER protein groups with H+L log2FC > 0.58 and P < 0.05; hypergeometric enrichment, BH correction.")
write_block(sh,go_table(B_go$top))
sh <- add_panel("C","Top significant GO biological processes for PERK-/- ER protein groups with H+L log2FC > 0.58 and P < 0.05; hypergeometric enrichment, BH correction.")
write_block(sh,go_table(C_go$top))
sh <- add_panel("D","Heavy and light log2(Th/DMSO) per gene for the three GO-term heatmaps. All three terms are from WT-up enrichment (S9B). Blank values are missing; colors are clipped at +/-2, raw values are retained.")
for(i in seq_along(D_results)) {
  tab <- D_results[[i]]$data
  names(tab) <- paste0(D_specs[[i]]$id," | ",names(tab))
  write_block(sh,tab,col=1L+(i-1L)*6L)
}
sh <- add_panel("E","Top significant GO biological processes for WT ER protein groups with H+L log2FC < -0.58 and P < 0.05; hypergeometric enrichment, BH correction.")
write_block(sh,go_table(E_go$top))
openxlsx::saveWorkbook(wb,file.path(output_dir,"Figure S9 Source Data.xlsx"),overwrite=TRUE)

capture.output(sessionInfo(),file=file.path(output_dir,"Figure S9 sessionInfo.txt"))
capture.output({
  for(pkg in c("AnnotationDbi","org.Hs.eg.db","clusterProfiler","GO.db")) {
    cat("\n",pkg," version ",as.character(packageVersion(pkg)),"\n",sep="")
    print(citation(pkg))
  }
  print(AnnotationDbi::metadata(db))
  print(AnnotationDbi::metadata(GO.db::GO.db))
  cat("\nOriginal UniProt ER compartment annotation: ",er_file,"\n",sep="")
  print(tools::md5sum(er_file))
},file=file.path(output_dir,"S9 database versions and citations.txt"))
print(A_check);print(input_counts);print(GO_check);print(D_check %>% count(GO_ID,Match))
if (interactive()) print(combined)
message("Results saved to: ",output_dir)
