# Supplementary Figure S8. Regulation of mitochondrial protein synthesis and clearance.
# A, C, D: reconstructed from the final figure/legend and the Figure 5 workflow.
# B: original Gonen ribosome-footprint analysis (1012_Perk gonen riboseq mito.R).
# All comparisons use the original (uncorrected) ISDia intensity columns.
# Run from the R Project directory. Adjust the paths below if needed.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(ggplot2)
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
cc_dir <- "CC"
gonen_path <- "Gonen_2019_TableS5.xlsx"
output_dir <- "Figure S8 outputs"
# Preserve the 12 original UniProt compartment files and the original Gonen workbook.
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
required_cols <- c("PG.ProteinAccessions", "PG.Genes", "light_thg_vs_con",
                   "total_thg_vs_con", "total_thg_vs_con_p")
stopifnot(all(required_cols %in% names(df3_cv)), all(required_cols %in% names(df4_cv)))
if (!file.exists(gonen_path)) stop("Missing Gonen input: ", gonen_path)

cc_levels <- c("Chromatin", "Cytoplasm", "Cytosol", "Peroxisome", "Proteasome",
               "Lysosome", "Nucleus", "PM", "Golgi", "ER", "Mito", "Cytoribosome")
cc_files_s8 <- list.files(cc_dir, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
cc_files_s8 <- cc_files_s8[!grepl("^~\\$", basename(cc_files_s8))]
cc_keys <- tolower(tools::file_path_sans_ext(basename(cc_files_s8)))
if (length(cc_keys) != 12L || !setequal(cc_keys, tolower(cc_levels))) {
  stop("Expected the 12 original UniProt compartment .xlsx files in cc_dir. Found: ",
       paste(basename(cc_files_s8), collapse = ", "))
}
cc_entries <- setNames(lapply(cc_files_s8, function(f) {
  dat <- readxl::read_excel(f)
  if (!"Entry" %in% names(dat)) stop("Missing Entry column in ", f)
  unique(as.character(dat$Entry[!is.na(dat$Entry)]))
}), cc_keys)

# -------------------- S8A: paired Light log2FC by compartment --------------------
# Same accession matching and paired one-tailed t test as Figure 5c (WT > KO).
# Each matched protein group is the statistical unit, not each biological replicate.
wt_light <- df3_cv %>% dplyr::select(PG.ProteinAccessions, WT = light_thg_vs_con)
ko_light <- df4_cv %>% dplyr::select(PG.ProteinAccessions, KO = light_thg_vs_con)
stopifnot(!anyDuplicated(wt_light$PG.ProteinAccessions), !anyDuplicated(ko_light$PG.ProteinAccessions))
paired_light <- inner_join(wt_light, ko_light, by = "PG.ProteinAccessions") %>%
  filter(is.finite(WT), is.finite(KO))
A_pairs <- map_dfr(cc_levels, function(cc) {
  paired_light %>% filter(PG.ProteinAccessions %in% cc_entries[[tolower(cc)]]) %>%
    mutate(Compartment = cc)
}) %>% mutate(Compartment = factor(Compartment, levels = cc_levels))
A_stats <- A_pairs %>% group_by(Compartment) %>% summarise(
  n_pairs = n(), WT_median = median(WT), KO_median = median(KO),
  WT_Q1 = quantile(WT, .25), WT_Q3 = quantile(WT, .75),
  KO_Q1 = quantile(KO, .25), KO_Q3 = quantile(KO, .75),
  P_value = tryCatch(t.test(WT, KO, paired = TRUE, alternative = "greater")$p.value,
                     error = function(e) NA_real_), .groups = "drop") %>%
  mutate(Stars = case_when(is.na(P_value) ~ "ns", P_value <= .001 ~ "***",
                           P_value <= .01 ~ "**", P_value <= .05 ~ "*", TRUE ~ "ns"))
A_long <- A_pairs %>% pivot_longer(c(WT, KO), names_to = "Group", values_to = "log2FC") %>%
  mutate(Group = factor(recode(Group, KO = "PERK-/-"), levels = c("PERK-/-", "WT")))
p_A <- ggplot(A_long, aes(Compartment, log2FC, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = .6, position = position_dodge(.75)) +
  stat_summary(fun = median, geom = "point", shape = 18, size = 2, color = "black",
               position = position_dodge(.75)) +
  geom_text(data = A_stats, aes(x = Compartment, y = 2.1, label = Stars),
            inherit.aes = FALSE, size = 4, color = "black") +
  scale_fill_manual(values = c("WT" = "#009ADE", "PERK-/-" = "#FF1F5B")) +
  coord_cartesian(ylim = c(-2.5, 2.5)) +
  labs(title = "Light", x = NULL, y = expression(log[2]*"(Th/DMSO)"), fill = "Group") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(hjust = .5, face = "bold", size = 13),
        axis.title = element_text(size = 10), axis.text = element_text(size = 9, color = "black"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = .5),
        panel.grid = element_blank())

# -------------------- S8B: original Gonen ribosome-footprint analysis --------------------
wt_ctrl <- "PERK_WT_Control"; wt_tg <- "PERK_WT_Tg8hr"
ko_ctrl <- "PERK_KO_Control"; ko_tg <- "PERK_KO_Tg8hr"
tpm_min <- 2; tpm_floor <- 4; orth_min_support <- 3L

check_cols <- function(x, required, label) {
  miss <- setdiff(required, names(x))
  if (length(miss)) stop(label, " missing columns: ", paste(miss, collapse = ", "),
                         "\nAvailable: ", paste(names(x), collapse = ", "))
}
clean_acc <- function(x) sub("-[0-9]+$", "", trimws(as.character(x)))
for (p in c("AnnotationDbi", "org.Hs.eg.db", "babelgene"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Install package: ", p)

# ---- 1. Gonen footprints ---------------------------------------------
Gonen <- read_excel(gonen_path, sheet = "A", skip = 1)
check_cols(Gonen, c("Gene_Id", wt_ctrl, wt_tg, ko_ctrl, ko_tg), "Gonen")
sample_cols <- names(Gonen)[vapply(Gonen, is.numeric, logical(1))]
keep <- Gonen$Gene_Id[rowMeans(as.matrix(Gonen[sample_cols]), na.rm = TRUE) >= tpm_min]

# ---- 2a. Human annotation and CC map ---------------------------------
db   <- org.Hs.eg.db::org.Hs.eg.db
ids  <- AnnotationDbi::keys(db, keytype = "ENTREZID")
info <- AnnotationDbi::select(db, keys = ids, keytype = "ENTREZID",
                              columns = c("ENSEMBL", "SYMBOL", "GENETYPE"))
prot <- AnnotationDbi::select(db, keys = ids, keytype = "ENTREZID",
                              columns = c("ENSEMBL", "UNIPROT")) %>%
  transmute(human_gene = ENSEMBL, accession = clean_acc(UNIPROT)) %>%
  filter(!is.na(human_gene), !is.na(accession), accession != "") %>% distinct()
human_info <- info %>%
  filter(GENETYPE == "protein-coding", !is.na(ENSEMBL), !is.na(SYMBOL),
         !startsWith(SYMBOL, "MT-")) %>%
  distinct(human_gene = ENSEMBL)
ambiguous <- prot %>% count(accession) %>% filter(n > 1)
protein_map <- prot %>% anti_join(ambiguous, by = "accession") %>%
  semi_join(human_info, by = "human_gene")

cc_files <- cc_files_s8
cc_map <- map_dfr(cc_files, function(f) {
  x <- read_excel(f); check_cols(x, "Entry", basename(f))
  tibble(accession = clean_acc(x$Entry),
         cc = tolower(tools::file_path_sans_ext(basename(f))))
}) %>% inner_join(protein_map, by = "accession") %>% distinct(human_gene, cc)

# ---- 2b. Mouse -> human 1:1 orthologs --------------------------------
bg_f <- babelgene::orthologs(genes = unique(na.omit(as.character(Gonen$Gene_Id))),
                             species = "mouse", human = FALSE, min_support = 1, top = FALSE)
bg_r <- babelgene::orthologs(genes = unique(na.omit(bg_f$human_ensembl)),
                             species = "mouse", human = TRUE, min_support = 1, top = FALSE)
bg <- bind_rows(bg_f, bg_r) %>% distinct()
pairs <- bg %>% filter(!is.na(human_entrez), !is.na(entrez)) %>% distinct(human_entrez, entrez)
orth <- bg %>%
  left_join(count(pairs, entrez, name = "n_h"), by = "entrez") %>%
  left_join(count(pairs, human_entrez, name = "n_m"), by = "human_entrez") %>%
  filter(n_h == 1, n_m == 1, support_n >= orth_min_support,
         !is.na(human_ensembl), human_ensembl != "", !is.na(symbol), symbol != "") %>%
  distinct(mouse_symbol = symbol, human_gene = human_ensembl, mouse_gene = ensembl) %>%
  group_by(mouse_symbol) %>% filter(n_distinct(human_gene) == 1) %>% ungroup() %>%
  group_by(human_gene)   %>% filter(n_distinct(mouse_gene) == 1) %>% ungroup() %>%
  distinct(mouse_symbol, human_gene) %>% semi_join(human_info, by = "human_gene")

# ---- 3. log2FC per genotype, centred ---------------------------------
perk_raw <- Gonen %>%
  transmute(mouse_symbol = as.character(Gene_Id),
            wt_c = .data[[wt_ctrl]], wt_t = .data[[wt_tg]],
            ko_c = .data[[ko_ctrl]], ko_t = .data[[ko_tg]]) %>%
  filter(mouse_symbol %in% keep) %>%
  inner_join(orth, by = "mouse_symbol") %>%
  mutate(across(c(wt_c, wt_t, ko_c, ko_t), ~ pmax(as.numeric(.x), tpm_floor))) %>%
  transmute(human_gene, WT = log2(wt_t / wt_c), KO = log2(ko_t / ko_c)) %>%
  filter(is.finite(WT), is.finite(KO)) %>%
  semi_join(cc_map, by = "human_gene")
center_WT <- median(perk_raw$WT)
center_KO <- median(perk_raw$KO)
perk <- perk_raw %>%
  mutate(WT = WT - center_WT, KO = KO - center_KO, diff = WT - KO)
if (anyDuplicated(perk$human_gene)) stop("Duplicate human genes after mapping.")

perk_cc <- perk %>% inner_join(cc_map, by = "human_gene", relationship = "many-to-many")

# ---- 4. paired Wilcoxon per CC (BH across all CCs), keep mito --------
tests <- perk_cc %>% group_by(cc) %>%
  summarise(n = n(), median_WT = median(WT), median_KO = median(KO),
            median_diff = median(diff),
            p = wilcox.test(WT, KO, paired = TRUE, alternative = "two.sided", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(q_BH = p.adjust(p, "BH"))
write_csv(tests, file.path(output_dir, "S8B paired Wilcoxon by compartment.csv"))

mito_test <- tests %>% filter(cc == "mito")
stopifnot(nrow(mito_test) == 1L)
cat(sprintf("Mito: n = %d, median WT = %.3f, median PERK-/- = %.3f, BH-adjusted P = %.2e\n",
            mito_test$n, mito_test$median_WT, mito_test$median_KO, mito_test$q_BH))

# ---- figure: mitochondrial proteins only ------------------------------
fmt_p <- function(q) if (q < 0.001) sprintf("P = %.1e", q) else sprintf("P = %.3f", q)
star  <- function(q) if (q < 0.001) "***" else if (q < 0.01) "**" else if (q < 0.05) "*" else "ns"

mdat <- perk_cc %>% filter(cc == "mito") %>%
  pivot_longer(c(WT, KO), names_to = "Group", values_to = "value") %>%
  mutate(Group = factor(recode(Group, KO = "PERK-/-"), levels = c("WT", "PERK-/-")))

p_B <- ggplot(mdat, aes(Group, value, fill = Group)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.4) +
  stat_summary(fun = median, geom = "point", shape = 18, size = 2.5, colour = "black") +
  annotate("segment", x = 1, xend = 2, y = 1.45, yend = 1.45, linewidth = 0.4) +
  annotate("text", x = 1.5, y = 1.6, label = star(mito_test$q_BH), size = 6) +
  annotate("text", x = 1.5, y = -1.5, label = paste0("n = ", mito_test$n), size = 3.8) +
  scale_fill_manual(values = c(WT = "#009ADE", `PERK-/-` = "#FF1F5B"), name = "Group") +
  coord_cartesian(ylim = c(-1.6, 1.75)) +
  labs(x = NULL, y = expression("Ribosome footprints, log"[2]*"(Th/control)")) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(colour = "black", size = 10),
        axis.text.y =  element_text(colour = "black", size = 10),
        axis.title.y =  element_text(colour = "black", size = 10),
        legend.position = "none")


# -------------------- S8C/D: GO biological process enrichment --------------------
# Reconstruct from the final legend using Figure 5's unchanged enrichment settings:
# exact protein-group accession membership, first accession for ID mapping,
# default OrgDb GO-BP universe, BH adjusted P < 0.05, top 10 by adjusted P.
mito_entries <- cc_entries[["mito"]]
C_input <- df4_cv %>% filter(PG.ProteinAccessions %in% mito_entries,
                             total_thg_vs_con > .58, total_thg_vs_con_p < .05) %>%
  dplyr::select(all_of(required_cols))
D_input <- df3_cv %>% filter(PG.ProteinAccessions %in% mito_entries,
                             total_thg_vs_con < -.58, total_thg_vs_con_p < .05) %>%
  dplyr::select(all_of(required_cols))
ratio_value <- function(x) vapply(strsplit(as.character(x), "/", fixed = TRUE),
                                  function(v) as.numeric(v[1])/as.numeric(v[2]), numeric(1))
run_go_s8 <- function(dat, panel) {
  ids <- sub(";.*", "", dat$PG.ProteinAccessions)
  id_map <- clusterProfiler::bitr(ids, fromType = "UNIPROT", toType = "ENTREZID", OrgDb = db)
  if (!nrow(id_map)) stop("No mapped genes in S8", panel)
  res <- clusterProfiler::enrichGO(gene = id_map$ENTREZID, OrgDb = db, ont = "BP",
                                    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                                    readable = TRUE)
  if (is.null(res)) stop("No GO results in S8", panel)
  full <- as.data.frame(res@result)
  if (!"FoldEnrichment" %in% names(full)) {
    full$FoldEnrichment <- ratio_value(full$GeneRatio)/ratio_value(full$BgRatio)
  }
  top <- full %>% filter(p.adjust < .05) %>% arrange(p.adjust) %>% slice_head(n = 10) %>%
    mutate(log_p = -log10(p.adjust), Description = factor(Description, levels = rev(unique(Description))))
  write.csv(dat, file.path(output_dir, paste0("S8", panel, " GO input proteins.csv")), row.names = FALSE)
  write.csv(id_map, file.path(output_dir, paste0("S8", panel, " UniProt Entrez mapping.csv")), row.names = FALSE)
  write.csv(full, file.path(output_dir, paste0("S8", panel, " GO all results.csv")), row.names = FALSE)
  writeLines(as.character(res@universe), file.path(output_dir, paste0("S8", panel, " GO background Entrez IDs.txt")))
  list(top = top, full = full, mapping = id_map, universe = res@universe)
}
C_go <- run_go_s8(C_input, "C")
D_go <- run_go_s8(D_input, "D")
make_go_plot <- function(top, title, low, high, xlim, breaks) {
  ggplot(top, aes(FoldEnrichment, Description, size = Count)) +
    geom_point(aes(fill = log_p), shape = 21, color = "black", alpha = .8) +
    scale_fill_gradient(low = low, high = high, name = "-log10(p.adjust)") +
    scale_size_continuous(name = "Gene Count") +
    scale_x_continuous(breaks = breaks) + coord_cartesian(xlim = xlim) +
    labs(title = title, x = "Fold Enrichment", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"), axis.text = element_text(color = "black"),
          plot.title = element_text(hjust = .5, face = "bold"),
          legend.title = element_text(size = 9), legend.text = element_text(size = 9))
}
p_C <- make_go_plot(C_go$top, expression(PERK^"-/-"), "#e8c7bf", "#8F3E31", c(5, 30), c(10,20,30))
p_D <- make_go_plot(D_go$top, "WT", "#e3dbef", "#7E68A8", c(0, 12), c(0,5,10))

# -------------------- Reproduction checks against the supplied figure --------------------
# Reference values are used ONLY for auditing, not for drawing or Source Data.
A_expected_stars <- ifelse(cc_levels == "Proteasome", "**", "***")
A_expected_n <- c(459,4516,2719,68,46,331,3311,1326,613,768,1041,71)
A_check <- tibble(Compartment = cc_levels, Expected_stars = A_expected_stars,
                  Reference_pairs_from_Fig5_data = A_expected_n) %>%
  left_join(A_stats %>% mutate(Compartment = as.character(Compartment)), by = "Compartment") %>%
  mutate(Stars_match = Expected_stars == Stars, Pairs_match = Reference_pairs_from_Fig5_data == n_pairs)
B_check <- tibble(Expected_n = 1149L, Observed_n = mito_test$n,
                  Expected_stars = "***", Observed_stars = star(mito_test$q_BH),
                  Raw_P = mito_test$p, BH_adjusted_P = mito_test$q_BH,
                  Match = Expected_n == Observed_n & Expected_stars == Observed_stars)
C_expected <- c("cellular lipid catabolic process", "fatty acid metabolic process", "lipid catabolic process",
                "organophosphate catabolic process", "response to endoplasmic reticulum stress",
                "regulation of cellular catabolic process", "amide metabolic process",
                "regulation of response to endoplasmic reticulum stress", "nucleotide metabolic process",
                "fatty acid catabolic process")
D_expected <- "mitochondrion organization"
go_check <- function(top, expected, panel) {
  actual <- as.character(top$Description)
  all_terms <- union(expected, actual)
  tibble(Panel = panel, Term = all_terms, Expected_rank = match(all_terms, expected),
         Observed_rank = match(all_terms, actual), Present_in_both = all_terms %in% expected & all_terms %in% actual) %>%
    left_join(top %>% transmute(Term = as.character(Description), FoldEnrichment, Count, BH_adjusted_P = p.adjust), by = "Term")
}
CD_check <- bind_rows(go_check(C_go$top,C_expected,"C"), go_check(D_go$top,D_expected,"D"))
write.csv(A_check, file.path(output_dir, "S8A reproduction check.csv"), row.names = FALSE)
write.csv(B_check, file.path(output_dir, "S8B reproduction check.csv"), row.names = FALSE)
write.csv(CD_check, file.path(output_dir, "S8CD reproduction check.csv"), row.names = FALSE)
write.csv(tibble(Panel=c("C","D"), Reference_input_n=c(34,39), Actual_input_n=c(nrow(C_input),nrow(D_input))),
          file.path(output_dir, "S8CD input counts.csv"), row.names = FALSE)
if (!all(A_check$Stars_match %in% TRUE)) warning("S8A significance labels differ from reference figure.")
if (!isTRUE(B_check$Match)) warning("S8B n or significance differs from reference figure. Check annotation package versions.")
if (!all(CD_check$Present_in_both)) warning("S8C/D GO terms differ from reference figure. Check database versions and input data.")

# -------------------- PDF outputs --------------------
plots <- list(A=p_A, B=p_B, C=p_C, D=p_D)
sizes <- list(A=c(13,3.2), B=c(3.6,4.4), C=c(7,5), D=c(4.5,4.5))
for (nm in names(plots)) {
  ggsave(file.path(output_dir,paste0("Figure S8",nm,".pdf")), plots[[nm]],
         width=sizes[[nm]][1], height=sizes[[nm]][2], units="in", device="pdf")
}
combined <- p_A / (p_B | p_C) / (p_D | patchwork::plot_spacer()) +
  plot_layout(heights=c(0.8,1.2,1), widths=c(1,2)) + plot_annotation(tag_levels="A")
ggsave(file.path(output_dir,"Figure S8.pdf"), combined, width=13, height=12, device="pdf")

# -------------------- Source Data workbook --------------------
# One sheet per panel, description in row 1, blank row 2, first header in row 3.
# Preserve paired IDs and all data, including points beyond the display ranges.
wb <- openxlsx::createWorkbook()
add_panel <- function(panel, description) {
  sh <- paste0("Fig. S8", tolower(panel))
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeData(wb, sh, description, startRow=1, colNames=FALSE)
  sh
}
write_block <- function(sh, dat, row=3L, col=1L) {
  openxlsx::writeData(wb, sh, as.data.frame(dat), startRow=row, startCol=col, keepNA=FALSE)
}
sh <- add_panel("A", "Light log2(Th/DMSO), matched WT and PERK-/- protein groups by compartment; one-sided paired t-tests (WT > PERK-/-), unadjusted. Boxplots: median, IQR and 1.5 IQR whiskers; diamonds: medians.")
write_block(sh, A_stats)
# Wide-format paired values, grouped by compartment; each accession appears only where annotated.
A_cols <- list()
for (cc in cc_levels) {
  dat <- A_pairs %>% filter(Compartment == cc)
  A_cols[[paste(cc,"Protein group",sep=" | ")]] <- dat$PG.ProteinAccessions
  A_cols[[paste(cc,"WT",sep=" | ")]] <- dat$WT
  A_cols[[paste(cc,"PERK-/-",sep=" | ")]] <- dat$KO
}
max_n <- max(lengths(A_cols))
A_wide <- as.data.frame(lapply(A_cols,function(v){length(v)<-max_n;v}),check.names=FALSE)
write_block(sh,A_wide,nrow(A_stats)+6L)
sh <- add_panel("B", "Gonen et al. mitochondrial ribosome footprints: matched one-to-one orthologs, genotype-specific median-centered log2 fold changes; two-sided paired Wilcoxon signed-rank tests, BH adjusted across all 12 compartments. Diamonds: medians.")
B_stats <- mito_test %>% mutate(WT_center=center_WT, KO_center=center_KO,
                               WT_Q1=quantile(perk_cc$WT[perk_cc$cc=="mito"],.25),
                               WT_Q3=quantile(perk_cc$WT[perk_cc$cc=="mito"],.75),
                               KO_Q1=quantile(perk_cc$KO[perk_cc$cc=="mito"],.25),
                               KO_Q3=quantile(perk_cc$KO[perk_cc$cc=="mito"],.75))
write_block(sh,B_stats)
B_pairs <- perk_cc %>% filter(cc=="mito") %>%
  dplyr::select(human_gene,WT,KO) %>% left_join(orth,by="human_gene") %>%
  left_join(perk_raw %>% dplyr::rename(WT_uncentered=WT,KO_uncentered=KO),by="human_gene") %>%
  dplyr::select(mouse_symbol,human_gene,WT,KO,WT_uncentered,KO_uncentered)
write_block(sh,B_pairs,7L)
write_block(sh,tests,3L,18L)
write.csv(orth,file.path(output_dir,"S8B mouse human ortholog mapping.csv"),row.names=FALSE)
write.csv(cc_map,file.path(output_dir,"S8B human gene compartment mapping.csv"),row.names=FALSE)
write.csv(perk,file.path(output_dir,"S8B all centered CC genes.csv"),row.names=FALSE)
go_table <- function(x) x %>% transmute(GO_ID=ID,Term=as.character(Description),FoldEnrichment,
                                       Count,GeneRatio,BgRatio,P_value=pvalue,BH_adjusted_P=p.adjust,
                                       `-log10(adjusted P)`=log_p,Enriched_genes=geneID)
sh <- add_panel("C", "PERK-/- mitochondrial protein groups with H+L log2FC > 0.58 and unadjusted P < 0.05. Top GO biological process terms, hypergeometric enrichment, BH adjustment.")
write_block(sh,go_table(C_go$top))
sh <- add_panel("D", "WT mitochondrial protein groups with H+L log2FC < -0.58 and unadjusted P < 0.05. Top GO biological process terms, hypergeometric enrichment, BH adjustment.")
write_block(sh,go_table(D_go$top))
openxlsx::saveWorkbook(wb,file.path(output_dir,"Figure S8 Source Data.xlsx"),overwrite=TRUE)

capture.output(sessionInfo(),file=file.path(output_dir,"Figure S8 sessionInfo.txt"))
capture.output({
  for(pkg in c("babelgene","AnnotationDbi","org.Hs.eg.db","clusterProfiler","GO.db")) {
    cat("\n",pkg," version ",as.character(packageVersion(pkg)),"\n",sep="")
    print(citation(pkg))
  }
  print(AnnotationDbi::metadata(db))
  print(AnnotationDbi::metadata(GO.db::GO.db))
  cat("\nExternal input: Gonen et al. 2019, Table S5, sheet A; verify repository citation.\n")
  cat("UniProt compartment inputs: original 12 files.\n")
  print(tools::md5sum(c(gonen_path,cc_files_s8)))
},file=file.path(output_dir,"S8 database versions and citations.txt"))
print(A_stats); print(B_check); print(CD_check)
if(interactive()) print(combined)
message("Results saved to: ",output_dir)
