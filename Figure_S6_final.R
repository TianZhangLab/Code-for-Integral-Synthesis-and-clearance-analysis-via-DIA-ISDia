# Supplementary Figure S6 A-C: Confluence-based estimation of dilution.
# A/B reproduce the instrument-exported mean and Std Err Img values.
# C reproduces the Figure 4 audit analysis: WT | thg | Pink corrected (H/L > 0).
# All inputs are read from the current R project unless paths are changed.

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(openxlsx)
library(clusterProfiler)
library(org.Hs.eg.db)
library(colorspace)

# -------------------- Input and output paths --------------------
growth_file <- "Cell growth under ER stress.xlsx"
corrected_file <- "Figure4 audit/df3_cv_with_correct_light.csv"
audit_zip <- "Figure4 audit.zip"
output_dir <- "Figure S6 outputs"
# Optional: export individual well-level confluence values from the instrument.
# Required columns: cell_line (WT/PERK_KO), treatment (DMSO/Tm/Th),
# time_h, well_id, confluence. Each row must be a well mean, not an image.
well_file <- "Cell confluence individual wells.csv"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------- A/B: confluence --------------------
# DMSO, Tm and Th columns follow the Figure 4 growth-data mapping.
# Read by column index because the original header names repeat.
growth_raw <- readxl::read_excel(growth_file, sheet = 1, .name_repair = "minimal")
expected_names <- c("A012", "H730", "A012", "H730", "A012", "H730")
mean_idx <- c(3, 4, 7, 8, 11, 12)
se_idx <- mean_idx + 12L
stopifnot(ncol(growth_raw) >= 26L, names(growth_raw)[2] == "Elapsed",
          identical(names(growth_raw)[mean_idx], expected_names),
          identical(names(growth_raw)[se_idx], paste0(expected_names, " (Std Err Img)")))
growth_long <- bind_rows(lapply(seq_along(mean_idx), function(i) {
  tibble::tibble(time_h = as.numeric(growth_raw[[2]]),
    cell_line = rep(c("WT", "PERK_KO"), 3)[i],
    treatment = rep(c("DMSO", "Tm", "Th"), each = 2)[i],
    mean_confluence = as.numeric(growth_raw[[mean_idx[i]]]),
    std_err_img = as.numeric(growth_raw[[se_idx[i]]]))
})) %>% filter(is.finite(time_h), time_h >= 0, time_h <= 96) %>%
  mutate(treatment = factor(treatment, levels = c("DMSO", "Tm", "Th"))) %>%
  arrange(cell_line, treatment, time_h)
stopifnot(!anyDuplicated(growth_long[c("cell_line", "treatment", "time_h")]),
          all(is.finite(growth_long$mean_confluence)),
          all(is.finite(growth_long$std_err_img)), all(growth_long$std_err_img >= 0))
if (nrow(growth_long) != 198L) warning("Expected 33 time points in each of six groups.")

# Optional raw well data. Do not estimate or simulate individual values from SEM.
well_data <- NULL
if (file.exists(well_file)) {
  well_data <- read.csv(well_file, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("cell_line", "treatment", "time_h", "well_id", "confluence")
  stopifnot(all(required %in% names(well_data)))
  well_data <- well_data %>% dplyr::select(all_of(required)) %>%
    filter(is.finite(time_h), time_h >= 0, time_h <= 96, is.finite(confluence)) %>%
    mutate(treatment = factor(treatment, levels = c("DMSO", "Tm", "Th")))
  stopifnot(all(well_data$cell_line %in% c("WT", "PERK_KO")),
            !anyNA(well_data$treatment), !anyNA(well_data$well_id),
            !anyDuplicated(well_data[c("cell_line", "treatment", "time_h", "well_id")]),
            all(well_data$confluence >= 0 & well_data$confluence <= 100))
  well_check <- well_data %>% group_by(cell_line, treatment, time_h) %>%
    summarise(n_wells = n_distinct(well_id), well_mean = mean(confluence),
              .groups = "drop")
  check <- full_join(growth_long, well_check, by = c("cell_line", "treatment", "time_h"))
  if (anyNA(check$well_mean) || anyNA(check$mean_confluence) ||
      any(abs(check$mean_confluence - check$well_mean) > 0.01, na.rm = TRUE)) {
    warning("Well-level means/time points differ from the instrument summary. Verify aggregation before submission. The original means and Std Err Img are preserved.")
  }
} else {
  warning("Individual well data were not supplied. A/B reproduce summary curves only; replicate overlay and complete Source Data remain pending.")
}

growth_colors <- c(DMSO = "#E34B4D", Tm = "#D6DB35", Th = "#39CF3C")
plot_confluence <- function(line_id, title_text) {
  d <- filter(growth_long, cell_line == line_id)
  p <- ggplot(d, aes(time_h, mean_confluence, color = treatment, group = treatment)) +
    geom_errorbar(aes(ymin = mean_confluence - std_err_img,
                      ymax = mean_confluence + std_err_img), width = 1.4,
                  linewidth = 0.4, alpha = 0.55) +
    geom_line(linewidth = 0.65) + geom_point(size = 2.1) +
    scale_color_manual(values = growth_colors, breaks = names(growth_colors),
      labels = c("DMSO 0.25% v/v", "Tm 2.5 ug/ml", "Th 0.25 uM")) +
    scale_x_continuous(breaks = seq(0, 100, 10)) +
    scale_y_continuous(breaks = seq(10, 100, 10)) +
    coord_cartesian(xlim = c(0, 100), ylim = c(8, 108)) +
    labs(title = title_text, x = "Time (Hours)", y = "Phase Object Confluence (%)", color = NULL) +
    theme_classic(base_size = 11) +
    theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(face = "bold"),
          legend.position = "inside", legend.position.inside = c(0.04, 0.97),
          legend.justification = c(0, 1), legend.background = element_blank(),
          legend.key.height = grid::unit(0.34, "cm"), legend.text = element_text(size = 8))
  if (!is.null(well_data)) {
    p <- p + geom_point(data = filter(well_data, cell_line == line_id),
      aes(x = time_h, y = confluence, color = treatment), inherit.aes = FALSE,
      size = 0.7, alpha = 0.55, show.legend = FALSE)
  }
  p
}
p_A <- plot_confluence("WT", "WT")
p_B <- plot_confluence("PERK_KO", expression(PERK^"-/-"))
# Save A/B immediately, even if the corrected proteomics input is missing.
ggsave(file.path(output_dir, "Figure S6A.pdf"), p_A, width = 5.3, height = 4.3)
ggsave(file.path(output_dir, "Figure S6B.pdf"), p_B, width = 5.3, height = 4.3)

# -------------------- Source Data workbook --------------------
wb <- openxlsx::createWorkbook()
header <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E7EAF0", wrapText = TRUE)
add_sheet <- function(name, note) {
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, note, startRow = 1, colNames = FALSE)
}
write_block <- function(name, d, start = 3L) {
  openxlsx::writeData(wb, name, d, startRow = start, headerStyle = header, keepNA = FALSE)
  openxlsx::setColWidths(wb, name, cols = seq_len(ncol(d)), widths = 21)
  start + nrow(d) + 3L
}
for (line_id in c("WT", "PERK_KO")) {
  sh <- if (line_id == "WT") "Fig. S6a" else "Fig. S6b"
  note <- paste(line_id, "phase-object confluence (%). Instrument-exported mean and Std Err Img; individual well data and well count are not supplied in the original workbook.")
  if (!is.null(well_data)) note <- paste(line_id, "phase-object confluence (%). Instrument-exported mean and Std Err Img; individual well observations supplied separately are included below.")
  add_sheet(sh, note)
  wide <- growth_long %>% filter(cell_line == line_id) %>%
    dplyr::select(time_h, treatment, mean_confluence, std_err_img) %>%
    pivot_wider(names_from = treatment, values_from = c(mean_confluence, std_err_img), names_glue = "{treatment}_{.value}") %>%
    dplyr::select(time_h, DMSO_mean_confluence, DMSO_std_err_img, Tm_mean_confluence, Tm_std_err_img, Th_mean_confluence, Th_std_err_img)
  rr <- write_block(sh, wide)
  if (!is.null(well_data)) {
    openxlsx::writeData(wb, sh, "Individual well-level confluence values (%)", startRow = rr, colNames = FALSE)
    raw_wide <- well_data %>% filter(cell_line == line_id) %>%
      dplyr::select(time_h, treatment, well_id, confluence) %>%
      pivot_wider(names_from = c(treatment, well_id), values_from = confluence, names_sep = "_well_") %>% arrange(time_h)
    rr <- write_block(sh, raw_wide, rr + 2L)
    openxlsx::writeData(wb, sh, "Number of distinct wells per condition and time point", startRow = rr, colNames = FALSE)
    write_block(sh, filter(well_check, cell_line == line_id), rr + 2L)
  }
}
source_path <- file.path(output_dir, "Figure S6 Source Data.xlsx")
openxlsx::saveWorkbook(wb, source_path, overwrite = TRUE)

# -------------------- C: GO biological process enrichment --------------------
# Use the previously generated Figure 4 corrected WT table. A plain df3_cv.csv
# does not contain the growth-corrected Light results and is not a substitute.
if (file.exists(corrected_file)) {
  corrected <- read.csv(corrected_file, check.names = FALSE, stringsAsFactors = FALSE)
} else if (file.exists(basename(corrected_file))) {
  corrected <- read.csv(basename(corrected_file), check.names = FALSE, stringsAsFactors = FALSE)
} else if (file.exists(audit_zip)) {
  zfiles <- unzip(audit_zip, list = TRUE)$Name
  member <- zfiles[basename(zfiles) == "df3_cv_with_correct_light.csv"]
  stopifnot(length(member) == 1L)
  corrected <- read.csv(unz(audit_zip, member), check.names = FALSE, stringsAsFactors = FALSE)
} else if (exists("df3_cv_correct_light", inherits = TRUE)) {
  corrected <- get("df3_cv_correct_light", inherits = TRUE)
} else {
  stop("A/B outputs saved. For C, supply df3_cv_with_correct_light.csv from Figure 4 audit, or Figure4 audit.zip, or run Figure 4 first.")
}
required_c <- c("PG.ProteinAccessions", "PG.Genes", "correct_light_thg_vs_con", "correct_light_thg_vs_con_p", "heavy_thg_vs_con", "heavy_thg_vs_con_p", "total_thg_vs_con", "total_thg_vs_con_p", "HL_thg_vs_con")
stopifnot(all(required_c %in% names(corrected)))
# Same filters as get_go_groups_corrected() in Figure 4.
selected <- corrected %>%
  filter(correct_light_thg_vs_con > 0.58, correct_light_thg_vs_con_p < 0.05,
         heavy_thg_vs_con > 0.58, heavy_thg_vs_con_p < 0.05,
         total_thg_vs_con > 0.58, total_thg_vs_con_p < 0.05, HL_thg_vs_con > 0) %>%
  dplyr::select(all_of(required_c))
ids <- unique(sub(";.*", "", selected$PG.ProteinAccessions))
ids <- ids[!is.na(ids) & ids != ""]
if (length(ids) == 0L) stop("No eligible protein accessions for S6C.")
id_map <- clusterProfiler::bitr(ids, fromType = "UNIPROT", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
if (nrow(id_map) == 0L) stop("No selected protein accessions mapped to Entrez IDs.")
go <- clusterProfiler::enrichGO(gene = unique(id_map$ENTREZID), OrgDb = org.Hs.eg.db,
       keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 1,
       qvalueCutoff = 1, readable = TRUE)
if (is.null(go) || !nrow(go@result)) stop("No GO enrichment results.")
ratio_numeric <- function(x) vapply(strsplit(as.character(x), "/", fixed = TRUE), function(z) as.numeric(z[1])/as.numeric(z[2]), numeric(1))
go_all <- go@result %>% mutate(FoldEnrichment = ratio_numeric(GeneRatio)/ratio_numeric(BgRatio))
go_plot <- go_all %>% filter(!is.na(p.adjust), p.adjust < 0.05, is.finite(FoldEnrichment)) %>%
  arrange(p.adjust) %>% slice_head(n = 10) %>%
  mutate(log_p = -log10(pmax(p.adjust, .Machine$double.xmin)), Description = factor(Description, levels = rev(Description)))
# Previously verified Figure 4 audit values. These are checks, not plot inputs.
reference <- tibble::tibble(ID = c("GO:0006986", "GO:0034976", "GO:0006520", "GO:0035966"),
  expected_FE = c(15.6199095022624, 10.0796347419834, 9.6611031956035, 13.9602941176471),
  expected_count = c(4,5,5,4), expected_padj = rep(0.0374582858695985, 4))
check_c <- full_join(reference, dplyr::select(go_plot, ID, FoldEnrichment, Count, p.adjust), by = "ID")
check_c$matches <- with(check_c, !is.na(expected_FE) & !is.na(FoldEnrichment) & abs(expected_FE - FoldEnrichment) < 1e-7 & Count == expected_count & abs(expected_padj - p.adjust) < 1e-7)
print(check_c)
if (nrow(selected) != 39L || nrow(go_plot) != 4L || !all(check_c$matches)) warning("S6C differs from the archived Figure 4 result; check inputs and annotation database versions.")
if (!nrow(go_plot)) stop("No significant GO terms (adjusted P < 0.05).")
p_C <- ggplot(go_plot, aes(FoldEnrichment, Description, size = Count)) +
  geom_point(aes(fill = log_p), shape = 21, color = "black", alpha = 0.8) +
  scale_fill_gradient(low = colorspace::lighten("#FF1F5B", amount = 0.75), high = "#FF1F5B", name = "-log10(p.adjust)") +
  scale_size_continuous(name = "Gene Count") +
  labs(x = "Fold Enrichment", y = "GO Term") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.ticks = element_line(color = "black"),
        axis.line = element_line(color = "black"), axis.text = element_text(color = "black"))
ggsave(file.path(output_dir, "Figure S6C.pdf"), p_C, width = 7.1, height = 4.2)
p_all <- (p_A | p_B) / (p_C | plot_spacer()) + plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "Figure S6.pdf"), p_all, width = 11.8, height = 8.4)

# C: actual plotted values, selected proteins, ID mapping and background.
sh <- "Fig. S6c"
add_sheet(sh, "WT Th/DMSO: Group A with growth-corrected Light log2FC > 0.58, Heavy and total log2FC > 0.58 (each P < 0.05), and original H/L log2FC > 0. GO biological process over-representation: upper-tail hypergeometric test, BH adjustment, default annotated human gene background.")
c_data <- go_plot %>% dplyr::select(ID, Description, GeneRatio, BgRatio, FoldEnrichment, Count, pvalue, p.adjust, log_p, geneID) %>% mutate(Description = as.character(Description))
rr <- write_block(sh, c_data)
openxlsx::writeData(wb, sh, paste("Selected protein groups:", nrow(selected), "| unique mapped Entrez IDs:", length(unique(id_map$ENTREZID)), "| annotated background IDs:", length(go@universe)), startRow = rr, colNames = FALSE)
rr <- write_block(sh, selected, rr + 2L)
openxlsx::writeData(wb, sh, "UniProt-to-Entrez mapping used for enrichment", startRow = rr, colNames = FALSE)
rr <- write_block(sh, id_map, rr + 2L)
openxlsx::writeData(wb, sh, "GO enrichment background (Entrez IDs)", startRow = rr, colNames = FALSE)
write_block(sh, data.frame(ENTREZID = go@universe), rr + 2L)
openxlsx::setColWidths(wb, sh, cols = 1:2, widths = c(38, 45))
openxlsx::saveWorkbook(wb, source_path, overwrite = TRUE)
write.csv(go_all, file.path(output_dir, "S6C GO all results.csv"), row.names = FALSE)
write.csv(check_c, file.path(output_dir, "S6C reproduction check.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Figure S6 sessionInfo.txt"))
print(p_all)
