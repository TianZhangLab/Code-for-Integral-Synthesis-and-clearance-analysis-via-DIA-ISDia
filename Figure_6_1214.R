# Figure 6: ISDia manuscript revision, panels A-C and E-G.
# Run from the extracted GitHub repository. No frozen Excel panes.
# A/B use archived model estimates; no refitting or inference about model type.
# C is reconstructed from the repository protein-level report and the seven
# accession labels in the supplied published-layout figure; compare with original.
# E-G are reconstructed from the supplied peptide reports; original plotting code absent.

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(openxlsx)

dir.create("Figures", showWarnings = FALSE)
dir.create("Source Data", showWarnings = FALSE)
dir.create("Figure6 audit", showWarnings = FALSE)
complex_file <- "complex_results_Fig6.xlsx"
wt_file <- "20250402_121853_0327_A012_IT3.5_combine_Report.tsv"
stopifnot(file.exists(complex_file), file.exists(wt_file))
complex_results_th <- read_excel(complex_file, sheet = "Complex Th intensity results")

# Figure 6a: use exactly the supplied effect estimates and standard errors.
a <- complex_results_th %>%
  dplyr::select(complex_name, n, ThHeavy_WT_effect, ThHeavy_WT_se,
                ThHeavy_WT_pval, ThHeavy_WT_qval,
                ThLight_WT_effect, ThLight_WT_se, ThLight_WT_pval, ThLight_WT_qval) %>%
  filter(is.finite(ThHeavy_WT_effect), is.finite(ThLight_WT_effect)) %>%
  mutate(Significance = case_when(
    ThHeavy_WT_qval < 0.05 & ThLight_WT_qval < 0.05 ~ "Both",
    ThHeavy_WT_qval < 0.05 & ThLight_WT_qval >= 0.05 ~ "Heavy only",
    ThHeavy_WT_qval >= 0.05 & ThLight_WT_qval < 0.05 ~ "Light only",
    TRUE ~ "None"))
# The original script labels many more points than the submitted layout.
# The manuscript's manually selected labels are retained as a named subset.
a_labels <- c("FIB-associated protein complex", "p97/VCP-VIMP-DERL1-DERL2-HRD1-SEL1L complex",
              "PAM complex", "ubiquitin ligase ERAD-L complex", "Spliceosome-Sm", "Rot2p/Gtb1p complex")
p6a <- ggplot(a, aes(ThHeavy_WT_effect, ThLight_WT_effect, color = Significance)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = ThLight_WT_effect - ThLight_WT_se,
                    ymax = ThLight_WT_effect + ThLight_WT_se), width = 0.02) +
  geom_errorbarh(aes(xmin = ThHeavy_WT_effect - ThHeavy_WT_se,
                     xmax = ThHeavy_WT_effect + ThHeavy_WT_se), height = 0.02) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(data = filter(a, complex_name %in% a_labels), aes(label = complex_name),
            vjust = -1, size = 3, color = "black", check_overlap = TRUE) +
  scale_color_manual(values = c(Both = "orange", `Heavy only` = "red", `Light only` = "purple", None = "gray")) +
  labs(title = "Heavy vs. Light", x = "Th Heavy WT Effect", y = "Th Light WT Effect") + theme_minimal()

# Figure 6b
b <- complex_results_th %>%
  dplyr::select(complex_name, n, ThHeavy_WT_effect, ThHeavy_WT_se,
                ThHeavy_WT_pval, ThHeavy_WT_qval,
                ThHeavy_KO_effect, ThHeavy_KO_se, ThHeavy_KO_pval, ThHeavy_KO_qval) %>%
  filter(is.finite(ThHeavy_WT_effect), is.finite(ThHeavy_KO_effect)) %>%
  mutate(Significance = case_when(
    ThHeavy_WT_qval < 0.05 & ThHeavy_KO_qval < 0.05 ~ "Significant in Both",
    ThHeavy_WT_qval < 0.05 & ThHeavy_KO_qval >= 0.05 ~ "Significant in WT only",
    ThHeavy_WT_qval >= 0.05 & ThHeavy_KO_qval < 0.05 ~ "Significant in KO only",
    TRUE ~ "Not Significant"))
b_labels <- c("ubiquitin ligase ERAD-L complex", "signal peptidase complex", "Snf1p/Snf4p/Sip2p complex",
              "p97/VCP-VIMP-DERL1-DERL2-HRD1-SEL1L complex", "Rb-tal-1-E2A-Lmo2-Ldb1 complex",
              "Spliceosome-Sm", "HDAC3/NCoR complex", "PAM complex")
cell_colors <- c(`Significant in Both` = "orange", `Significant in WT only` = "#4DBBD5",
                 `Significant in KO only` = "#00A087", `Not Significant` = "#B09C85")
p6b <- ggplot(b, aes(ThHeavy_WT_effect, ThHeavy_KO_effect, color = Significance, fill = Significance)) +
  geom_point(size = 3, shape = 21, stroke = 0.5) +
  geom_errorbar(aes(ymin = ThHeavy_KO_effect - ThHeavy_KO_se,
                    ymax = ThHeavy_KO_effect + ThHeavy_KO_se), width = 0.02) +
  geom_errorbarh(aes(xmin = ThHeavy_WT_effect - ThHeavy_WT_se,
                     xmax = ThHeavy_WT_effect + ThHeavy_WT_se), height = 0.02) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(data = filter(b, complex_name %in% b_labels), aes(label = complex_name),
            vjust = -1, size = 3, color = "black", check_overlap = TRUE) +
  scale_color_manual(values = cell_colors) + scale_fill_manual(values = cell_colors) +
  labs(title = "WT vs. PERK-/-", x = "Th Heavy Effect in WT", y = "Th Heavy Effect in KO") + theme_minimal()

# Check BH adjustment against full original test families, not only plotted rows.
bh_check <- function(p, q, metric) {
  ok <- is.finite(p) & is.finite(q)
  recalculated <- p.adjust(p[ok], method = "BH")
  data.frame(metric = metric, n_tests = sum(ok),
             matches_BH = isTRUE(all.equal(recalculated, q[ok], tolerance = 1e-12)))
}
bh_checks <- bind_rows(
  bh_check(complex_results_th$ThHeavy_WT_pval, complex_results_th$ThHeavy_WT_qval, "WT Heavy"),
  bh_check(complex_results_th$ThLight_WT_pval, complex_results_th$ThLight_WT_qval, "WT Light"),
  bh_check(complex_results_th$ThHeavy_KO_pval, complex_results_th$ThHeavy_KO_qval, "KO Heavy"))
write.csv(bh_checks, "Figure6 audit/BH_check.csv", row.names = FALSE)

# Figure 6c: recover the seven displayed protein groups from the supplied report.
# Use log2(intensity) minus the mean log2(DMSO intensity), as in the original R code.
# The missing BioMart snapshot is NOT replaced by a live database query.
accessions <- c("A0A7P0T8A3", "P55072", "Q9BUN8", "Q86TM6", "Q9BQE4", "Q9GZP9", "Q9UBV2")
raw_wt <- read.delim(wt_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", "NaN", ""))
find_group <- function(id) {
  hit <- vapply(strsplit(raw_wt$PG.ProteinAccessions, ";", fixed = TRUE),
                function(x) id %in% x, logical(1))
  if (sum(hit) != 1L) stop("Expected exactly one protein group for ", id)
  raw_wt[hit, , drop = FALSE]
}
find_col <- function(condition, rep, channel) {
  token <- paste0("_", condition, rep, "_.*\\.PG\\.MS2Channel", channel, "$")
  hit <- grep(token, names(raw_wt), value = TRUE)
  if (length(hit) != 1L) stop("Unexpected report column mapping: ", token)
  hit
}
c_raw <- bind_rows(lapply(accessions, function(id) {
  r <- find_group(id)
  bind_rows(lapply(c(DMSO = "con", Th = "thg"), function(cond) {
    treatment <- if (cond == "con") "DMSO" else "Th"
    bind_rows(lapply(1:3, function(rep) {
      light <- as.numeric(r[[find_col(cond, rep, 1)]])
      heavy <- as.numeric(r[[find_col(cond, rep, 2)]])
      data.frame(Accession = id, Protein_group = r$PG.ProteinAccessions, Gene = r$PG.Genes,
                 Treatment = treatment, Replicate = rep, Light = light, Heavy = heavy,
                 Total = if (is.finite(light) && is.finite(heavy)) light + heavy else NA_real_)
    }))
  }))
}))
c_long <- c_raw %>% pivot_longer(c(Light, Heavy, Total), names_to = "Metric", values_to = "Intensity") %>%
  mutate(log_intensity = if_else(is.finite(Intensity) & Intensity > 0, log2(Intensity), NA_real_)) %>%
  group_by(Accession, Metric) %>%
  mutate(log2_relative = log_intensity - mean(log_intensity[Treatment == "DMSO"], na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Accession = factor(Accession, levels = accessions),
         Treatment = factor(Treatment, levels = c("DMSO", "Th")),
         label = factor(paste0(Gene, "\n(", Accession, ")"),
                        levels = unique(paste0(c_raw$Gene, "\n(", c_raw$Accession, ")"))))
c_n <- c_long %>% group_by(Accession, Metric, Treatment) %>%
  summarise(n = sum(is.finite(log2_relative)), .groups = "drop")
plot_c <- function(metric, color) {
  ggplot(filter(c_long, Metric == metric), aes(Treatment, log2_relative)) +
    geom_boxplot(fill = color, width = 0.6, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.07, height = 0, seed = 61),
               shape = 16, color = "black", size = 1.5) +
    facet_wrap(~label, scales = "free_y", ncol = 7) +
    labs(x = NULL, y = "log2(Relative abundance)") + theme_minimal()
}
p6c <- cowplot::plot_grid(plot_c("Total", "#5e4c5f"), plot_c("Heavy", "#999999"),
                         plot_c("Light", "#ffbb6f"), nrow = 3)
c_wide <- c_long %>% dplyr::select(Accession, Protein_group, Gene, Replicate, Treatment, Metric, log2_relative) %>%
  pivot_wider(names_from = c(Metric, Treatment), values_from = log2_relative) %>%
  arrange(Accession, Replicate)

# Export PDFs without displaying large composite plots in the RStudio window.
# A/B and C are review copies; retain the original art if comparison confirms it.
ggsave("Figures/Fig. 6a.pdf", p6a, width = 7, height = 5, device = grDevices::pdf, useDingbats = FALSE)
ggsave("Figures/Fig. 6b.pdf", p6b, width = 7, height = 5, device = grDevices::pdf, useDingbats = FALSE)
ggsave("Figures/Fig. 6c.pdf", p6c, width = 13, height = 7, device = grDevices::pdf, useDingbats = FALSE)

# Figure 6e-g: isoform-specific peptide quantitation reconstructed from the
# supplied Spectronaut reports. Means, SEM and Welch test stars match the figure.
# Put both TSV files (or the original ZIP) in the repository working directory.
peptide_wt_file <- "20250610_141932_0327_A012_IT3.5_combine_peptides_Report 1.tsv"
peptide_ko_file <- "20250611_165644_H730_SILAC_IT3.5_combined_peptide_Report.tsv"
peptide_zip <- "20250611_165644_H730_SILAC_IT3.5_combined_peptide_Report.zip"
peptide_paths <- c(peptide_wt_file, peptide_ko_file)
if (any(!file.exists(peptide_paths))) {
  if (!file.exists(peptide_zip)) stop("Place the two peptide reports or their ZIP in the working directory.")
  missing <- !file.exists(peptide_paths)
  unzip(peptide_zip, files = peptide_paths[missing], exdir = tempdir())
  peptide_paths[missing] <- file.path(tempdir(), peptide_paths[missing])
}
stopifnot(all(file.exists(peptide_paths)))

peptide_targets <- data.frame(
  Panel = c("6e", "6e", "6f", "6f", "6g"),
  Subpanel = c("Left", "Right", "Left", "Right", "Single"),
  Genotype = c(rep("WT", 4), "PERK-/-"),
  Accession = c("P55072", "P55072", rep("A0A7P0T8A3", 3)),
  Peptide = c("ERQTNPSAMEVEEDDPVPEIR", "MDELQLFR",
              "ERQTNPSAMVEEDDPVPEIR", "DELQLFR", "ERQTNPSAMVEEDDPVPEIR"),
  stringsAsFactors = FALSE
)
read_peptide_report <- function(path, genotype) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("NA", "NaN", ""), quote = "", comment.char = "")
  required <- c("R.Condition", "PG.ProteinAccessions", "PEP.StrippedSequence",
                "PEP.MS2Channel1", "PEP.MS2Channel2")
  stopifnot(all(required %in% names(x)))
  x$Report_data_row <- seq_len(nrow(x))
  x <- x %>% dplyr::select(all_of(required), Report_data_row) %>%
    filter(PEP.StrippedSequence %in% peptide_targets$Peptide) %>%
    mutate(Treatment = case_when(
      R.Condition %in% c("con", "DMSO") ~ "DMSO",
      R.Condition %in% c("tun", "Tm") ~ "Tm",
      R.Condition %in% c("thg", "Th") ~ "Th",
      TRUE ~ NA_character_))
  targets <- filter(peptide_targets, Genotype == genotype)
  bind_rows(lapply(seq_len(nrow(targets)), function(i) {
    t <- targets[i, ]
    # Match exact accession tokens, including semicolon-delimited protein groups.
    matches <- vapply(strsplit(x$PG.ProteinAccessions, ";", fixed = TRUE),
                      function(ids) t$Accession %in% ids, logical(1))
    r <- x[matches & x$PEP.StrippedSequence == t$Peptide, , drop = FALSE]
    counts <- table(factor(r$Treatment, levels = c("DMSO", "Tm", "Th")))
    if (nrow(r) != 9L || any(counts != 3L) || anyNA(r$Treatment))
      stop("Expected three records per condition for ", genotype, " / ", t$Peptide)
    r <- r %>% mutate(Light = as.numeric(PEP.MS2Channel1),
                      Heavy = as.numeric(PEP.MS2Channel2))
    if (any(!is.finite(r$Light) | r$Light <= 0 | !is.finite(r$Heavy) | r$Heavy <= 0))
      stop("Missing or nonpositive peptide intensity: ", genotype, " / ", t$Peptide)
    # The report has no sample filename or replicate ID. Record numbers are
    # within-condition row order, not verified identities across peptides.
    r %>% group_by(Treatment) %>% arrange(Report_data_row, .by_group = TRUE) %>%
      mutate(Record = row_number()) %>% ungroup() %>%
      transmute(Panel = t$Panel, Subpanel = t$Subpanel, Genotype = genotype,
                Accession = t$Accession, Peptide = t$Peptide,
                Protein_group = PG.ProteinAccessions, Treatment, Record,
                Report_file = basename(path), Report_data_row,
                Light, Heavy, `H+L` = Light + Heavy)
  }))
}
peptide_raw <- bind_rows(read_peptide_report(peptide_paths[1], "WT"),
                         read_peptide_report(peptide_paths[2], "PERK-/-"))
peptide_keys <- c("Panel", "Subpanel", "Genotype", "Accession", "Peptide")
peptide_long <- peptide_raw %>%
  pivot_longer(c(Light, Heavy, `H+L`), names_to = "Metric", values_to = "Intensity") %>%
  group_by(across(all_of(c(peptide_keys, "Metric")))) %>%
  mutate(DMSO_mean = mean(Intensity[Treatment == "DMSO"]),
         Relative_abundance = Intensity / DMSO_mean) %>% ungroup() %>%
  mutate(Treatment = factor(Treatment, levels = c("DMSO", "Tm", "Th")),
         Metric = factor(Metric, levels = c("Light", "Heavy", "H+L")))

peptide_p <- peptide_long %>%
  group_by(across(all_of(c(peptide_keys, "Metric")))) %>%
  group_modify(~ bind_rows(lapply(c("Tm", "Th"), function(trt) {
    treatment <- .x$Relative_abundance[.x$Treatment == trt]
    control <- .x$Relative_abundance[.x$Treatment == "DMSO"]
    data.frame(Treatment = trt, n_treatment = length(treatment), n_control = length(control),
               P_value = t.test(treatment, control, var.equal = FALSE,
                                alternative = "two.sided", paired = FALSE)$p.value)
  }))) %>% ungroup() %>%
  mutate(Treatment = factor(Treatment, levels = c("DMSO", "Tm", "Th")),
         Test = "Two-sided Welch's t-test; unadjusted")
peptide_summary <- peptide_long %>%
  group_by(across(all_of(c(peptide_keys, "Metric", "Treatment")))) %>%
  summarise(n = n(), Mean = mean(Relative_abundance), SD = sd(Relative_abundance),
            SEM = SD / sqrt(n), .groups = "drop") %>%
  left_join(peptide_p, by = c(peptide_keys, "Metric", "Treatment")) %>%
  mutate(Significance = case_when(
    is.na(P_value) ~ "", P_value < 0.001 ~ "***", P_value < 0.01 ~ "**",
    P_value < 0.05 ~ "*", TRUE ~ ""))
stopifnot(nrow(peptide_long) == 135L, nrow(peptide_summary) == 45L, nrow(peptide_p) == 30L)

# Use small solid black replicate dots and visually balanced significance stars.
peptide_colors <- c(DMSO = "#1F81BD", Tm = "#EB8124", Th = "#B9B9B9")
plot_peptide <- function(panel, subpanel, show_legend = FALSE) {
  d <- filter(peptide_summary, Panel == panel, Subpanel == subpanel) %>%
    mutate(x = as.numeric(Metric) + (as.numeric(Treatment) - 2) * 0.25)
  pts <- filter(peptide_long, Panel == panel, Subpanel == subpanel) %>%
    mutate(x = as.numeric(Metric) + (as.numeric(Treatment) - 2) * 0.25,
           x_point = x + (Record - 2) * 0.045)
  tops <- pts %>% group_by(Metric, Treatment) %>%
    summarise(max_point = max(Relative_abundance), .groups = "drop")
  d <- left_join(d, tops, by = c("Metric", "Treatment"))
  top <- max(d$Mean + d$SEM, d$max_point)
  d <- mutate(d, y_lab = pmax(Mean + SEM, max_point) + 0.035 * top)
  ggplot(d, aes(x = x, y = Mean, fill = Treatment)) +
    geom_col(width = 0.23) +
    geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.085,
                  linewidth = 0.35) +
    geom_point(data = pts, aes(x = x_point, y = Relative_abundance),
               inherit.aes = FALSE, shape = 16, color = "black", size = 1.5) +
    geom_text(data = filter(d, Significance != ""), aes(y = y_lab, label = Significance),
              size = 5, vjust = 0, color = "black") +
    scale_x_continuous(breaks = 1:3, labels = c("Light", "Heavy", "H+L"),
                       expand = expansion(add = 0.42)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.09))) +
    expand_limits(y = 0) +
    scale_fill_manual(values = peptide_colors, name = "Condition") +
    labs(x = NULL, y = "Relative abundance",
         title = paste0(d$Genotype[1], " – ", d$Accession[1], "\n", d$Peptide[1])) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          legend.position = if (show_legend) "right" else "none")
}
p6e_left <- plot_peptide("6e", "Left")
p6e_right <- plot_peptide("6e", "Right")
p6f_left <- plot_peptide("6f", "Left")
p6f_right <- plot_peptide("6f", "Right")
p6g <- plot_peptide("6g", "Single", show_legend = TRUE)
peptide_legend <- cowplot::get_legend(plot_peptide("6e", "Right", show_legend = TRUE))
p6e <- cowplot::plot_grid(p6e_left, p6e_right, peptide_legend, nrow = 1,
                          rel_widths = c(1, 1, 0.37))
p6f <- cowplot::plot_grid(p6f_left, p6f_right, nrow = 1)
ggsave("Figures/Fig. 6e.pdf", p6e, width = 7.2, height = 3.3, device = grDevices::pdf, useDingbats = FALSE)
ggsave("Figures/Fig. 6f.pdf", p6f, width = 6.2, height = 3.3, device = grDevices::pdf, useDingbats = FALSE)
ggsave("Figures/Fig. 6g.pdf", p6g, width = 4.4, height = 3.3, device = grDevices::pdf, useDingbats = FALSE)

# Wide-format source data, with one worksheet per panel and a summary below.
peptide_wide <- peptide_long %>%
  dplyr::select(all_of(peptide_keys), Record, Metric, Treatment, Relative_abundance) %>%
  arrange(Panel, Subpanel, Record, Metric, Treatment) %>%
  pivot_wider(names_from = c(Metric, Treatment), values_from = Relative_abundance,
              names_glue = "{Metric}_{Treatment}")
write.csv(peptide_raw, "Figure6 audit/Fig6e-g_raw_peptide_records.csv", row.names = FALSE)
write.csv(peptide_summary, "Figure6 audit/Fig6e-g_summary.csv", row.names = FALSE)
write.csv(peptide_p, "Figure6 audit/Fig6e-g_exact_p_values.csv", row.names = FALSE)

# Source Data: quantitative panels. No frozen panes.
wb <- openxlsx::createWorkbook()
add_data <- function(sheet, data) {
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, data)
  openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = 21)
}
add_data("Fig. 6a", a)
add_data("Fig. 6b", b)
add_data("Fig. 6c", c_wide)
openxlsx::writeData(wb, "Fig. 6c", c_n, startRow = nrow(c_wide) + 4L)
openxlsx::setColWidths(wb, "Fig. 6a", cols = 1, widths = 48)
openxlsx::setColWidths(wb, "Fig. 6b", cols = 1, widths = 48)
for (panel in c("6e", "6f", "6g")) {
  sheet <- paste("Fig.", panel)
  vals <- filter(peptide_wide, Panel == panel) %>% dplyr::select(-Panel)
  add_data(sheet, vals)
  stats <- filter(peptide_summary, Panel == panel) %>% dplyr::select(-Panel)
  openxlsx::writeData(wb, sheet, stats, startRow = nrow(vals) + 4L)
  openxlsx::setColWidths(wb, sheet, cols = 4, widths = 28)
  openxlsx::writeData(wb, sheet, "Record = within-condition row order in the source report, not a verified sample ID.", startRow = nrow(vals) + nrow(stats) + 7L)
}
openxlsx::saveWorkbook(wb, "Source Data/Figure 6 Source Data.xlsx", overwrite = TRUE)
write.csv(c_raw, "Figure6 audit/Fig6c_input_replicates.csv", row.names = FALSE)
write.csv(c_n, "Figure6 audit/Fig6c_n.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "Figure6 audit/sessionInfo.txt")
writeLines(c(
  "A/B: complex_results_Fig6.xlsx, Complex Th intensity results; original fit code absent.",
  "The n field is exported as supplied; its precise definition needs author confirmation.",
  "Complex membership source: ori_etal_protein_complexes.xlsx; Ori et al. 2016, doi:10.1186/s13059-016-0912-5.",
  "Original script used biomart_results.rds; snapshot and Ensembl version absent.",
  "C: reconstructed from seven accession labels in supplied Fig. 6c and protein-level report; compare with original.",
  "E-G: both supplied peptide-level reports; reconstructed by normalizing to arithmetic mean DMSO per peptide and metric; mean +/- SEM and two-sided Welch tests agree with displayed means/errors/stars on visual review.",
  "E-G: sample IDs absent; Record is within-condition report row order only. No paired tests used. Original plot code unavailable; confirm replicate identity and original method.",
  "H-I: original structure files, sequences and modeling/visualization details not supplied."
), "Figure6 audit/data_sources_and_limitations.txt")
