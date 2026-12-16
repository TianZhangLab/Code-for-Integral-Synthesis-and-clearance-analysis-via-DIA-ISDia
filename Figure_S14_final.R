# Figure S14: Tm version of Figure_6_final_updated.R.
# Run from the same project folder as Figure 6.

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(openxlsx)

dir.create("Figure S14 outputs", showWarnings = FALSE)
complex_file <- "complex_results_Fig6.xlsx"
wt_file <- "20250402_121853_0327_A012_IT3.5_combine_Report.tsv"
stopifnot(file.exists(complex_file), file.exists(wt_file))
complex_results_tm <- read_excel(complex_file, sheet = "Complex Tm intensity results")

# Figure S14A: use exactly the supplied effect estimates and standard errors.
a <- complex_results_tm %>%
  dplyr::select(complex_name, n, TmHeavy_WT_effect, TmHeavy_WT_se,
                TmHeavy_WT_pval, TmHeavy_WT_qval,
                TmLight_WT_effect, TmLight_WT_se, TmLight_WT_pval, TmLight_WT_qval) %>%
  dplyr::filter(is.finite(TmHeavy_WT_effect), is.finite(TmLight_WT_effect)) %>%
  dplyr::mutate(Significance = dplyr::case_when(
    TmHeavy_WT_qval < 0.05 & TmLight_WT_qval < 0.05 ~ "Both",
    TmHeavy_WT_qval < 0.05 & TmLight_WT_qval >= 0.05 ~ "Heavy only",
    TmHeavy_WT_qval >= 0.05 & TmLight_WT_qval < 0.05 ~ "Light only",
    TRUE ~ "None"))
# The original script labels many more points than the submitted layout.
# The manuscript's manually selected labels are retained as a named subset.
a_labels <- c("FIB-associated protein complex", "p97/VCP-VIMP-DERL1-DERL2-HRD1-SEL1L complex",
              "PAM complex", "ubiquitin ligase ERAD-L complex", "Spliceosome-Sm", "Rot2p/Gtb1p complex")
pA <- ggplot(a, aes(TmHeavy_WT_effect, TmLight_WT_effect, color = Significance)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = TmLight_WT_effect - TmLight_WT_se,
                    ymax = TmLight_WT_effect + TmLight_WT_se), width = 0.02) +
  geom_errorbarh(aes(xmin = TmHeavy_WT_effect - TmHeavy_WT_se,
                     xmax = TmHeavy_WT_effect + TmHeavy_WT_se), height = 0.02) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(data = dplyr::filter(a, complex_name %in% a_labels), aes(label = complex_name),
            vjust = -1, size = 3, color = "black", show.legend = FALSE) +
  scale_color_manual(values = c(Both = "orange", `Heavy only` = "red", `Light only` = "purple", None = "gray"), breaks = c("Both", "Heavy only", "Light only", "None")) +
  labs(title = NULL, x = "Tm Heavy WT Effect", y = "Tm Light WT Effect") + theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1), legend.background = element_rect(fill = "white", color = NA))

# Figure S14B
b <- complex_results_tm %>%
  dplyr::select(complex_name, n, TmHeavy_WT_effect, TmHeavy_WT_se,
                TmHeavy_WT_pval, TmHeavy_WT_qval,
                TmHeavy_KO_effect, TmHeavy_KO_se, TmHeavy_KO_pval, TmHeavy_KO_qval) %>%
  dplyr::filter(is.finite(TmHeavy_WT_effect), is.finite(TmHeavy_KO_effect)) %>%
  dplyr::mutate(Significance = dplyr::case_when(
    TmHeavy_WT_qval < 0.05 & TmHeavy_KO_qval < 0.05 ~ "Significant in Both",
    TmHeavy_WT_qval < 0.05 & TmHeavy_KO_qval >= 0.05 ~ "Significant in WT only",
    TmHeavy_WT_qval >= 0.05 & TmHeavy_KO_qval < 0.05 ~ "Significant in KO only",
    TRUE ~ "Not Significant"))
b_labels <- a_labels
cell_colors <- c(`Significant in Both` = "orange", `Significant in WT only` = "#4DBBD5",
                 `Significant in KO only` = "#00A087", `Not Significant` = "#B09C85")
pB <- ggplot(b, aes(TmHeavy_WT_effect, TmHeavy_KO_effect, color = Significance, fill = Significance)) +
  geom_point(size = 3, shape = 21, stroke = 0.5) +
  geom_errorbar(aes(ymin = TmHeavy_KO_effect - TmHeavy_KO_se,
                    ymax = TmHeavy_KO_effect + TmHeavy_KO_se), width = 0.02) +
  geom_errorbarh(aes(xmin = TmHeavy_WT_effect - TmHeavy_WT_se,
                     xmax = TmHeavy_WT_effect + TmHeavy_WT_se), height = 0.02) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_text(data = dplyr::filter(b, complex_name %in% b_labels), aes(label = complex_name),
            vjust = -1, size = 3, color = "black", show.legend = FALSE) +
  scale_color_manual(values = cell_colors, breaks = c("Not Significant", "Significant in Both", "Significant in KO only", "Significant in WT only")) + scale_fill_manual(values = cell_colors, breaks = c("Not Significant", "Significant in Both", "Significant in KO only", "Significant in WT only")) +
  labs(title = NULL, x = "Tm Heavy Effect in WT", y = "Tm Heavy Effect in KO") + theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1), legend.background = element_rect(fill = "white", color = NA))

# Check BH adjustment against full original test families, not only plotted rows.
bh_check <- function(p, q, metric) {
  ok <- is.finite(p) & is.finite(q)
  recalculated <- p.adjust(p[ok], method = "BH")
  data.frame(metric = metric, n_tests = sum(ok),
             matches_BH = isTRUE(all.equal(recalculated, q[ok], tolerance = 1e-12)))
}
bh_checks <- dplyr::bind_rows(
  bh_check(complex_results_tm$TmHeavy_WT_pval, complex_results_tm$TmHeavy_WT_qval, "WT Heavy"),
  bh_check(complex_results_tm$TmLight_WT_pval, complex_results_tm$TmLight_WT_qval, "WT Light"),
  bh_check(complex_results_tm$TmHeavy_KO_pval, complex_results_tm$TmHeavy_KO_qval, "KO Heavy"))
write.csv(bh_checks, "Figure S14 outputs/S14 BH check.csv", row.names = FALSE)

# Figure S14C: recover the seven displayed protein groups from the supplied report.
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
c_raw <- dplyr::bind_rows(lapply(accessions, function(id) {
  r <- find_group(id)
  dplyr::bind_rows(lapply(c(DMSO = "con", Tm = "tun"), function(cond) {
    treatment <- if (cond == "con") "DMSO" else "Tm"
    dplyr::bind_rows(lapply(1:3, function(rep) {
      light <- as.numeric(r[[find_col(cond, rep, 1)]])
      heavy <- as.numeric(r[[find_col(cond, rep, 2)]])
      data.frame(Accession = id, Protein_group = r$PG.ProteinAccessions, Gene = r$PG.Genes,
                 Treatment = treatment, Replicate = rep, Light = light, Heavy = heavy,
                 Total = if (is.finite(light) && is.finite(heavy)) light + heavy else NA_real_)
    }))
  }))
}))
c_long <- c_raw %>% tidyr::pivot_longer(c(Light, Heavy, Total), names_to = "Metric", values_to = "Intensity") %>%
  dplyr::mutate(log_intensity = dplyr::if_else(is.finite(Intensity) & Intensity > 0, log2(Intensity), NA_real_)) %>%
  dplyr::group_by(Accession, Metric) %>%
  dplyr::mutate(log2_relative = log_intensity - mean(log_intensity[Treatment == "DMSO"], na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Accession = factor(Accession, levels = accessions),
         Treatment = factor(Treatment, levels = c("DMSO", "Tm")),
         label = factor(paste0(Gene, "\n(", Accession, ")"),
                        levels = unique(paste0(c_raw$Gene, "\n(", c_raw$Accession, ")"))))
stopifnot(nrow(c_long) == 126L)
if (any(!is.finite(c_long$log2_relative))) warning("Missing or nonpositive intensity in S14C; check replicate counts.")
c_n <- c_long %>% dplyr::group_by(Accession, Metric, Treatment) %>%
  dplyr::summarise(n = sum(is.finite(log2_relative)), .groups = "drop")
plot_c <- function(metric, color) {
  ggplot(dplyr::filter(c_long, Metric == metric), aes(Treatment, log2_relative)) +
    geom_boxplot(fill = color, width = 0.6, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.07, height = 0, seed = 61),
               shape = 16, color = "black", size = 1.5) +
    facet_wrap(~label, scales = "free_y", ncol = 7) +
    labs(x = NULL, y = "log2(Relative abundance)") + theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", size = 9))
}
pC <- cowplot::plot_grid(plot_c("Total", "#5e4c5f") + ggtitle("WT: H+L"),
                         plot_c("Heavy", "#999999") + ggtitle("Heavy"),
                         plot_c("Light", "#ffbb6f") + ggtitle("Light"), nrow = 3)
c_wide <- c_long %>% dplyr::select(Accession, Protein_group, Gene, Replicate, Treatment, Metric, log2_relative) %>%
  tidyr::pivot_wider(names_from = c(Metric, Treatment), values_from = log2_relative) %>%
  dplyr::arrange(Accession, Replicate)

# Export individual panels and combined figure.
out_dir <- "Figure S14 outputs"
save_pdf <- function(name, p, width, height) {
  ggplot2::ggsave(file.path(out_dir, name), p, width = width, height = height,
                  device = grDevices::pdf, useDingbats = FALSE)
}
save_pdf("Figure S14A.pdf", pA, 7, 5)
save_pdf("Figure S14B.pdf", pB, 7, 5)
save_pdf("Figure S14C.pdf", pC, 13, 8)
combined <- cowplot::plot_grid(
  cowplot::plot_grid(pA, pB, labels = c("A", "B"), nrow = 1),
  cowplot::plot_grid(pC, labels = "C"), ncol = 1, rel_heights = c(1, 1.6))
save_pdf("Figure S14.pdf", combined, 14, 13)

# Wide-format source data; each panel has its own worksheet.
wb <- openxlsx::createWorkbook()
add_data <- function(sheet, description, data) {
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, description, startRow = 1, colNames = FALSE)
  openxlsx::writeData(wb, sheet, data, startRow = 3, withFilter = FALSE)
  openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = 21)
  openxlsx::setColWidths(wb, sheet, cols = 1, widths = 44)
}
add_data("S14A", "WT Tm/DMSO complex-level heavy and light model effects, standard errors, P values and BH-adjusted P values; n is the number of quantified subunits.", a)
add_data("S14B", "WT versus PERK-knockout Tm/DMSO heavy model effects, standard errors, P values and BH-adjusted P values; n is the number of quantified subunits.", b)
add_data("S14C", "WT DMSO and Tm individual biological replicates, log2 intensity minus the mean log2 DMSO intensity per protein group and metric; all boxplot points.", c_wide)
openxlsx::writeData(wb, "S14C", "Number of finite biological replicate values per group", startRow = nrow(c_wide) + 6L, colNames = FALSE)
openxlsx::writeData(wb, "S14C", c_n, startRow = nrow(c_wide) + 8L)
openxlsx::saveWorkbook(wb, file.path(out_dir, "Figure S14 Source Data.xlsx"), overwrite = TRUE)

# Audit files for checking counts, model adjustments and normalization.
checks <- dplyr::bind_rows(
  data.frame(Panel = "S14A", n_complexes = nrow(a), min_subunits = min(a$n), max_subunits = max(a$n)),
  data.frame(Panel = "S14B", n_complexes = nrow(b), min_subunits = min(b$n), max_subunits = max(b$n)))
write.csv(checks, file.path(out_dir, "S14 complex counts.csv"), row.names = FALSE)
write.csv(c_n, file.path(out_dir, "S14C replicate counts.csv"), row.names = FALSE)
write.csv(c_raw, file.path(out_dir, "S14C raw intensities.csv"), row.names = FALSE)
write.csv(c_long, file.path(out_dir, "S14C plot data.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "Figure S14 sessionInfo.txt"))
writeLines(c(
  "A/B: original model estimates from complex_results_Fig6.xlsx, Complex Tm intensity results; no refitting.",
  "C: seven protein groups identified from original S14C accession labels, as in the finalized Figure 6 workflow.",
  "The original complex membership mapping is not rerun; use the existing archived Ori/BioMart provenance for the membership definition.",
  "C uses DMSO and tun (Tm) report columns only. Total = Light + Heavy; normalized by subtracting the mean log2 DMSO intensity.",
  "The n field in A/B represents quantified subunits. C records biological replicate numbers from report column names."
), file.path(out_dir, "S14 data sources.txt"))
print(checks)
print(bh_checks)
print(c_n)
