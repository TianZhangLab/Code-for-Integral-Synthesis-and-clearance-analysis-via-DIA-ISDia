# Supplementary Figure S1 (A-D)
# Reproduce the original analysis and export PDF and Source Data files.

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(scales)
library(colorspace)
library(patchwork)
library(openxlsx)

# -------------------- Input and output settings --------------------
input_dir <- "D:/personal/UVA/Data analysis/202412 SILAC/DIA combination"
heavy_file <- "heavy_combined_modified_peptide.tsv"
pino_file <- "20260304_142526_V196_Pino_DIA_data_Report.tsv"
find_input <- function(name) {
  paths <- c(name, file.path(input_dir, name))
  found <- paths[file.exists(paths)]
  if (!length(found)) stop("Missing input file: ", name)
  found[1]
}

# FALSE reproduces the original S1A denominator (full + unlabeled).
# TRUE uses the denominator specified in the submitted legend (all forms).
include_partial_in_denominator <- FALSE
# 2L reproduces the original S1D CV calculation; 3L matches the legend.
# Panel C always requires three paired replicates for its CV < 20% category.
min_cv_reps <- 3L
stopifnot(min_cv_reps %in% c(2L, 3L))

output_dir <- "Figure S1 outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
Heavy <- read.delim(find_input(heavy_file), header = TRUE, sep = "\t")
Pino <- read.delim(find_input(pino_file), header = TRUE, sep = "\t")

# -------------------- S1A: Heavy labeling efficiency --------------------
stopifnot(all(c("Peptide.Sequence", "Modified.Sequence", paste0("Heavy_", 1:3, ".Intensity")) %in% names(Heavy)))
Heavy_long <- Heavy %>%
  mutate(n_KR = str_count(Peptide.Sequence, "K") + str_count(Peptide.Sequence, "R"),
         m_label = str_count(Modified.Sequence, fixed("K[8.0142]")) +
           str_count(Modified.Sequence, fixed("R[10.0083]"))) %>%
  filter(n_KR > 0) %>%
  mutate(label_class = case_when(m_label == 0 ~ "unlabeled",
                                 m_label == n_KR ~ "fully_labeled",
                                 TRUE ~ "partially_labeled")) %>%
  pivot_longer(cols = matches("^Heavy_[123]\\.Intensity$"),
               names_to = "replicate", values_to = "intensity") %>%
  mutate(replicate = str_extract(replicate, "[123]")) %>%
  filter(!is.na(intensity), intensity > 0)

incorp_by_rep <- Heavy_long %>%
  group_by(replicate) %>%
  summarise(sum_full = sum(intensity[label_class == "fully_labeled"], na.rm = TRUE),
            sum_unlab = sum(intensity[label_class == "unlabeled"], na.rm = TRUE),
            sum_partial = sum(intensity[label_class == "partially_labeled"], na.rm = TRUE),
            sum_all = sum(intensity, na.rm = TRUE),
            n_pep = n_distinct(Peptide.Sequence),
            .groups = "drop") %>%
  mutate(original_eff = sum_full / (sum_full + sum_unlab),
         all_forms_eff = sum_full / sum_all,
         fully_labeled_eff = if (include_partial_in_denominator) all_forms_eff else original_eff,
         replicate = factor(replicate, levels = c("1", "2", "3")),
         label_txt = paste0(sprintf("%.2f", fully_labeled_eff * 100), "%\nn=", n_pep))

stopifnot(nrow(incorp_by_rep) == 3L)
p_A <- ggplot(incorp_by_rep, aes(x = replicate, y = fully_labeled_eff)) +
  geom_col(width = 0.75, fill = "#f08f6e", color = "black") +
  geom_text(aes(label = label_txt), vjust = -0.4, size = 3.5) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = percent_format(accuracy = 1),
                     limits = c(0, 1.2), expand = expansion(mult = c(0, 0))) +
  labs(x = "Replicate", y = "Heavy fully-labeled efficiency (%)") +
  theme_classic() +
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 10))

# -------------------- S1B: Cross-sample quantitation --------------------
ratio_map <- c(B = "7/3", C = "1/1", D = "3/7", E = "1/9", I = "1/99", M = "0.1/99.9")
ratio_levels_main <- unname(ratio_map)
ratio_levels_B <- rev(ratio_levels_main)
channel_order <- c("Heavy", "Light")
heavy_fraction <- setNames(c(0.7, 0.5, 0.3, 0.1, 0.01, 0.001), ratio_levels_main)
core_base <- c("7/3" = "#1F81BD", "1/1" = "#EB8124", "3/7" = "#B9B9B9",
               "1/9" = "#5DA5DA", "1/99" = "#60BD68", "0.1/99.9" = "#F17CB0")

stopifnot("PG.ProteinAccessions" %in% names(Pino))
stopifnot(!anyDuplicated(Pino$PG.ProteinAccessions))
# Preserve the original S1B channel-wise averaging (no paired-channel filter).
df_long <- Pino %>%
  pivot_longer(cols = matches("\\.PG\\.MS2Channel[12]$"),
               names_to = "RawName", values_to = "Intensity") %>%
  mutate(Group = str_match(RawName, "pSILAC\\.DIA_([BCDEIM])_")[, 2],
         Intensity_Type = if_else(str_detect(RawName, "MS2Channel1$"), "Light", "Heavy"),
         Ratio = unname(ratio_map[Group])) %>%
  filter(!is.na(Ratio))

# Verify that each standard has three input columns per channel.
input_counts <- df_long %>% distinct(Ratio, Intensity_Type, RawName) %>%
  count(Ratio, Intensity_Type)
stopifnot(nrow(input_counts) == 12L, all(input_counts$n == 3L))

df_mean <- df_long %>%
  group_by(PG.ProteinAccessions, Intensity_Type, Group, Ratio) %>%
  summarise(n_rep = sum(!is.na(Intensity)),
            MeanIntensity = if_else(n_rep >= 3, mean(Intensity, na.rm = TRUE), NA_real_),
            .groups = "drop")

df_norm <- df_mean %>%
  group_by(PG.ProteinAccessions, Intensity_Type) %>%
  mutate(ref_C = MeanIntensity[Group == "C"][1],
         log2Rel = log2(MeanIntensity / ref_C)) %>%
  ungroup() %>% filter(is.finite(log2Rel)) %>%
  mutate(Ratio = factor(Ratio, levels = ratio_levels_B),
         Intensity_Type = factor(Intensity_Type, levels = channel_order))

b_summary <- df_norm %>%
  group_by(Ratio, Intensity_Type) %>%
  summarise(n_proteins = n(), mean_log2 = mean(log2Rel), median_log2 = median(log2Rel),
            Q1 = quantile(log2Rel, 0.25), Q3 = quantile(log2Rel, 0.75), .groups = "drop") %>%
  mutate(theoretical_log2 = log2(2 * if_else(Intensity_Type == "Heavy",
                                             unname(heavy_fraction[as.character(Ratio)]),
                                             1 - unname(heavy_fraction[as.character(Ratio)]))),
         label = sprintf("%.2f\n(%.2f)", mean_log2, theoretical_log2),
         above = mean_log2 > 0 | (mean_log2 == 0 & Intensity_Type == "Heavy"),
         label_y = if_else(above, pmin(Q3 + 0.75, 2.05), pmax(Q1 - 0.75, -9.4)),
         label_vjust = if_else(above, 0, 1))

p_B <- ggplot(df_norm, aes(x = Ratio, y = log2Rel, fill = Intensity_Type)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.9), width = 0.65) +
  geom_text(data = b_summary,
            aes(x = Ratio, y = label_y, group = Intensity_Type, label = label, vjust = label_vjust),
            inherit.aes = FALSE, position = position_dodge(width = 0.9), size = 3.2, color = "black") +
  scale_fill_manual(values = c(Heavy = "#F14951", Light = "#66B2FF")) +
  coord_cartesian(ylim = c(-10.5, 2.5)) +
  labs(x = "H/L ratio", y = "log2 relative abundance", fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.justification = "right", axis.line = element_line(linewidth = 0.8),
        axis.text = element_text(size = 10), axis.title = element_text(size = 11),
        legend.text = element_text(size = 10))

# -------------------- S1C-D: Paired-channel coverage and CV --------------------
# For these panels, both channels must be present and positive in a replicate.
paired_wide <- df_long %>%
  mutate(sample_key = str_remove(RawName, "\\.PG\\.MS2Channel[12]$"),
         Intensity = suppressWarnings(as.numeric(Intensity)),
         Intensity = if_else(is.na(Intensity) | Intensity <= 0, NA_real_, Intensity)) %>%
  dplyr::select(PG.ProteinAccessions, Ratio, sample_key, Intensity_Type, Intensity) %>%
  pivot_wider(names_from = Intensity_Type, values_from = Intensity) %>%
  mutate(valid = is.finite(Light) & is.finite(Heavy),
         Light = if_else(valid, Light, NA_real_),
         Heavy = if_else(valid, Heavy, NA_real_),
         Total = Light + Heavy, HL = Heavy / Light)

safe_cv <- function(x, min_reps) {
  x <- x[is.finite(x)]
  if (length(x) < min_reps) return(NA_real_)
  m <- mean(x)
  if (!is.finite(m) || m == 0) return(Inf)
  stats::sd(x) / m * 100
}

# Calculate CVs for the exact set of proteins used in S1D.
cv_by_protein <- paired_wide %>%
  group_by(PG.ProteinAccessions, Ratio) %>%
  summarise(n_rep = sum(valid), CV_Light = safe_cv(Light, min_cv_reps),
            CV_Heavy = safe_cv(Heavy, min_cv_reps), CV_Total = safe_cv(Total, min_cv_reps),
            CV_HL = safe_cv(HL, min_cv_reps), .groups = "drop")

# S1C always requires three valid paired replicates for the CV threshold category.
dia_sum <- cv_by_protein %>%
  mutate(cv_ok = n_rep == 3L & if_all(c(CV_Light, CV_Heavy, CV_Total, CV_HL),
                                     ~ is.finite(.x) & .x < 20)) %>%
  group_by(Ratio) %>%
  summarise(n1 = sum(n_rep >= 1), n2 = sum(n_rep >= 2),
            n3 = sum(n_rep >= 3), n3cv = sum(cv_ok), .groups = "drop") %>%
  mutate(Ratio = factor(Ratio, levels = ratio_levels_main)) %>% arrange(Ratio)

occ_levels <- c("3(CV<20)", "3", "2", "1")
plot_df <- dia_sum %>%
  transmute(Ratio, `1` = n1 - n2, `2` = n2 - n3, `3` = n3 - n3cv, `3(CV<20)` = n3cv) %>%
  pivot_longer(-Ratio, names_to = "Occurrence", values_to = "Count") %>%
  mutate(Occurrence = factor(Occurrence, levels = occ_levels),
         fill_id = paste(Ratio, Occurrence, sep = "__")) %>%
  arrange(Ratio, Occurrence) %>% group_by(Ratio) %>%
  mutate(cum = cumsum(Count), y_mid = cum - Count / 2,
         seg_label = if_else(Count > 0, as.character(cum), "")) %>% ungroup()

fill_values <- unlist(lapply(ratio_levels_main, function(r) {
  col <- unname(core_base[r])
  vals <- c(col, colorspace::lighten(col, 0.20), colorspace::lighten(col, 0.35), colorspace::lighten(col, 0.55))
  setNames(vals, paste(r, occ_levels, sep = "__"))
}))
legend_breaks <- paste(ratio_levels_main[1], rev(occ_levels), sep = "__")
p_C <- ggplot(plot_df, aes(x = Ratio, y = Count, fill = fill_id)) +
  geom_col(aes(group = Occurrence), width = 0.8, position = position_stack(reverse = TRUE)) +
  geom_text(aes(y = y_mid, label = seg_label), size = 3) +
  scale_fill_manual(values = fill_values, breaks = legend_breaks, labels = rev(occ_levels),
                    name = "Occurrence", guide = guide_legend(override.aes = list(fill = c("grey85", "grey65", "grey55", "grey35")))) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "H/L ratio", y = "Protein count") + theme_classic() +
  theme(legend.position = "right", axis.line = element_line(linewidth = 0.8),
        axis.ticks = element_line(linewidth = 0.8), axis.ticks.length = grid::unit(0.18, "cm"),
        axis.text = element_text(size = 10), axis.title = element_text(size = 10))

metric_order <- c("Light", "Heavy", "Total", "H/L ratio")
metric_names <- c(CV_Light = "Light", CV_Heavy = "Heavy", CV_Total = "Total", CV_HL = "H/L ratio")
cv_all <- cv_by_protein %>%
  pivot_longer(cols = all_of(names(metric_names)), names_to = "Metric", values_to = "CV") %>%
  filter(is.finite(CV)) %>%
  mutate(Metric = factor(unname(metric_names[Metric]), levels = metric_order),
         Ratio = factor(Ratio, levels = ratio_levels_main))

make_cv_panel <- function(metric) {
  ggplot(filter(cv_all, Metric == metric), aes(x = Ratio, y = CV)) +
    geom_boxplot(width = 0.75, color = "black", fill = "#9ccea7", outlier.shape = NA) +
    stat_summary(fun = mean, geom = "point", color = "black", shape = 18, size = 2.6) +
    geom_hline(yintercept = 20, linetype = "dashed", linewidth = 0.6) +
    coord_cartesian(ylim = c(0, 100)) + scale_x_discrete(drop = FALSE) +
    labs(title = metric, x = "H/L ratio group", y = "CV (%)") + theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
          axis.line = element_line(linewidth = 0.8), axis.ticks = element_line(linewidth = 0.8),
          axis.ticks.length = grid::unit(0.18, "cm"), axis.text = element_text(size = 9),
          axis.title = element_text(size = 10), legend.position = "none")
}
p_D <- (make_cv_panel("Light") | make_cv_panel("Heavy")) /
       (make_cv_panel("Total") | make_cv_panel("H/L ratio"))

# -------------------- Export PDF plots --------------------
ggsave(file.path(output_dir, "Figure S1A.pdf"), p_A, width = 3.5, height = 3.6, units = "in")
ggsave(file.path(output_dir, "Figure S1B.pdf"), p_B, width = 7.5, height = 3.6, units = "in")
ggsave(file.path(output_dir, "Figure S1C.pdf"), p_C, width = 6.5, height = 4.3, units = "in")
ggsave(file.path(output_dir, "Figure S1D.pdf"), p_D, width = 7.5, height = 5.5, units = "in")
# Panel tags are added only to the combined PDF.
p_S1 <- ((p_A | p_B) + plot_layout(widths = c(1, 2))) /
        ((p_C | wrap_elements(full = p_D)) + plot_layout(widths = c(1, 1)))
p_S1 <- p_S1 + plot_layout(heights = c(1, 1.35)) + plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "Figure S1.pdf"), p_S1, width = 12, height = 9, units = "in")

# -------------------- Export Source Data (wide format) --------------------
pad_columns <- function(cols) {
  nmax <- max(lengths(cols))
  as.data.frame(lapply(cols, function(x) c(x, rep(NA_real_, nmax - length(x)))),
                check.names = FALSE)
}

# A: each bar is a single replicate, not a mean across replicates.
a_data <- incorp_by_rep %>% transmute(
  Replicate = as.character(replicate),
  `Plotted labeling efficiency (%)` = fully_labeled_eff * 100,
  `Number of unique stripped peptide sequences` = n_pep,
  `Fully labeled intensity sum` = sum_full,
  `Unlabeled intensity sum` = sum_unlab,
  `Partially labeled intensity sum` = sum_partial,
  `All forms intensity sum` = sum_all,
  `Efficiency excluding partial forms (%)` = original_eff * 100,
  `Efficiency including partial forms (%)` = all_forms_eff * 100)

# B: all finite values used in each boxplot, including values outside the view.
b_cols <- list()
for (r in ratio_levels_B) for (ch in channel_order) {
  key <- paste(r, ch, sep = " | ")
  b_cols[[key]] <- df_norm %>% filter(Ratio == r, Intensity_Type == ch) %>%
    arrange(PG.ProteinAccessions) %>% pull(log2Rel)
}
b_data <- pad_columns(b_cols)
# Summary on the same sheet includes the exact observed and theoretical labels.
b_stats <- b_summary %>% transmute(`H/L ratio` = as.character(Ratio), Channel = as.character(Intensity_Type),
                                    `n protein groups` = n_proteins,
                                    `Mean log2 relative abundance` = mean_log2,
                                    `Theoretical log2 relative abundance` = theoretical_log2,
                                    `Median log2 relative abundance` = median_log2)

# C: cumulative protein counts (the values printed in the bars).
c_data <- data.frame(Category = c("Detected in >=1 replicate", "Detected in >=2 replicates",
                                   "Detected in 3 replicates", "Detected in 3 replicates; all four CVs <20%"),
                     check.names = FALSE)
for (r in ratio_levels_main) {
  c_data[[r]] <- as.numeric(unlist(dia_sum[as.character(dia_sum$Ratio) == r,
                                         c("n1", "n2", "n3", "n3cv")], use.names = FALSE))
}

# D: all finite protein-group CVs used in the boxplots and mean diamonds.
d_cols <- list()
for (metric in metric_order) for (r in ratio_levels_main) {
  key <- paste(metric, r, sep = " | ")
  d_cols[[key]] <- cv_all %>% filter(Metric == metric, Ratio == r) %>%
    arrange(PG.ProteinAccessions) %>% pull(CV)
}
d_data <- pad_columns(d_cols)
d_stats <- cv_all %>% group_by(Metric, Ratio) %>%
  summarise(`n protein groups` = n(), `Mean CV (%)` = mean(CV), `Median CV (%)` = median(CV),
            .groups = "drop") %>% transmute(Metric = as.character(Metric), `H/L ratio` = as.character(Ratio),
                                            `n protein groups`, `Mean CV (%)`, `Median CV (%)`)

stopifnot(sum(!is.na(b_data)) == nrow(df_norm), sum(!is.na(d_data)) == nrow(cv_all))
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#E7EAF0", wrapText = TRUE, valign = "center")
write_panel <- function(sheet, description, data, summary = NULL) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, description, startRow = 1, colNames = FALSE)
  writeData(wb, sheet, data, startRow = 3, headerStyle = header_style, keepNA = FALSE)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = 23)
  setRowHeights(wb, sheet, rows = 3, heights = 48)
  if (!is.null(summary)) {
    start_col <- ncol(data) + 2L
    writeData(wb, sheet, summary, startRow = 3, startCol = start_col,
              headerStyle = header_style, keepNA = FALSE)
    setColWidths(wb, sheet, cols = start_col:(start_col + ncol(summary) - 1L), widths = 23)
  }
}
write_panel("Fig. S1a", paste0("Heavy fully labeled efficiency for each replicate; plotted denominator: ",
                               if (include_partial_in_denominator) "all peptide forms." else "fully labeled + unlabeled forms."), a_data)
write_panel("Fig. S1b", "Log2 relative abundance of protein groups normalized to the 1:1 standard; each column is an independent distribution. Blank cells are padding.", b_data, b_stats)
write_panel("Fig. S1c", "Cumulative protein-group counts with paired heavy and light quantitation; the CV threshold requires three valid replicates.", c_data)
setColWidths(wb, "Fig. S1c", cols = 1, widths = 56)
write_panel("Fig. S1d", paste0("Protein-group CV (%) distributions based on at least ", min_cv_reps,
                               " paired replicates; each column is an independent distribution. Blank cells are padding."), d_data, d_stats)
saveWorkbook(wb, file.path(output_dir, "Figure S1 Source Data.xlsx"), overwrite = TRUE)

# Print exact values for comparison with the original figure and legend.
print(a_data)
print(b_stats, n = Inf)
print(dia_sum, n = Inf)
print(d_stats, n = Inf)
print(p_S1)
message("Outputs saved under: ", normalizePath(output_dir))
