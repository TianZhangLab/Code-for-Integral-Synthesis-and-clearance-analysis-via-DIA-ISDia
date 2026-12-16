# Supplementary Figure S2 (A-B)
# Protein coverage at 48 h before and after CV < 20% filtering.
# Reproduce the original counts, save PDF plots and export Source Data.

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(openxlsx)

# -------------------- Input and output settings --------------------
# Use the original 48 h single-timepoint df2_cv, not df1, df3 or df4.
# Set this path to the original exported df2_cv CSV if it is elsewhere.
# If the CSV is absent, the script uses df2_cv from the current R session.
input_file <- "df2_cv.csv"
output_dir <- "Figure S2 outputs"

if (file.exists(input_file)) {
  df2_cv <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
} else if (!exists("df2_cv", inherits = TRUE)) {
  stop("Missing df2_cv. Load the original 48 h df2_cv object or set input_file to its CSV path.")
}

conditions <- c("DMSO", "Tm", "Th")
metrics_A <- c("Light", "Heavy", "Total")
metrics_B <- c("Light", "Heavy", "HL", "Total")
condition_map <- c(con = "DMSO", tun = "Tm", thg = "Th")
metric_map <- c(light = "Light", heavy = "Heavy", total = "Total", HL = "HL")
labels_A <- c(Light = "Light", Heavy = "Heavy", Total = "Total (H/L)")
labels_B <- c(Light = "Light", Heavy = "Heavy", HL = "H/L ratio", Total = "Total")
condition_colors <- c(DMSO = "#1F81BD", Tm = "#EB8124", Th = "#B9B9B9")
cv_threshold <- 20

required <- c("PG.ProteinAccessions", "PG.Genes", as.vector(outer(
  as.vector(outer(names(condition_map), names(metric_map), paste, sep = "_")),
  c("mean", "CV"), paste, sep = "_")))
missing_cols <- setdiff(required, names(df2_cv))
if (length(missing_cols)) stop("Missing required df2_cv columns: ", paste(missing_cols, collapse = ", "))
if (anyNA(df2_cv$PG.ProteinAccessions) || anyDuplicated(df2_cv$PG.ProteinAccessions)) {
  stop("Missing or duplicated protein-group identifiers. Check the original df2_cv before counting.")
}
if (!all(vapply(df2_cv[setdiff(required, c("PG.ProteinAccessions", "PG.Genes"))], is.numeric, logical(1)))) {
  stop("Mean and CV columns must be numeric.")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- Prepare mean and CV values --------------------
# The original S2 code uses precomputed mean and CV values in df2_cv.
# These means must have been calculated only when all three replicates
# were quantified; Total and H/L must be based on paired light/heavy values.
# This script preserves those original calculations and does not impute data.
summary_df <- df2_cv %>%
  dplyr::select(all_of(required)) %>%
  pivot_longer(
    cols = -all_of(c("PG.ProteinAccessions", "PG.Genes")),
    names_to = c("Condition", "Metric", ".value"),
    names_pattern = "^(con|tun|thg)_(light|heavy|total|HL)_(mean|CV)$"
  ) %>%
  dplyr::rename(Mean = mean) %>%
  mutate(
    Condition = factor(unname(condition_map[Condition]), levels = conditions),
    Metric = factor(unname(metric_map[Metric]), levels = metrics_B),
    present = !is.na(Mean),
    pass = !is.na(Mean) & !is.na(CV) & CV < cv_threshold
  )

# Check whether the two paired metrics share identical coverage before filtering.
paired_check <- summary_df %>%
  filter(Metric %in% c("Total", "HL")) %>%
  dplyr::select(PG.ProteinAccessions, Condition, Metric, present) %>%
  pivot_wider(names_from = Metric, values_from = present)
if (any(paired_check$Total != paired_check$HL)) {
  warning("Total and H/L coverage differ before CV filtering. Panel A uses Total, as in the original code; verify the combined Total (H/L) label.")
}

# -------------------- S2A and S2B: Protein counts --------------------
# Counts are based on the original present/pass definitions, not means of counts.
make_counts <- function(df, metrics, flag) {
  dat <- df %>% filter(Metric %in% metrics) %>%
    mutate(Metric = factor(as.character(Metric), levels = metrics))
  per_condition <- dat %>%
    group_by(Metric, Condition) %>%
    summarise(count = sum(.data[[flag]], na.rm = TRUE), .groups = "drop")
  overlap <- dat %>%
    group_by(PG.ProteinAccessions, Metric) %>%
    summarise(n_conditions = sum(.data[[flag]], na.rm = TRUE), .groups = "drop") %>%
    group_by(Metric) %>%
    summarise(overlap_count = sum(n_conditions == 3L), .groups = "drop")
  list(counts = per_condition, overlap = overlap)
}

counts_A <- make_counts(summary_df, metrics_A, "present")
counts_B <- make_counts(summary_df, metrics_B, "pass")

# -------------------- Plotting --------------------
# Preserve the original colors and count labels. Panel B follows the order
# in the submitted figure: Light, Heavy, H/L ratio, Total.
# The global upper limit follows the original code.
y_upper <- max(counts_A$counts$count, na.rm = TRUE) * 1.12

make_panel <- function(counts_obj, labels, panel, breaks, widths) {
  count_plot_df <- counts_obj$counts %>%
    mutate(Metric_label = factor(unname(labels[as.character(Metric)]), levels = unname(labels)))
  overlap_plot_df <- counts_obj$overlap %>%
    mutate(Metric_label = factor(unname(labels[as.character(Metric)]), levels = unname(labels)))

  p_counts <- ggplot(count_plot_df, aes(x = Condition, y = count, fill = Condition)) +
    geom_col(width = 0.75, color = NA) +
    geom_text(aes(label = count), vjust = -0.25, size = 3) +
    scale_fill_manual(values = condition_colors) +
    facet_wrap(~ Metric_label, nrow = 1) +
    scale_y_continuous(limits = c(0, y_upper), breaks = breaks,
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Protein count", tag = panel) +
    theme_classic(base_size = 10) +
    theme(axis.title = element_text(size = 9),
          axis.text = element_text(size = 9, color = "black"),
          legend.position = "none", strip.background = element_blank(),
          strip.text = element_text(size = 9, face = "bold"),
          plot.tag = element_text(face = "bold", size = 13),
          plot.margin = margin(5, 8, 5, 8))

  p_overlap <- ggplot(overlap_plot_df, aes(x = Metric_label, y = overlap_count)) +
    geom_col(width = 0.75, fill = "#6C63B5", color = NA) +
    geom_text(aes(label = overlap_count), vjust = -0.25, size = 3) +
    scale_y_continuous(limits = c(0, y_upper), breaks = breaks,
                       expand = expansion(mult = c(0, 0.02))) +
    labs(title = "Overlap", x = NULL, y = "Protein count") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.ticks.length = grid::unit(2, "mm"),
          plot.margin = margin(5, 8, 5, 8))

  (p_counts | p_overlap) + plot_layout(widths = widths)
}

p_S2A <- make_panel(counts_A, labels_A, "A", c(0, 2500, 5000, 7500), c(3, 1))
p_S2B <- make_panel(counts_B, labels_B, "B", c(0, 2000, 4000, 6000), c(4, 1.2))
p_S2 <- wrap_plots(p_S2A, p_S2B, ncol = 1)

ggsave(file.path(output_dir, "Figure S2A.pdf"), p_S2A, width = 8.5, height = 2.65, units = "in")
ggsave(file.path(output_dir, "Figure S2B.pdf"), p_S2B, width = 8.5, height = 2.65, units = "in")
ggsave(file.path(output_dir, "Figure S2.pdf"), p_S2, width = 8.5, height = 5.3, units = "in")

# -------------------- Source Data --------------------
# Export the counts actually plotted, not per-protein intensity records.
# Rows follow the metric order in the original figure; columns correspond to bars.
make_source <- function(counts_obj, labels) {
  counts_obj$counts %>%
    pivot_wider(names_from = Condition, values_from = count) %>%
    left_join(counts_obj$overlap, by = "Metric") %>%
    arrange(Metric) %>%
    mutate(Metric = unname(labels[as.character(Metric)])) %>%
    dplyr::rename(`Overlap (all three conditions)` = overlap_count) %>%
    dplyr::select(Metric, all_of(conditions), `Overlap (all three conditions)`)
}
source_A <- make_source(counts_A, labels_A)
source_B <- make_source(counts_B, labels_B)
stopifnot(nrow(source_A) == 3L, nrow(source_B) == 4L,
          all(source_A$`Overlap (all three conditions)` <= apply(source_A[conditions], 1, min)),
          all(source_B$`Overlap (all three conditions)` <= apply(source_B[conditions], 1, min)))

wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#E7EAF0", wrapText = TRUE, valign = "center")
write_panel <- function(sheet, description, data) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, description, startRow = 1, colNames = FALSE)
  writeData(wb, sheet, data, startRow = 3, headerStyle = header_style, keepNA = FALSE)
  setColWidths(wb, sheet, cols = 1:5, widths = c(23, 13, 13, 13, 29))
  setRowHeights(wb, sheet, rows = 3, heights = 30)
}
write_panel("Fig. S2a", "Protein counts at 48 h before CV filtering, including the overlap across DMSO, Tm and Th; non-missing precomputed means define coverage.", source_A)
write_panel("Fig. S2b", "Protein counts at 48 h after metric-specific CV < 20% filtering, including the overlap across DMSO, Tm and Th.", source_B)
saveWorkbook(wb, file.path(output_dir, "Figure S2 Source Data.xlsx"), overwrite = TRUE)

# -------------------- Compare with the supplied original figure --------------------
# These values are only a reproducibility check, never used to generate plots.
expected_A <- matrix(c(7829, 7720, 7731, 7338,
                       7872, 7697, 7730, 7343,
                       7811, 7678, 7694, 7265), byrow = TRUE, ncol = 4)
expected_B <- matrix(c(4667, 4249, 5846, 2825,
                       5824, 4730, 6406, 3491,
                       5812, 4828, 6608, 3628,
                       5632, 5653, 5892, 4370), byrow = TRUE, ncol = 4)
print(source_A)
print(source_B)
if (all(as.matrix(source_A[-1]) == expected_A) && all(as.matrix(source_B[-1]) == expected_B)) {
  message("All 28 protein counts match the supplied original Figure S2.")
} else {
  warning("Some counts differ from the original Figure S2. Check that df2_cv is the original single-timepoint dataset and that upstream filtering is unchanged.")
  print(as.matrix(source_A[-1]) - expected_A)
  print(as.matrix(source_B[-1]) - expected_B)
}
print(p_S2)
message("Outputs saved under: ", normalizePath(output_dir))
