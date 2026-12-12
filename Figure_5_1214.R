# Figure 5: ISDia manuscript revision
# Set the working directory to the extracted GitHub repository before running.
# Fig. 5a/b retain the original bubble plots.
# All underlying protein-group fold changes and exact counts are exported.

library(readxl)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)
library(pheatmap)
library(openxlsx)

dir.create("Figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Source Data", showWarnings = FALSE, recursive = TRUE)
dir.create("Figure5 audit", showWarnings = FALSE, recursive = TRUE)
path_df3_report <- "20250402_121853_0327_A012_IT3.5_combine_Report.tsv"
path_df4_report <- "20250420_162456_H730_SILAC_IT3.5_combined_Report.tsv"
stopifnot(file.exists(path_df3_report), file.exists(path_df4_report), dir.exists("CC"))
treat_colors <- c(DMSO = "#1F81BD", Tm = "#EB8124", Th = "#B9B9B9")

safe_mean3 <- function(x) if (sum(!is.na(x)) == 3) mean(x, na.rm = TRUE) else NA_real_
safe_se3   <- function(x) if (sum(!is.na(x)) == 3) sd(x, na.rm = TRUE) / sqrt(3) else NA_real_
safe_sum2  <- function(x, y) dplyr::if_else(!is.na(x) & !is.na(y), x + y, NA_real_)
safe_ratio <- function(num, den) dplyr::if_else(!is.na(num) & !is.na(den), num / den, NA_real_)
safe_cv    <- function(vec) {
  if (sum(!is.na(vec)) >= 3) sd(vec, na.rm = TRUE) / mean(vec, na.rm = TRUE) * 100 else NA_real_
}
safe_ttest_3 <- function(x, y) {
  if (sum(!is.na(x)) >= 3 && sum(!is.na(y)) >= 3) {
    tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
  } else {
    NA_real_
  }
}

# -----------------------------------------------------------------------------
# 3. Per-protein CV / log2FC / t-test table (Light, Heavy, Total, H/L)
#    Recompute directly from the DIA reports (section 3b).
# -----------------------------------------------------------------------------
calculate_cv <- function(df) {
  df %>%
    dplyr::mutate(
      con1_total = safe_sum2(con1_Channel1, con1_Channel2),
      con2_total = safe_sum2(con2_Channel1, con2_Channel2),
      con3_total = safe_sum2(con3_Channel1, con3_Channel2),
      tun1_total = safe_sum2(tun1_Channel1, tun1_Channel2),
      tun2_total = safe_sum2(tun2_Channel1, tun2_Channel2),
      tun3_total = safe_sum2(tun3_Channel1, tun3_Channel2),
      thg1_total = safe_sum2(thg1_Channel1, thg1_Channel2),
      thg2_total = safe_sum2(thg2_Channel1, thg2_Channel2),
      thg3_total = safe_sum2(thg3_Channel1, thg3_Channel2),
      
      con1_HL = safe_ratio(con1_Channel2, con1_Channel1),
      con2_HL = safe_ratio(con2_Channel2, con2_Channel1),
      con3_HL = safe_ratio(con3_Channel2, con3_Channel1),
      tun1_HL = safe_ratio(tun1_Channel2, tun1_Channel1),
      tun2_HL = safe_ratio(tun2_Channel2, tun2_Channel1),
      tun3_HL = safe_ratio(tun3_Channel2, tun3_Channel1),
      thg1_HL = safe_ratio(thg1_Channel2, thg1_Channel1),
      thg2_HL = safe_ratio(thg2_Channel2, thg2_Channel1),
      thg3_HL = safe_ratio(thg3_Channel2, thg3_Channel1)
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      con_light_mean = safe_mean3(dplyr::c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_mean = safe_mean3(dplyr::c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_mean = safe_mean3(dplyr::c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      con_light_SE   = safe_se3(dplyr::c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_SE   = safe_se3(dplyr::c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_SE   = safe_se3(dplyr::c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      
      con_heavy_mean = safe_mean3(dplyr::c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_mean = safe_mean3(dplyr::c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_mean = safe_mean3(dplyr::c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      con_heavy_SE   = safe_se3(dplyr::c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_SE   = safe_se3(dplyr::c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_SE   = safe_se3(dplyr::c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      
      con_total_mean = safe_mean3(dplyr::c_across(c(con1_total, con2_total, con3_total))),
      tun_total_mean = safe_mean3(dplyr::c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_mean = safe_mean3(dplyr::c_across(c(thg1_total, thg2_total, thg3_total))),
      con_total_SE   = safe_se3(dplyr::c_across(c(con1_total, con2_total, con3_total))),
      tun_total_SE   = safe_se3(dplyr::c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_SE   = safe_se3(dplyr::c_across(c(thg1_total, thg2_total, thg3_total))),
      
      con_HL_mean = safe_mean3(dplyr::c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_mean = safe_mean3(dplyr::c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_mean = safe_mean3(dplyr::c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      con_HL_SE   = safe_se3(dplyr::c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_SE   = safe_se3(dplyr::c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_SE   = safe_se3(dplyr::c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      
      con_light_CV = safe_cv(dplyr::c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_CV = safe_cv(dplyr::c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_CV = safe_cv(dplyr::c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      
      con_heavy_CV = safe_cv(dplyr::c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_CV = safe_cv(dplyr::c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_CV = safe_cv(dplyr::c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      
      con_total_CV = safe_cv(dplyr::c_across(c(con1_total, con2_total, con3_total))),
      tun_total_CV = safe_cv(dplyr::c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_CV = safe_cv(dplyr::c_across(c(thg1_total, thg2_total, thg3_total))),
      
      con_HL_CV = safe_cv(dplyr::c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_CV = safe_cv(dplyr::c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_CV = safe_cv(dplyr::c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      
      light_tun_vs_con = log2(tun_light_mean / con_light_mean),
      light_thg_vs_con = log2(thg_light_mean / con_light_mean),
      heavy_tun_vs_con = log2(tun_heavy_mean / con_heavy_mean),
      heavy_thg_vs_con = log2(thg_heavy_mean / con_heavy_mean),
      total_tun_vs_con = log2(tun_total_mean / con_total_mean),
      total_thg_vs_con = log2(thg_total_mean / con_total_mean),
      HL_tun_vs_con    = log2(tun_HL_mean / con_HL_mean),
      HL_thg_vs_con    = log2(thg_HL_mean / con_HL_mean),
      
      light_tun_vs_con_p = safe_ttest_3(dplyr::c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1)),
                                        dplyr::c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      light_thg_vs_con_p = safe_ttest_3(dplyr::c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1)),
                                        dplyr::c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      heavy_tun_vs_con_p = safe_ttest_3(dplyr::c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2)),
                                        dplyr::c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      heavy_thg_vs_con_p = safe_ttest_3(dplyr::c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2)),
                                        dplyr::c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      total_tun_vs_con_p = safe_ttest_3(dplyr::c_across(c(tun1_total, tun2_total, tun3_total)),
                                        dplyr::c_across(c(con1_total, con2_total, con3_total))),
      total_thg_vs_con_p = safe_ttest_3(dplyr::c_across(c(thg1_total, thg2_total, thg3_total)),
                                        dplyr::c_across(c(con1_total, con2_total, con3_total))),
      HL_tun_vs_con_p = safe_ttest_3(dplyr::c_across(c(tun1_HL, tun2_HL, tun3_HL)),
                                     dplyr::c_across(c(con1_HL, con2_HL, con3_HL))),
      HL_thg_vs_con_p = safe_ttest_3(dplyr::c_across(c(thg1_HL, thg2_HL, thg3_HL)),
                                     dplyr::c_across(c(con1_HL, con2_HL, con3_HL)))
    ) %>%
    dplyr::ungroup()
}

# -----------------------------------------------------------------------------
# 3b. Recompute from original DIA reports (no local cached CSV required)
# -----------------------------------------------------------------------------
read_and_rename_report <- function(path) {
  read.delim(path, header = TRUE, sep = "\t") %>%
    dplyr::rename_with(
      ~ gsub("X\\.[0-9]+\\.\\.[0-9]+_(con|tun|thg)([0-9]).*MS2Channel([0-9])",
             "\\1\\2_Channel\\3", .x),
      dplyr::starts_with("X.")
    )
}
df3 <- read_and_rename_report(path_df3_report)
df4 <- read_and_rename_report(path_df4_report)
df3_cv <- calculate_cv(df3)
df4_cv <- calculate_cv(df4)


# read CC files
file_list <- list.files(
  "CC",
  pattern = "\\.xlsx$", full.names = TRUE
)

cc_proteins <- file_list %>%
  set_names(~ tolower(tools::file_path_sans_ext(basename(.x)))) %>%
  map(read_excel)

cc_combined <- imap_dfr(cc_proteins, ~ {
  df <- .x
  comp_name <- .y
  df %>%
    mutate(
      `PG.ProteinAccessions` = as.character(`Entry`),
      cellular_compartment = comp_name
    ) %>%
    dplyr::select(`PG.ProteinAccessions`, cellular_compartment)
})

stopifnot(length(cc_proteins) == 12L)
cc_levels <- c("Chromatin", "Cytoplasm", "Cytosol", "Peroxisome", "Proteasome", "Lysosome", "Nucleus", "PM", "Golgi", "ER", "Mito", "Cytoribosome")
cc_label <- function(x) dplyr::recode(stringr::str_to_title(x), "Pm" = "PM", "Er" = "ER")
write.csv(cc_combined, "Figure5 audit/CC_accession_mapping.csv", row.names = FALSE)
write.csv(data.frame(File = basename(file_list), Source = "UniProt-format export; release, query and download date to be confirmed", MD5 = unname(tools::md5sum(file_list))), "Figure5 audit/CC_files.csv", row.names = FALSE)

plot_cc_bubble_WT <- function(df, df_name, treatment = c("thg", "tun")) {
  treatment <- match.arg(treatment)
  
  light_col <- paste0("light_", treatment, "_vs_con")
  heavy_col <- paste0("heavy_", treatment, "_vs_con")
  total_col <- paste0("total_", treatment, "_vs_con")
  hl_col    <- paste0("HL_", treatment, "_vs_con")
  
  process_subset <- function(cc_name, df) {
    subset_prots <- cc_proteins[[cc_name]]$Entry
    
    df_sub <- df %>%
      filter(PG.ProteinAccessions %in% subset_prots)
    
    n_light <- sum(!is.na(df_sub[[light_col]]))
    n_heavy <- sum(!is.na(df_sub[[heavy_col]]))
    n_total <- sum(!is.na(df_sub[[total_col]]))
    n_hl    <- sum(!is.na(df_sub[[hl_col]]))
    
    tibble(
      n_proteins = nrow(df_sub),
      
      light_mean   = mean(df_sub[[light_col]], na.rm = TRUE),
      light_se     = ifelse(n_light > 1, sd(df_sub[[light_col]], na.rm = TRUE) / sqrt(n_light), NA_real_),
      light_median = median(df_sub[[light_col]], na.rm = TRUE),
      
      heavy_mean   = mean(df_sub[[heavy_col]], na.rm = TRUE),
      heavy_se     = ifelse(n_heavy > 1, sd(df_sub[[heavy_col]], na.rm = TRUE) / sqrt(n_heavy), NA_real_),
      heavy_median = median(df_sub[[heavy_col]], na.rm = TRUE),
      
      total_mean   = mean(df_sub[[total_col]], na.rm = TRUE),
      total_se     = ifelse(n_total > 1, sd(df_sub[[total_col]], na.rm = TRUE) / sqrt(n_total), NA_real_),
      total_median = median(df_sub[[total_col]], na.rm = TRUE),
      
      hl_mean      = mean(df_sub[[hl_col]], na.rm = TRUE),
      hl_se        = ifelse(n_hl > 1, sd(df_sub[[hl_col]], na.rm = TRUE) / sqrt(n_hl), NA_real_),
      hl_median    = median(df_sub[[hl_col]], na.rm = TRUE),
      
      CC = cc_label(cc_name)
    )
  }
  
  all_summary <- map_dfr(names(cc_proteins), ~ process_subset(.x, df))
  
  df_name_map <- list(
    "df3_cv" = "WT",
    "df4_cv" = expression("PERK"^"-/-")
  )
  
  treat_label <- ifelse(treatment == "tun", "Tm", "Th")
  
  title_expr <- if (df_name %in% names(df_name_map)) {
    substitute(group ~ x * "/DMSO", list(
      group = df_name_map[[df_name]],
      x = treat_label
    ))
  } else {
    paste0(df_name, " ", treat_label, "/DMSO")
  }
  
  p <- ggplot(all_summary, aes(x = heavy_median, y = light_median)) +
    geom_errorbar(
      aes(
        xmin = heavy_median - heavy_se,
        xmax = heavy_median + heavy_se
      ),
      orientation = "y",
      height = 0.03,
      color = "gray25"
    ) +
    geom_errorbar(
      aes(
        ymin = light_median - light_se,
        ymax = light_median + light_se
      ),
      width = 0.01,
      color = "gray25"
    ) +
    geom_point(aes(size = hl_median, color = total_median), alpha = 0.8) +
    geom_text(aes(label = n_proteins), vjust = 0.5, hjust = 0.5, size = 3) +
    ggrepel::geom_text_repel(
      data = all_summary %>%
        filter(!is.na(light_median), !is.na(heavy_median)),
      aes(label = CC, x = heavy_median, y = light_median),
      size = 3,
      box.padding = 0.4,
      point.padding = 0.3,
      max.overlaps = Inf,
      segment.color = "gray60"
    ) +
    scale_x_continuous(limits = c(-0.75, -0.05)) +
    scale_y_continuous(limits = c(0.2, 0.75)) +
    scale_size(
      range = c(4, 12),
      limits = c(-1.3, -0.5),
      name = "H/L ratio"
    ) +
    scale_color_gradient(
      low = "#6baed6",
      high = "#cb181d",
      name = bquote("Total log"[2] * "(FC)"),
      limits = c(0, 0.4),
      oob = squish
    ) +
    ggtitle(title_expr) +
    labs(
      x = expression("Heavy log"[2] * "(FC)"),
      y = expression("Light log"[2] * "(FC)")
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      axis.line = element_line(color = "black"),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 8),
      legend.position = "top",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", size = 10, hjust = 0.5)
    )
  

  
  return(p)
}

# Figure 5a/b: original bubble plots.
p_5a <- plot_cc_bubble_WT(df3_cv, "df3_cv", "thg")
p_5b <- plot_cc_bubble_WT(df4_cv, "df4_cv", "thg")

# Underlying values for Source Data; no change to the original fold changes
# or compartment membership.
metrics5 <- c(Light = "light_thg_vs_con", Heavy = "heavy_thg_vs_con", `H+L` = "total_thg_vs_con", `H/L` = "HL_thg_vs_con")
compartment_values5 <- function(df) {
  map_dfr(names(cc_proteins), function(cc) {
    df %>% filter(PG.ProteinAccessions %in% cc_proteins[[cc]]$Entry) %>%
      dplyr::select(PG.ProteinAccessions, all_of(unname(metrics5))) %>%
      mutate(Compartment = cc_label(cc))
  }) %>%
    pivot_longer(all_of(unname(metrics5)), names_to = "Metric", values_to = "log2FC") %>%
    mutate(Metric = factor(names(metrics5)[match(Metric, metrics5)], levels = names(metrics5)),
           Compartment = factor(Compartment, levels = cc_levels)) %>%
    filter(is.finite(log2FC))
}
a_values5 <- compartment_values5(df3_cv)
b_values5 <- compartment_values5(df4_cv)
compartment_summary5 <- function(dat) {
  dat %>% group_by(Compartment, Metric) %>% summarise(n = n(), median = median(log2FC),
    mean = mean(log2FC), SD = sd(log2FC), SEM = SD / sqrt(n), .groups = "drop")
}
a_stats5 <- compartment_summary5(a_values5)
b_stats5 <- compartment_summary5(b_values5)
# Distinguish the displayed count from each metric's actual sample size.
add_bubble_counts5 <- function(stats, p) {
  counts <- p$data %>% transmute(Compartment = factor(CC, levels = cc_levels),
                                 Bubble_label_count = n_proteins)
  stats %>% left_join(counts, by = "Compartment")
}
a_stats5 <- add_bubble_counts5(a_stats5, p_5a)
b_stats5 <- add_bubble_counts5(b_stats5, p_5b)

#ATAD3A single protein Q9NVI7
plot_protein_expression_facet <- function(df_list, df_names, protein_id) {
  combined_df <- map2_dfr(df_list, df_names, function(df, name) {
    df %>%
      filter(grepl(protein_id, PG.ProteinAccessions)) %>%
      mutate(source = name)
  })
  
  stopifnot(nrow(combined_df) == length(df_names), all(table(combined_df$source) == 1L))
  gene_name <- combined_df$PG.Genes[1]
  pts <- combined_df %>%
    dplyr::select(source, matches("^(con|tun|thg)[123]_total$")) %>%
    pivot_longer(-source, names_to = c("condition", "replicate"),
                 names_pattern = "(con|tun|thg)([123])_total", values_to = "Intensity") %>%
    mutate(condition = factor(condition, levels = c("con", "tun", "thg"), labels = c("DMSO", "Tm", "Th")),
           x_point = as.numeric(condition) + c(-0.12, 0, 0.12)[as.integer(replicate)])
  
  protein_long <- combined_df %>%
    dplyr::select(source,
           con_total_mean, tun_total_mean, thg_total_mean,
           con_total_SE, tun_total_SE, thg_total_SE,
           total_tun_vs_con_p, total_thg_vs_con_p) %>%
    pivot_longer(
      cols = -c(source, total_tun_vs_con_p, total_thg_vs_con_p),
      names_to = c("condition", "stat"),
      names_pattern = "(con|tun|thg)_total_(mean|SE)",
      values_to = "value"
    ) %>%
    pivot_wider(names_from = stat, values_from = value) %>%
    mutate(
      condition = factor(condition, levels = c("con", "tun", "thg"), labels = c("DMSO", "Tm", "Th")),
      channel = "Total"
    )
  
  protein_long <- protein_long %>%
    mutate(
      p_label = case_when(
        condition == "Tm" & total_tun_vs_con_p < 0.001 ~ "***",
        condition == "Tm" & total_tun_vs_con_p < 0.01 ~ "**",
        condition == "Tm" & total_tun_vs_con_p < 0.05 ~ "*",
        condition == "Th" & total_thg_vs_con_p < 0.001 ~ "***",
        condition == "Th" & total_thg_vs_con_p < 0.01 ~ "**",
        condition == "Th" & total_thg_vs_con_p < 0.05 ~ "*",
        TRUE ~ ""
      )
    )
  
  protein_long <- protein_long %>%
    left_join(pts %>% group_by(source, condition) %>% summarise(max_rep = max(Intensity, na.rm = TRUE), .groups = "drop"), by = c("source", "condition")) %>%
    mutate(y_label = pmax(mean + SE, max_rep) + max(mean, na.rm = TRUE) * 0.035)
  p <- ggplot(protein_long, aes(x = condition, y = mean, fill = condition)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    geom_errorbar(aes(ymin = mean - SE, ymax = mean + SE),
                  position = position_dodge(width = 0.8), width = 0.1) +
    geom_point(data = pts, aes(x = condition, y = Intensity), inherit.aes = FALSE,
               position = position_jitter(width = 0.12, height = 0, seed = 5),
               shape = 16, color = "black", size = 1.5) +
    geom_text(aes(label = p_label, y = y_label),
              size = 6, vjust = 0) +
    coord_cartesian(ylim = c(0, max(c(protein_long$mean + protein_long$SE, pts$Intensity), na.rm = TRUE) * 1.2)) +
    facet_wrap(~source) +
    labs(
      title = gene_name,
      y = "Intensity"
    ) +
    scale_fill_manual(values = treat_colors) +
    theme_classic() +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 10),
      axis.text = element_text(size = 10),
      strip.text = element_text(size = 10, face = "bold"),
      legend.position = "none",
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      panel.spacing = unit(1, "cm")
    )
  
  return(p)
}
p_facet <- plot_protein_expression_facet(
  df_list = list(df3_cv, df4_cv),
  df_names = c("WT", "PERK-/-"),
  protein_id = "Q9NVI7"
)
print(p_facet)


#WT AND PERK KO CC comparison
df_cc_combined <- map_dfr(names(cc_proteins), function(cc_name) {
  prot_list <- cc_proteins[[cc_name]]$Entry
  
  df3_cv %>%
    filter(PG.ProteinAccessions %in% prot_list) %>%
    mutate(CC = recode(str_to_title(cc_name),
                       "Pm" = "PM",
                       "Er" = "ER",
                       "Mito" = "Mito"))
})

df_cc_combine_730 <- map_dfr(names(cc_proteins), function(cc_name) {
  prot_list <- cc_proteins[[cc_name]]$Entry
  
  df4_cv %>%
    filter(PG.ProteinAccessions %in% prot_list) %>%
    mutate(CC = recode(str_to_title(cc_name),
                       "Pm" = "PM",
                       "Er" = "ER",
                       "Mito" = "Mito"))
})
df_cc_combined <- df_cc_combined %>% mutate(Group = "WT")
df_cc_combine_730 <- df_cc_combine_730 %>% mutate(Group = "730")

df_cc_all <- bind_rows(df_cc_combined, df_cc_combine_730)

df_long <- df_cc_all %>%
  pivot_longer(
    cols = c(light_thg_vs_con, heavy_thg_vs_con, total_thg_vs_con, HL_thg_vs_con,
             light_tun_vs_con, heavy_tun_vs_con, total_tun_vs_con, HL_tun_vs_con),
    names_to = "Type",
    values_to = "log2FC"
  ) %>%
  mutate(
    
    Treatment = if_else(str_detect(Type, "_thg_"), "Thapsigargin", "Tunicamycin"),
    Type = case_when(
      str_detect(Type, "light_") ~ "Light",
      str_detect(Type, "heavy_") ~ "Heavy",
      str_detect(Type, "total_") ~ "Total",
      str_detect(Type, "HL_")    ~ "H/L"
    ),
    Type = factor(Type, levels = c("Light", "Heavy", "Total", "H/L")),
    Treatment = factor(Treatment, levels = c("Tunicamycin", "Thapsigargin")),
    CC = factor(CC, levels = c("Chromatin","Cytoplasm","Cytosol","Peroxisome","Proteasome","Lysosome", "Nucleus", "PM", "Golgi", "ER", "Mito", "Cytoribosome"))
  )



#t test paired
plot_box_by_type_compare_pair <- function(df_long, type_label, treatment_label) {
  
  df_subset <- df_long %>%
    filter(Type == type_label, Treatment == treatment_label)
  
  df_paired <- df_subset %>%
    filter(!is.na(log2FC)) %>%
    dplyr::select(PG.ProteinAccessions, CC, Group, log2FC) %>%
    pivot_wider(names_from = Group, values_from = log2FC) %>%
    filter(!is.na(WT), !is.na(`730`))
  
  signif_data <- df_paired %>%
    group_by(CC) %>%
    summarise(
      p_value = tryCatch(
        t.test(WT, `730`, paired = TRUE, alternative = "greater")$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      label = case_when(
        is.na(p_value) ~ "ns",
        p_value <= 0.001 ~ "***",
        p_value <= 0.01 ~ "**",
        p_value <= 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )
  
  count_data <- df_paired %>%
    pivot_longer(cols = c(WT, `730`), names_to = "Group", values_to = "log2FC") %>%
    group_by(CC, Group) %>%
    summarise(n = n(), .groups = "drop")
  df_plot <- df_paired %>%
    pivot_longer(cols = c(WT, `730`), names_to = "Group", values_to = "log2FC")
  
  p <- ggplot(df_plot, aes(x = CC, y = log2FC, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, position = position_dodge(0.75)) +
    stat_summary(fun = median, geom = "point", shape = 18, size = 2, color = "black",
                 position = position_dodge(0.75)) +
    geom_text(data = signif_data,
              aes(x = CC, y = 2.1, label = label),
              inherit.aes = FALSE,
              size = 4, color = "black") +
    scale_fill_manual(values = c("WT" = "#009ADE", "730" = "#Ff1f5b")) +
    coord_cartesian(ylim = c(-2.5, 2.5))+
    labs(
      title = type_label,
      x = NULL,
      y = paste0(treatment_label, " log2 FC"),
      fill = "Group"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid = element_blank()
    )
  
  return(p)
}
p_5c <- plot_box_by_type_compare_pair(df_long, type_label = "Heavy", treatment_label = "Thapsigargin")


#Mito
#----
Mito <- cc_proteins[["mito"]]

Mito_WT<- df3_cv%>%
  filter(PG.ProteinAccessions%in% Mito $Entry)

Mito_730<- df4_cv%>%
  filter(PG.ProteinAccessions%in% Mito $Entry)



plot_Mito_bubble <- function(Mito_df, df_name, treatment = c("thg", "tun")) {
  treatment <- match.arg(treatment)
  
  light_col  <- paste0("light_", treatment, "_vs_con")
  heavy_col  <- paste0("heavy_", treatment, "_vs_con")
  total_col  <- paste0("total_", treatment, "_vs_con")
  total_p_col <- paste0("total_", treatment, "_vs_con_p")
  hl_col     <- paste0("HL_", treatment, "_vs_con")
  
  df_name_map <- list(
    "df3_cv" = "WT",
    "df4_cv" = expression("PERK"^"-/-")
  )
  
  treat_label <- ifelse(treatment == "tun", "Tm", "Th")
  
  title_expr <- if (df_name %in% names(df_name_map)) {
    substitute(group ~ x * "/DMSO", list(
      group = df_name_map[[df_name]],
      x = treat_label
    ))
  } else {
    paste0(df_name, " ", treat_label, "/DMSO")
  }
  
  Mito_df <- Mito_df %>%
    filter(!is.na(.data[[hl_col]])) %>%
    mutate(
      HL_bin = cut(
        .data[[hl_col]],
        breaks = c(-Inf, -5, -2.5, 0, Inf),
        labels = c("H/L < -5", "-5 <= H/L < -2.5", "-2.5 <= H/L < 0", "H/L >= 0"),
        right = FALSE
      ),
      Total_group = case_when(
        .data[[total_col]] > 0.58  & .data[[total_p_col]] < 0.05 ~ "Up",
        .data[[total_col]] < -0.58 & .data[[total_p_col]] < 0.05 ~ "Down",
        TRUE ~ "Not sig"
      ),
      draw_order = case_when(
        Total_group == "Not sig" ~ 1,
        Total_group %in% c("Up", "Down") ~ 2
      )
    ) %>%
    arrange(draw_order)
  
  ggplot(Mito_df, aes(x = .data[[heavy_col]], y = .data[[light_col]])) +
    geom_point(
      aes(shape = HL_bin, color = Total_group),
      size = 2.5, alpha = 0.8
    ) +
    scale_shape_manual(values = c(15, 16, 17, 18)) +
    scale_color_manual(
      values = c(
        "Up" = "#C07161",
        "Down" = "#B9A8D1",
        "Not sig" = "grey80"
      ),
      name = "Total"
    ) +
    scale_x_continuous(limits = c(-2.4, 3.3)) +
    scale_y_continuous(limits = c(-2, 3.5), breaks = c(-2, 0, 2)) +
    labs(
      x = expression("Heavy log"[2] * "(FC)"),
      y = expression("Light log"[2] * "(FC)"),
      title = title_expr,
      shape = "H/L ratio bin"
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      axis.line = element_line(color = "black"),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 8),
      legend.position = "top",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", size = 8, hjust = 0.5)
    )
}
p_5e_WT <- plot_Mito_bubble(Mito_WT, df_name = "df3_cv", treatment = "thg")
p_5e_KO <- plot_Mito_bubble(Mito_730, df_name = "df4_cv", treatment = "thg")
p_5e <- p_5e_WT + p_5e_KO + plot_layout(ncol = 2)
if (interactive()) try(print(p_5e), silent = TRUE)


# PDF and Source Data export: Fig. 5a-e
save_plot5 <- function(name, p, width, height) {
  ggsave(file.path("Figures", paste0(name, ".pdf")), plot = p, width = width, height = height,
         units = "in", device = grDevices::pdf, useDingbats = FALSE)
}
save_plot5("Fig. 5a", p_5a, 6, 5)
save_plot5("Fig. 5b", p_5b, 6, 5)
save_plot5("Fig. 5c", p_5c, 10, 4)
save_plot5("Fig. 5d", p_facet, 5, 4)
save_plot5("Fig. 5e", p_5e, 10, 4)

# Original paired test, with exact sample size and P value.
paired_stats5 <- function(dat, group_col) {
  dat %>% group_by(.data[[group_col]]) %>% summarise(
    n_pairs = n(), WT_mean = mean(WT), PERK_mean = mean(`730`),
    P_value = tryCatch(t.test(WT, `730`, paired = TRUE, alternative = "greater")$p.value, error = function(e) NA_real_),
    .groups = "drop")
}
c_pairs5 <- df_long %>% filter(Type == "Heavy", Treatment == "Thapsigargin", !is.na(log2FC)) %>%
  dplyr::select(PG.ProteinAccessions, CC, Group, log2FC) %>%
  pivot_wider(names_from = Group, values_from = log2FC) %>%
  filter(!is.na(WT), !is.na(`730`))
c_stats5 <- paired_stats5(c_pairs5, "CC")

# Source Data for ATAD3A: one row per genotype/condition, each replicate in a column.
d_values5 <- map2_dfr(list(df3_cv, df4_cv), c("WT", "PERK-/-"), function(dat, genotype) {
  row <- dat %>% filter(grepl("Q9NVI7", PG.ProteinAccessions))
  stopifnot(nrow(row) == 1L)
  map_dfr(c("con", "tun", "thg"), function(tr) {
    x <- as.numeric(unlist(row[1, paste0(tr, 1:3, "_total")], use.names = FALSE))
    tibble(Genotype = genotype, Condition = c(con = "DMSO", tun = "Tm", thg = "Th")[[tr]],
      Replicate_1 = x[1], Replicate_2 = x[2], Replicate_3 = x[3], n = sum(!is.na(x)),
      Mean = row[[paste0(tr, "_total_mean")]], SEM = row[[paste0(tr, "_total_SE")]],
      P_value_vs_DMSO = if (tr == "con") NA_real_ else row[[paste0("total_", tr, "_vs_con_p")]])
  })
})
e_values5 <- bind_rows(WT = p_5e_WT$data, `PERK-/-` = p_5e_KO$data, .id = "Genotype") %>%
  transmute(Genotype, Protein_ID = PG.ProteinAccessions, Gene = PG.Genes,
    Heavy = heavy_thg_vs_con, Light = light_thg_vs_con, `H+L` = total_thg_vs_con, `H/L` = HL_thg_vs_con,
    Total_P = total_thg_vs_con_p, H_L_bin = as.character(HL_bin), Total_group,
    Displayed = is.finite(Heavy) & is.finite(Light) & between(Heavy, -2.4, 3.3) & between(Light, -2, 3.5))

# Write each panel to its own sheet. No freeze panes.
wb5 <- openxlsx::createWorkbook()
header5 <- openxlsx::createStyle(textDecoration = "bold")
add_panel5 <- function(panel, note) {
  sh <- paste0("Fig. 5", panel)
  openxlsx::addWorksheet(wb5, sh)
  openxlsx::writeData(wb5, sh, note, startRow = 1, colNames = FALSE)
  sh
}
write_block5 <- function(sh, dat, row = 3L, col = 1L) {
  dat <- as.data.frame(dat)
  if (ncol(dat) == 0L) return(invisible(NULL))
  openxlsx::writeData(wb5, sh, dat, startRow = row, startCol = col, headerStyle = header5, keepNA = FALSE)
  openxlsx::setColWidths(wb5, sh, cols = col + seq_len(ncol(dat)) - 1L,
    widths = pmin(36, pmax(13, nchar(names(dat)) + 2)))
}
wide_columns5 <- function(values) {
  k <- max(lengths(values))
  as.data.frame(lapply(values, function(x) { length(x) <- k; x }), check.names = FALSE)
}
compartment_wide5 <- function(dat) {
  cols <- list()
  for (m in names(metrics5)) for (cc in cc_levels) {
    cols[[paste(cc, m, sep = " | ")]] <- dat$log2FC[dat$Compartment == cc & dat$Metric == m]
  }
  wide_columns5(cols)
}
for (panel in c("a", "b")) {
  dat <- if (panel == "a") a_values5 else b_values5
  stats <- if (panel == "a") a_stats5 else b_stats5
  sh <- add_panel5(panel, "Th/DMSO protein-group log2 fold changes underlying the bubble plot. Each column is a separate distribution; no row matching across columns. Summary includes metric-specific n, median, mean, SD, SEM, and the total matched protein-group count shown on each bubble. Error bars are median +/- SEM for Light and Heavy.")
  write_block5(sh, stats)
  write_block5(sh, compartment_wide5(dat), nrow(stats) + 6L)
}
sh <- add_panel5("c", "Heavy Th/DMSO. Paired protein groups (WT > PERK-/-), one-sided paired t-tests, unadjusted. All paired data, including values beyond the visible y-axis.")
write_block5(sh, c_stats5)
# Within each compartment, retain paired identifiers and both fold changes.
c_cols5 <- list()
for (cc in cc_levels) {
  d <- c_pairs5 %>% filter(CC == cc)
  c_cols5[[paste(cc, "Protein ID", sep = " | ")]] <- as.character(d$PG.ProteinAccessions)
  c_cols5[[paste(cc, "WT", sep = " | ")]] <- d$WT
  c_cols5[[paste(cc, "PERK-/-", sep = " | ")]] <- d$`730`
}
write_block5(sh, wide_columns5(c_cols5), nrow(c_stats5) + 6L)
sh <- add_panel5("d", "ATAD3A (Q9NVI7), H+L intensity. Three biological replicates per condition. Two-sided Welch t-tests versus DMSO, unadjusted.")
write_block5(sh, d_values5)
sh <- add_panel5("e", "Mitochondrial protein-group scatter data, all points and classification. P values are unadjusted two-sided Welch t-tests. Displayed indicates points within original plot axes.")
for (i in seq_along(c("WT", "PERK-/-"))) {
  g <- c("WT", "PERK-/-")[i]
  write_block5(sh, filter(e_values5, Genotype == g), 3L, 1L + (i - 1L) * (ncol(e_values5) + 1L))
}
openxlsx::saveWorkbook(wb5, "Source Data/Figure 5 Source Data partial.xlsx", overwrite = TRUE)
write.csv(a_stats5, "Figure5 audit/Fig5a_n_summary.csv", row.names = FALSE)
write.csv(b_stats5, "Figure5 audit/Fig5b_n_summary.csv", row.names = FALSE)
write.csv(c_stats5, "Figure5 audit/Fig5c_p_values.csv", row.names = FALSE)
write.csv(d_values5, "Figure5 audit/Fig5d_p_values.csv", row.names = FALSE)


#Mito total up in WT GO 
Mito_t_up <- df3_cv%>%
  filter(PG.ProteinAccessions%in% Mito $Entry)%>%
  filter(total_thg_vs_con>0.58& total_thg_vs_con_p<0.05)

go_audit5 <- list()
run_go_analysis <- function(df, title_text = "Input") {
  prot_ids <- df$PG.ProteinAccessions
  prot_ids_clean <- sub(";.*", "", prot_ids)
  
  id_map <- bitr(prot_ids_clean, fromType = "UNIPROT",
                 toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  if (nrow(id_map) == 0) return(NULL)
  
  go_result <- enrichGO(
    gene = id_map$ENTREZID,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE
  )
  
  go_audit5[[title_text]] <<- list(proteins = df %>% dplyr::select(PG.ProteinAccessions, PG.Genes, total_thg_vs_con, total_thg_vs_con_p), mapping = id_map, background = go_result@universe, full_results = go_result@result)
  if (!"FoldEnrichment" %in% names(go_result@result)) {
    ratio_value <- function(x) vapply(strsplit(as.character(x), "/", fixed = TRUE), function(v) as.numeric(v[1]) / as.numeric(v[2]), numeric(1))
    go_result@result$FoldEnrichment <- ratio_value(go_result@result$GeneRatio) / ratio_value(go_result@result$BgRatio)
    go_audit5[[title_text]]$full_results <<- go_result@result
  }
  go_filtered <- go_result@result %>%
    filter(p.adjust < 0.05) %>%
    mutate(Source = title_text)
  
  if (nrow(go_filtered) == 0) return(NULL)
  
  return(go_filtered)
}
Mito_go <- run_go_analysis(Mito_t_up, "WT_up")

plot_go_bubble_up <- function(go_df, top_n = 10, title_text = "GO Enrichment Bubble Plot") {
  if (is.null(go_df)) {
    message("No GO terms to plot.")
    return(NULL)
  }
  
  go_top <- go_df %>%
    arrange(p.adjust) %>%
    slice_head(n = top_n) %>%
    mutate(
      log_p = -log10(p.adjust),
      Description = factor(Description, levels = rev(Description))
    )
  
  ggplot(go_top, aes(x = FoldEnrichment, y = Description, size = Count)) +
    geom_point(aes(fill = log_p), shape = 21, color = "black", alpha = 0.8) +
    scale_fill_gradient(low = "#e8c7bf", high = "#8F3E31", name = "-log10(p.adjust)") +
    scale_size_continuous(name = "Gene Count") +
    labs(
      title = title_text,
      x = "Fold Enrichment",  
      y = "GO Term"
    ) +
    scale_x_continuous(limits = c(5, 30)) + 
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black"),  
      axis.line = element_line(color = "black"), 
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 12),
      plot.title = element_blank(),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 9)
    )
}
p_5f <- plot_go_bubble_up(Mito_go, top_n = 10, title_text = "Top GO Terms (BP)")


#Heatmap
heatmap_data5 <- list()
heatmap_plot5 <- list()
plot_one_heatmap_per_go <- function(go_ids, Mito_go, Mito_WT, Mito_730) {
  for (go_id in go_ids) {
    
    # 1. Get genes for this GO term
    go_genes_to_label <- Mito_go %>%
      filter(ID == go_id) %>%
      pull(geneID) %>%
      strsplit("/") %>%
      unlist() %>%
      unique()
    
    if (length(go_genes_to_label) == 0) {
      message("No genes found for ", go_id)
      next
    }
    
    # 2. Extract WT and PERK data
    heatmap_df <- full_join(
      Mito_WT %>%
        dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
        dplyr::rename(
          heavy_WT = heavy_thg_vs_con,
          light_WT = light_thg_vs_con
        ),
      Mito_730 %>%
        dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
        dplyr::rename(
          heavy_PERK = heavy_thg_vs_con,
          light_PERK = light_thg_vs_con
        ),
      by = "PG.Genes"
    ) %>%
      filter(PG.Genes %in% go_genes_to_label) %>%
      distinct(PG.Genes, .keep_all = TRUE)
    
    if (nrow(heatmap_df) == 0) {
      message("No matching genes found in Mito_WT / Mito_730 for ", go_id)
      next
    }
    
    # 3. Make matrix
    heatmap_mat <- heatmap_df %>%
      dplyr::select(PG.Genes, heavy_WT, heavy_PERK, light_WT, light_PERK) %>%
      column_to_rownames("PG.Genes") %>%
      as.matrix()
    
    # 4. Get GO description
    go_title <- Mito_go %>%
      filter(ID == go_id) %>%
      summarise(title = dplyr::first(Description)) %>%
      pull(title)
    
    # 5. Draw heatmap
    heatmap_data5[[go_id]] <<- heatmap_mat
    heatmap_plot5[[go_id]] <<- pheatmap(
      heatmap_mat,
      scale = "none",
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      color = colorRampPalette(c("#b9a8d1", "white", "#C07161"))(100),
      breaks = seq(-2, 2, length.out = 101),
      border_color = NA,
      fontsize_row = 8,
      fontsize_col = 10,
      main = paste0(go_id, ": ", go_title),
      silent = TRUE
    )
  }
}

go_ids <- c("GO:0140053", "GO:0045333", "GO:0006520")

plot_one_heatmap_per_go(
  go_ids = go_ids,
  Mito_go = Mito_go,
  Mito_WT = Mito_WT,
  Mito_730 = Mito_730
)


#boxplot
#----
go_ids <- c("GO:0006520", "GO:0045333", "GO:0140053")
library(dplyr)
library(tidyr)
library(ggplot2)

go_ids <- c("GO:0006520", "GO:0045333", "GO:0140053")

go_gene_map <- Mito_go %>%
  filter(ID %in% go_ids) %>%
  dplyr::select(ID, Description, geneID) %>%
  separate_rows(geneID, sep = "/") %>%
  dplyr::rename(PG.Genes = geneID, GO_category = Description) %>%
  distinct(PG.Genes, GO_category, ID)

go_gene_map

df_go_long <- bind_rows(
  Mito_WT %>%
    dplyr::select(PG.ProteinAccessions, PG.Genes, light_thg_vs_con, heavy_thg_vs_con) %>%
    dplyr::rename(
      Light = light_thg_vs_con,
      Heavy = heavy_thg_vs_con
    ) %>%
    mutate(Group = "WT"),
  
  Mito_730 %>%
    dplyr::select(PG.ProteinAccessions, PG.Genes, light_thg_vs_con, heavy_thg_vs_con) %>%
    dplyr::rename(
      Light = light_thg_vs_con,
      Heavy = heavy_thg_vs_con
    ) %>%
    mutate(Group = "730")
) %>%
  pivot_longer(
    cols = c(Light, Heavy),
    names_to = "Type",
    values_to = "log2FC"
  ) %>%
  inner_join(go_gene_map, by = "PG.Genes")

df_go_long <- df_go_long %>%
  mutate(
    GO_category = factor(
      GO_category,
      levels = go_gene_map %>%
        filter(ID %in% go_ids) %>%
        distinct(ID, GO_category) %>%
        pull(GO_category)
    ),
    Group = factor(Group, levels = c("WT", "730")),
    Type = factor(Type, levels = c("Light", "Heavy"))
  )

plot_box_by_go_compare_pair <- function(df_long, type_label) {
  
  df_subset <- df_long %>%
    filter(Type == type_label)
  
  duplicates <- df_subset %>% filter(!is.na(log2FC)) %>% count(PG.Genes, GO_category, Group) %>% filter(n > 1L)
  if (nrow(duplicates)) stop("Ambiguous gene-level pairing in Fig. 5h; inspect duplicates before changing the original analysis.")
  df_paired <- df_subset %>%
    filter(!is.na(log2FC)) %>%
    dplyr::select(PG.Genes, GO_category, Group, log2FC) %>%
    pivot_wider(names_from = Group, values_from = log2FC) %>%
    filter(!is.na(WT), !is.na(`730`))
  
  signif_data <- df_paired %>%
    group_by(GO_category) %>%
    summarise(
      p_value = tryCatch(
        t.test(WT, `730`, paired = TRUE, alternative = "greater")$p.value,
        error = function(e) NA_real_
      ),
      y_pos = max(c(WT, `730`), na.rm = TRUE) - 0.05,
      .groups = "drop"
    ) %>%
    mutate(
      label = case_when(
        is.na(p_value) ~ "ns",
        p_value <= 0.001 ~ "***",
        p_value <= 0.01 ~ "**",
        p_value <= 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )
  
  ttest_results <- df_paired %>%
    group_by(GO_category) %>%
    summarise(
      WT_mean = mean(WT, na.rm = TRUE),
      PERK_mean = mean(`730`, na.rm = TRUE),
      p_value = tryCatch(
        t.test(WT, `730`, paired = TRUE, alternative = "greater")$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
  
  print(ttest_results)
  
  df_plot <- df_paired %>%
    pivot_longer(cols = c(WT, `730`), names_to = "Group", values_to = "log2FC")
  
  p <- ggplot(df_plot, aes(x = GO_category, y = log2FC, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, position = position_dodge(0.75)) +
    stat_summary(
      fun = median,
      geom = "point",
      shape = 18,
      size = 2,
      color = "black",
      position = position_dodge(0.75)
    ) +
    geom_text(
      data = signif_data,
      aes(x = GO_category, y = y_pos, label = label),
      inherit.aes = FALSE,
      size = 4,
      color = "black"
    ) +
    coord_cartesian(ylim = c(-1, 2)) +
    scale_fill_manual(values = c("WT" = "#009ADE", "730" = "#Ff1f5b")) +
    labs(
      title = type_label,
      x = NULL,
      y = "thg log2 FC",
      fill = "Group"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.title = element_text(size = 10),
      axis.text.x = element_text(size = 9, angle = 25, hjust = 1),
      axis.text.y = element_text(size = 9),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid = element_blank()
    )
  
  return(p)
}
p_light_go <- plot_box_by_go_compare_pair(df_go_long, "Light")
p_heavy_go <- plot_box_by_go_compare_pair(df_go_long, "Heavy")


p_light_go
p_heavy_go
p_5h <- p_heavy_go / p_light_go
if (interactive()) try(print(p_5h), silent = TRUE)
#----



# Mito total DOWN GO in PERK KO
Mito_t_down <- df4_cv%>%
  filter(PG.ProteinAccessions%in% Mito $Entry)%>%
  filter(total_thg_vs_con< -0.58& total_thg_vs_con_p<0.05)

Mito_down_go <- run_go_analysis(Mito_t_down, "PERK_down")

plot_go_bubble_down <- function(go_df, top_n = 10, title_text = "GO Enrichment Bubble Plot") {
  if (is.null(go_df)) {
    message("No GO terms to plot.")
    return(NULL)
  }
  
  go_top <- go_df %>%
    arrange(p.adjust) %>%
    slice_head(n = top_n) %>%
    mutate(
      log_p = -log10(p.adjust),
      Description = factor(Description, levels = rev(Description))  #
    )
  
  ggplot(go_top, aes(x = FoldEnrichment, y = Description, size = Count)) +
    geom_point(aes(fill = log_p), shape = 21, color = "black", alpha = 0.8) +  
    scale_fill_gradient(low = "#e3dbef", high = "#7E68A8", name = "-log10(p.adjust)") + 
    scale_size_continuous(name = "Gene Count") +
    labs(
      title = title_text,
      x = "Fold Enrichment",  
      y = "GO Term"
    ) +
    scale_x_continuous(limits = c(0, 220),breaks = c(0, 100, 200)) + 
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black"), 
      axis.line = element_line(color = "black"), 
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 12),
      plot.title = element_blank(),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 9)
    )
}
p_5i <- plot_go_bubble_down(Mito_down_go, top_n = 10, title_text = "Top GO Terms (BP)")


#heatmap 
#----
# 1. Set multiple GO IDs
go_ids <- c("GO:0006626")

# 2. Get genes from all selected GO terms
go_genes_to_label <- Mito_down_go %>%
  filter(ID %in% go_ids) %>%
  pull(geneID) %>%
  strsplit("/") %>%
  unlist() %>%
  unique()

# 3. Extract WT and PERK data
heatmap_df <- full_join(
  Mito_WT %>%
    dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
    dplyr::rename(
      heavy_WT = heavy_thg_vs_con,
      light_WT = light_thg_vs_con
    ),
  Mito_730 %>%
    dplyr::select(PG.Genes, heavy_thg_vs_con, light_thg_vs_con) %>%
    dplyr::rename(
      heavy_PERK = heavy_thg_vs_con,
      light_PERK = light_thg_vs_con
    ),
  by = "PG.Genes"
) %>%
  filter(PG.Genes %in% go_genes_to_label) %>%
  distinct(PG.Genes, .keep_all = TRUE)

# 4. Make matrix
heatmap_mat <- heatmap_df %>%
  dplyr::select(PG.Genes, heavy_WT, heavy_PERK, light_WT, light_PERK) %>%
  column_to_rownames("PG.Genes") %>%
  as.matrix()

# 5. Make title
go_title <- Mito_down_go %>%
  filter(ID %in% go_ids) %>%
  distinct(ID, Description) %>%
  mutate(label = paste0(Description, " (", ID, ")")) %>%
  pull(label) %>%
  paste(collapse = "; ")

# 6. Draw heatmap
p_5j <- pheatmap(
  heatmap_mat,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("#b9a8d1", "white", "#C07161"))(100),
  breaks = seq(-2, 2, length.out = 101),
  border_color = NA,
  fontsize_row = 8,
  fontsize_col = 10,
  main = go_title,
  silent = TRUE
)
#----

# Figure 5f-j export: use the GO annotation version installed in this R session.
# Compare the regenerated enrichment and heatmaps with the manuscript before replacing them.
if (is.null(p_5f) || is.null(p_5i)) stop("GO enrichment returned no plotted terms; verify database version.")
save_plot5("Fig. 5f", p_5f, 7, 5)
save_plot5("Fig. 5i", p_5i, 7, 5)
save_plot5("Fig. 5h", p_5h, 6, 7)
save_plot5("Fig. 5j", p_5j$gtable, 5, 5)
for (id in names(heatmap_plot5)) save_plot5(paste0("Fig. 5g ", gsub(":", "_", id)), heatmap_plot5[[id]]$gtable, 4, 7)

go_table5 <- function(p) {
  p$data %>% transmute(GO_ID = ID, Term = as.character(Description), FoldEnrichment, GeneRatio, BgRatio,
    Count, P_value = pvalue, BH_adjusted_P = p.adjust, `-log10(adjusted P)` = log_p, Enriched_genes = geneID)
}
sh <- add_panel5("f", "WT mitochondrial proteins with H+L log2FC > 0.58 and unadjusted P < 0.05. Top GO biological process terms; upper-tail hypergeometric test with BH adjustment.")
write_block5(sh, go_table5(p_5f))
sh <- add_panel5("g", "Heatmap matrices for the selected GO terms; no scaling. Genes and log2 fold changes are retained.")
for (i in seq_along(heatmap_data5)) {
  id <- names(heatmap_data5)[i]
  mat <- heatmap_data5[[id]]
  openxlsx::writeData(wb5, sh, id, startRow = 3L, startCol = 1L + 6L * (i - 1L), colNames = FALSE)
  write_block5(sh, as.data.frame(mat) %>% rownames_to_column("Gene"), 4L, 1L + 6L * (i - 1L))
}
h_pairs5 <- df_go_long %>% filter(!is.na(log2FC)) %>%
  dplyr::select(PG.Genes, GO_category, Type, Group, log2FC) %>%
  pivot_wider(names_from = Group, values_from = log2FC) %>% filter(!is.na(WT), !is.na(`730`))
h_stats5 <- h_pairs5 %>% group_by(Type, GO_category) %>% summarise(n_pairs = n(), WT_mean = mean(WT), PERK_mean = mean(`730`),
  P_value = tryCatch(t.test(WT, `730`, paired = TRUE, alternative = "greater")$p.value, error = function(e) NA_real_), .groups = "drop")
sh <- add_panel5("h", "Paired gene-level Th/DMSO fold changes by GO category and metric; WT > PERK-/- one-sided paired t-tests, unadjusted. All paired values retained.")
write_block5(sh, h_stats5)
h_cols5 <- list()
for (m in c("Heavy", "Light")) for (g in unique(as.character(h_pairs5$GO_category))) {
  dat <- h_pairs5 %>% filter(Type == m, GO_category == g)
  stem <- paste(m, g, sep = " | ")
  h_cols5[[paste(stem, "Gene", sep = " | ")]] <- as.character(dat$PG.Genes)
  h_cols5[[paste(stem, "WT", sep = " | ")]] <- dat$WT
  h_cols5[[paste(stem, "PERK-/-", sep = " | ")]] <- dat$`730`
}
write_block5(sh, wide_columns5(h_cols5), nrow(h_stats5) + 6L)
sh <- add_panel5("i", "PERK-/- mitochondrial proteins with H+L log2FC < -0.58 and unadjusted P < 0.05. Top GO biological process terms; upper-tail hypergeometric test with BH adjustment.")
write_block5(sh, go_table5(p_5i))
sh <- add_panel5("j", "Heatmap matrix for GO:0006626; no scaling.")
write_block5(sh, as.data.frame(heatmap_mat) %>% rownames_to_column("Gene"))
openxlsx::saveWorkbook(wb5, "Source Data/Figure 5 Source Data.xlsx", overwrite = TRUE)
write.csv(h_stats5, "Figure5 audit/Fig5h_p_values.csv", row.names = FALSE)

# Database audit: versions actually used in this run, not assumed original versions.
capture.output(sessionInfo(), file = "Figure5 audit/sessionInfo.txt")
capture.output({
  for (pkg in c("clusterProfiler", "org.Hs.eg.db", "GO.db", "AnnotationDbi")) {
    cat("\n", pkg, " version ", as.character(packageVersion(pkg)), "\n", sep = "")
    print(citation(pkg))
  }
  print(AnnotationDbi::metadata(org.Hs.eg.db))
  print(AnnotationDbi::metadata(GO.db::GO.db))
  cat("\nCC files: UniProt-format exports; exact original release, query and download date must be confirmed.\n")
  cat("UniProt citation and licence: https://www.uniprot.org/help/publications ; https://www.uniprot.org/help/license\n")
  cat("GO citation and licence: https://geneontology.org/page/use-and-license\n")
}, file = "Figure5 audit/database_versions_and_citations.txt")
saveRDS(go_audit5, "Figure5 audit/GO_input_mapping_background_results.rds")
for (g in names(go_audit5)) {
  obj <- go_audit5[[g]]
  write.csv(obj$proteins, file.path("Figure5 audit", paste0(g, "_input_proteins.csv")), row.names = FALSE)
  write.csv(obj$mapping, file.path("Figure5 audit", paste0(g, "_id_mapping.csv")), row.names = FALSE)
  write.csv(data.frame(ENTREZID = obj$background), file.path("Figure5 audit", paste0(g, "_background.csv")), row.names = FALSE)
  write.csv(obj$full_results, file.path("Figure5 audit", paste0(g, "_GO_all_results.csv")), row.names = FALSE)
}
print(c_stats5); print(d_values5); print(h_stats5)
message("Verify Fig. 5f-j against the submitted figures and retain the database audit files.")
