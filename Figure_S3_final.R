# Supplementary Figure S3 (B-E): Method development of ISDia.
# Panel A is the original experimental schematic, not generated in R.
# Original analysis: 0731 supplementary figure related to figure 3.R.
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)
library(scales)
library(patchwork)
library(openxlsx)

# Set these paths to the original input files.
stats_file <- "TR_stats.csv"
pooled_file <- "df3_cv.csv"
raw_time_file <- "20250204_132507_A012_SILAC_ALL2_Report with gene.tsv"
# Prefer the original precomputed statistics for exact reproduction.
# Set TRUE to regenerate them from the original time-resolved report.
rebuild_TR_stats <- FALSE
folder_path <- "." # Directory containing all seven Hela_RPE_[A-G]_Report.tsv files.
output_dir <- "Figure S3 outputs"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- S3B-C: Pooling scheme coverage and CV --------------------
report_files <- list.files(
  path = folder_path,
  pattern = "Hela_RPE_[A-G]_Report\\.tsv$",
  full.names = TRUE,
  ignore.case = TRUE
)

# Exclude Excel lock files (e.g. "~$Hela_RPE_A_Report.tsv")
report_files <- report_files[
  !stringr::str_detect(basename(report_files), "^~\\$")
]

if (length(report_files) != 7L || !setequal(toupper(sub("^.*Hela_RPE_([A-G])_Report\\.tsv$", "\\1", basename(report_files), ignore.case = TRUE)), LETTERS[1:7])) {
  stop("Expected seven distinct Hela_RPE_A_Report.tsv through Hela_RPE_G_Report.tsv files in folder_path.")
}
read_one_combo_both_channels <- function(file_path) {
  
  raw <- readr::read_tsv(
    file_path,
    show_col_types = FALSE
  )
  
  sample_cols <- setdiff(
    names(raw),
    c("PG.ProteinAccessions", "PG.Genes")
  )
  
  raw %>%
    dplyr::rename(
      ProteinID = PG.ProteinAccessions
    ) %>%
    dplyr::select(
      ProteinID,
      dplyr::all_of(sample_cols)
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(sample_cols),
      names_to = "sample_column",
      values_to = "intensity"
    ) %>%
    dplyr::mutate(
      intensity = suppressWarnings(as.numeric(intensity)),
      
      parsed = stringr::str_match(
        sample_column,
        "_(HELA|RPE)_([A-G])([0-9]+)(?:_[0-9]+)?\\.raw.*MS2Channel([12])$"
      ),
      
      Dataset = dplyr::case_when(
        parsed[, 2] == "HELA" ~ "HeLa",
        parsed[, 2] == "RPE" ~ "RPE",
        TRUE ~ NA_character_
      ),
      
      Combo = parsed[, 3],
      Replicate = parsed[, 4],
      
      channel = dplyr::case_when(
        parsed[, 5] == "1" ~ "light",
        parsed[, 5] == "2" ~ "heavy",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::filter(
      !is.na(Dataset),
      !is.na(Combo),
      !is.na(channel)
      # NOTE: no channel filter here (kept both light and heavy,
      # unlike the light-only `pooled_long` used elsewhere)
    ) %>%
    dplyr::select(
      ProteinID,
      Dataset,
      Combo,
      Replicate,
      channel,
      D_pooled = intensity
    )
}

pooled_long_both <- purrr::map_dfr(
  report_files,
  read_one_combo_both_channels
) %>%
  dplyr::filter(
    is.finite(D_pooled),
    D_pooled > 0
  )

if (anyDuplicated(pooled_long_both[c("ProteinID", "Combo", "Dataset", "channel", "Replicate")])) {
  stop("Duplicate protein/replicate records detected in pooling files. Check input before counting.")
}
# Sanity check: confirm replicate coverage per combo/dataset/channel
pooled_long_both %>% dplyr::count(Combo, Dataset, channel, Replicate)


# -----------------------------
# 2. Plot config
# -----------------------------

combo_metadata <- tibble::tibble(
  Combo = c("A", "B", "C", "D", "E", "F", "G"),
  position = factor(
    c("Early", "Middle", "Late", "Early", "Middle", "Late", "Full"),
    levels = c("Early", "Middle", "Late", "Full")
  ),
  n_points = c(2, 2, 2, 4, 4, 4, 8)
)

dataset_colors <- c(
  "HeLa" = "#2A9D8F",
  "RPE" = "#E76F51"
)
dataset_facet_levels <- c("HeLa", "RPE")
channel_facet_levels <- c("light", "heavy")


# -----------------------------
# 3. Keep only proteins with exactly 3 replicates
#    (per ProteinID x Combo x Dataset x channel)
# -----------------------------

protein_rep_counts <- pooled_long_both %>%
  dplyr::filter(
    Dataset %in% dataset_facet_levels,
    channel %in% channel_facet_levels
  ) %>%
  dplyr::group_by(
    ProteinID, Combo, Dataset, channel
  ) %>%
  dplyr::summarise(
    n_rep = dplyr::n(),
    .groups = "drop"
  )

proteins_with_3rep <- protein_rep_counts %>%
  dplyr::filter(n_rep == 3)


# -----------------------------
# 4. Coverage: number of proteins quantified per Combo x Dataset x channel
# -----------------------------

quant_depth_both <- proteins_with_3rep %>%
  dplyr::group_by(
    Combo, Dataset, channel
  ) %>%
  dplyr::summarise(
    n_proteins = dplyr::n_distinct(ProteinID),
    .groups = "drop"
  ) %>%
  dplyr::inner_join(
    combo_metadata,
    by = "Combo"
  ) %>%
  dplyr::mutate(
    Dataset = factor(Dataset, levels = dataset_facet_levels),
    channel = factor(channel, levels = channel_facet_levels)
  )

p_coverage_both <- ggplot2::ggplot(
  quant_depth_both,
  ggplot2::aes(
    x = Combo,
    y = n_proteins,
    fill = Dataset
  )
) +
  ggplot2::geom_col(
    color = "black",
    linewidth = 0.3,
    width = 0.65
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = n_proteins),
    vjust = -0.3,
    size = 3
  ) +
  ggplot2::facet_grid(
    channel ~ Dataset,
    scales = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = dataset_colors
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.15))
  ) +
  ggplot2::labs(
    x = "Combined group",
    y = "Number of proteins quantified"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "none"
  )

# -----------------------------
# 5. Replicate CV (%), per ProteinID x Combo x Dataset x channel
#    (only proteins with 3 replicates)
# -----------------------------

cv_both <- pooled_long_both %>%
  dplyr::filter(
    Dataset %in% dataset_facet_levels,
    channel %in% channel_facet_levels
  ) %>%
  dplyr::semi_join(
    proteins_with_3rep,
    by = c("ProteinID", "Combo", "Dataset", "channel")
  ) %>%
  dplyr::group_by(
    ProteinID, Combo, Dataset, channel
  ) %>%
  dplyr::summarise(
    cv_percent = 100 * sd(D_pooled, na.rm = TRUE) / mean(D_pooled, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::inner_join(
    combo_metadata,
    by = "Combo"
  ) %>%
  dplyr::mutate(
    Dataset = factor(Dataset, levels = dataset_facet_levels),
    channel = factor(channel, levels = channel_facet_levels)
  )

cv_median_labels_both <- cv_both %>%
  dplyr::group_by(
    Combo, Dataset, channel
  ) %>%
  dplyr::summarise(
    median_cv = median(cv_percent, na.rm = TRUE),
    .groups = "drop"
  )

p_cv_both <- ggplot2::ggplot(
  cv_both,
  ggplot2::aes(
    x = Combo,
    y = cv_percent,
    fill = Dataset
  )
) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    linewidth = 0.4,
    width = 0.6
  ) +
  ggplot2::geom_text(
    data = cv_median_labels_both,
    ggplot2::aes(
      y = median_cv,
      label = paste0(sprintf("%.1f", median_cv), "%")
    ),
    vjust = -0.6,
    size = 3
  ) +
  ggplot2::facet_grid(
    channel ~ Dataset,
    scales = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = dataset_colors
  ) +
  ggplot2::coord_cartesian(
    ylim = c(0, 50)
  ) +
  ggplot2::scale_y_continuous(
    labels = function(x) paste0(x, "%")
  ) +
  ggplot2::labs(
    x = "Combined group",
    y = "Protein CV (%)"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "none"
  )

# -------------------- Load or rebuild time-resolved statistics --------------------
id_cols <- c("PG.ProteinAccessions", "PG.Genes")
fc_cutoff <- log2(1.5)
p_cutoff <- 0.05
time_levels <- c(6, 12, 24, 48)
if (file.exists(pooled_file)) {
  df3_cv <- read.csv(pooled_file, check.names = FALSE, stringsAsFactors = FALSE)
} else if (!exists("df3_cv", inherits = TRUE)) {
  stop("Missing df3_cv.csv. Set pooled_file or load the original df3_cv object.")
}
P <- df3_cv
if (!rebuild_TR_stats && file.exists(stats_file)) {
  TR_stats <- read.csv(stats_file, check.names = FALSE, stringsAsFactors = FALSE)
} else if (!rebuild_TR_stats && exists("TR_stats", inherits = TRUE)) {
  message("Using existing TR_stats from the R environment.")
} else {
  if (!file.exists(raw_time_file)) stop("Missing TR_stats.csv and raw time-resolved report. Set the input paths.")
  message("Rebuilding time-resolved statistics from the raw report.")
  TR0 <- readr::read_tsv(raw_time_file, show_col_types = FALSE)
  safe_ttest_p <- function(x, y) {
    
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    if (
      length(x) != 3 ||
      length(y) != 3 ||
      any(x <= 0) ||
      any(y <= 0)
    ) {
      return(NA_real_)
    }
    
    tryCatch(
      stats::t.test(
        log2(x),
        log2(y),
        var.equal = FALSE
      )$p.value,
      error = function(e) NA_real_
    )
  }


  TR_long <- TR0 %>%
    dplyr::mutate(
      protein_row_id = dplyr::row_number()
    ) %>%
    tidyr::pivot_longer(
      cols = -c(
        protein_row_id,
        dplyr::all_of(id_cols)
      ),
      names_to = "sample_column",
      values_to = "intensity"
    ) %>%
    dplyr::mutate(
      intensity = suppressWarnings(as.numeric(intensity)),
      
      treatment = dplyr::case_when(
        stringr::str_detect(sample_column, "_thg_") ~ "Th",
        stringr::str_detect(sample_column, "_tun_") ~ "Tm",
        stringr::str_detect(sample_column, "_con_") ~ "Con",
        TRUE ~ NA_character_
      ),
      
      channel = dplyr::case_when(
        stringr::str_detect(sample_column, "MS2Channel1$") ~ "light",
        stringr::str_detect(sample_column, "MS2Channel2$") ~ "heavy",
        TRUE ~ NA_character_
      ),
      
      sample_number = as.integer(
        stringr::str_match(
          sample_column,
          "_(?:thg|tun|con)_(\\d+)\\.raw"
        )[, 2]
      ),
      
      time_h = dplyr::case_when(
        treatment %in% c("Th", "Tm") &
          sample_number %in% 1:3 ~ 6L,
        
        treatment %in% c("Th", "Tm") &
          sample_number %in% 4:6 ~ 12L,
        
        treatment %in% c("Th", "Tm") &
          sample_number %in% 7:9 ~ 24L,
        
        treatment %in% c("Th", "Tm") &
          sample_number %in% 10:12 ~ 48L,
        
        treatment == "Con" &
          sample_number %in% 4:6 ~ 6L,
        
        treatment == "Con" &
          sample_number %in% 7:9 ~ 12L,
        
        treatment == "Con" &
          sample_number %in% 10:12 ~ 24L,
        
        treatment == "Con" &
          sample_number %in% 13:15 ~ 48L,
        
        TRUE ~ NA_integer_
      ),
      
      replicate = dplyr::case_when(
        treatment %in% c("Th", "Tm") ~
          ((sample_number - 1L) %% 3L) + 1L,
        
        treatment == "Con" ~
          ((sample_number - 4L) %% 3L) + 1L,
        
        TRUE ~ NA_integer_
      )
    ) %>%
    dplyr::filter(
      !is.na(treatment),
      !is.na(channel),
      !is.na(sample_number),
      !is.na(time_h),
      !is.na(replicate)
    )


  # 4. Calculate light, heavy, total, and H/L per replicate


  TR_replicate_metrics <- TR_long %>%
    tidyr::pivot_wider(
      id_cols = c(
        protein_row_id,
        dplyr::all_of(id_cols),
        treatment,
        time_h,
        replicate
      ),
      names_from = channel,
      values_from = intensity
    ) %>%
    dplyr::mutate(
      total = dplyr::if_else(
        is.finite(light) & is.finite(heavy),
        light + heavy,
        NA_real_
      ),
      
      HL = dplyr::if_else(
        is.finite(light) &
          is.finite(heavy) &
          light > 0 &
          heavy > 0,
        heavy / light,
        NA_real_
      )
    ) %>%
    tidyr::pivot_longer(
      cols = c(light, heavy, total, HL),
      names_to = "Metric",
      values_to = "value"
    )


  # 5. Calculate treatment vs control statistics
  # Require all three replicates in both groups

  calculate_timepoint_stats <- function(
      rep_data,
      treatment_name
  ) {
    
    rep_data %>%
      dplyr::filter(
        treatment %in% c("Con", treatment_name)
      ) %>%
      dplyr::group_by(
        protein_row_id,
        dplyr::across(dplyr::all_of(id_cols)),
        time_h,
        Metric
      ) %>%
      dplyr::group_modify(
        ~ {
          control_values <- .x %>%
            dplyr::filter(treatment == "Con") %>%
            dplyr::pull(value)
          
          treatment_values <- .x %>%
            dplyr::filter(treatment == treatment_name) %>%
            dplyr::pull(value)
          
          valid_control <- sum(is.finite(control_values)) == 3
          valid_treatment <- sum(is.finite(treatment_values)) == 3
          
          control_mean <- if (valid_control) {
            mean(control_values, na.rm = TRUE)
          } else {
            NA_real_
          }
          
          treatment_mean <- if (valid_treatment) {
            mean(treatment_values, na.rm = TRUE)
          } else {
            NA_real_
          }
          
          log2FC <- if (
            valid_control &&
            valid_treatment &&
            control_mean > 0 &&
            treatment_mean > 0
          ) {
            log2(treatment_mean / control_mean)
          } else {
            NA_real_
          }
          
          p_value <- if (
            valid_control &&
            valid_treatment
          ) {
            safe_ttest_p(
              treatment_values,
              control_values
            )
          } else {
            NA_real_
          }
          
          tibble::tibble(
            treatment = treatment_name,
            control_mean = control_mean,
            treatment_mean = treatment_mean,
            log2FC = log2FC,
            p_value = p_value
          )
        }
      ) %>%
      dplyr::ungroup()
  }


  TR_stats <- dplyr::bind_rows(
    calculate_timepoint_stats(
      TR_replicate_metrics,
      "Tm"
    ),
    calculate_timepoint_stats(
      TR_replicate_metrics,
      "Th"
    )
  )
  write.csv(TR_stats, file.path(output_dir, "TR_stats_rebuilt.csv"), row.names = FALSE)
}
required_TR <- c(id_cols, "protein_row_id", "treatment", "Metric", "time_h", "log2FC", "p_value", "control_mean", "treatment_mean")
if (length(setdiff(required_TR, names(TR_stats)))) {
  stop("TR_stats is missing: ", paste(setdiff(required_TR, names(TR_stats)), collapse = ", "),
       ". Use the original complete TR_stats.csv or set rebuild_TR_stats <- TRUE.")
}
required_P <- c(id_cols, as.vector(outer(as.vector(outer(c("light", "heavy", "total", "HL"), c("tun", "thg"), paste, sep = "_")), c("_vs_con", "_vs_con_p"), paste0)))
if (length(setdiff(required_P, names(P)))) stop("df3_cv is missing: ", paste(setdiff(required_P, names(P)), collapse = ", "))
# Keep original metric labels and numeric values; reject ambiguous duplicate keys.
TR_stats <- TR_stats %>%
  mutate(protein_row_id = as.character(protein_row_id),
         PG.ProteinAccessions = as.character(PG.ProteinAccessions),
         PG.Genes = as.character(PG.Genes),
         time_h = as.numeric(as.character(time_h)))
P <- P %>% mutate(PG.ProteinAccessions = as.character(PG.ProteinAccessions), PG.Genes = as.character(PG.Genes))
df3_cv <- P
if (anyDuplicated(TR_stats[c(id_cols, "treatment", "Metric", "time_h")])) stop("Duplicate time-resolved protein/condition/metric/time keys; check TR_stats.")
if (anyDuplicated(P[id_cols])) stop("Duplicate protein keys in df3_cv; check input.")
# The original trajectory classification uses log2(1.5), not a rounded cutoff.
get_status <- function(
    log2FC,
    p_value,
    fc_cutoff = log2(1.5),
    p_cutoff = 0.05
) {
  dplyr::case_when(
    !is.finite(log2FC) | !is.finite(p_value) ~ NA_character_,
    log2FC >= fc_cutoff & p_value < p_cutoff ~ "Up",
    log2FC <= -fc_cutoff & p_value < p_cutoff ~ "Down",
    TRUE ~ "No"
  )
}

is_transient_block <- function(status_vec, target_direction) {
  
  target_index <- which(status_vec == target_direction)
  
  if (length(target_index) < 1 || length(target_index) > 2) {
    return(FALSE)
  }
  if (length(target_index) == 2 && diff(target_index) != 1) {
    return(FALSE)
  }
  
  block_start <- min(target_index)
  block_end   <- max(target_index)
  
  if (block_start == 1 || block_end == length(status_vec)) {
    return(FALSE)
  }
  if (!all(status_vec[-target_index] == "No")) {
    return(FALSE)
  }
  
  TRUE
}

classify_trajectory_simple <- function(
    status_6h,
    status_12h,
    status_24h,
    status_48h
) {
  
  status_vec <- c(status_6h, status_12h, status_24h, status_48h)
  
  if (any(is.na(status_vec))) {
    return(list(trajectory_class = "Other / unclassified", response_direction = NA_character_))
  }
  
  has_up   <- any(status_vec == "Up")
  has_down <- any(status_vec == "Down")
  
  if (has_up && has_down) {
    return(list(trajectory_class = "Direction-reversing", response_direction = NA_character_))
  }
  if (sum(status_vec == "Up") >= 3) {
    return(list(trajectory_class = "Sustained", response_direction = "Up"))
  }
  if (sum(status_vec == "Down") >= 3) {
    return(list(trajectory_class = "Sustained", response_direction = "Down"))
  }
  if (is_transient_block(status_vec, "Up")) {
    return(list(trajectory_class = "Transient", response_direction = "Up"))
  }
  if (is_transient_block(status_vec, "Down")) {
    return(list(trajectory_class = "Transient", response_direction = "Down"))
  }
  
  list(trajectory_class = "Other / unclassified", response_direction = NA_character_)
}


# 4. BUILD trajectory_df_simple

TR_trajectory_wide <- TR_stats %>%
  dplyr::filter(time_h %in% time_levels) %>%
  dplyr::mutate(
    time_label = paste0(time_h, "h"),
    status = get_status(log2FC, p_value, fc_cutoff, p_cutoff)
  ) %>%
  dplyr::select(
    dplyr::all_of(id_cols),
    treatment, Metric, time_label,
    log2FC, p_value, status
  ) %>%
  tidyr::pivot_wider(
    names_from = time_label,
    values_from = c(log2FC, p_value, status),
    names_glue = "{.value}_{time_label}"
  ) %>%
  dplyr::filter(
    dplyr::if_all(
      dplyr::matches("^(log2FC|p_value)_"),
      ~ is.finite(.x)
    )
  )

Pooled_log2FC <- P %>%
  dplyr::select(dplyr::all_of(id_cols), dplyr::matches("^(light|heavy|total|HL)_(tun|thg)_vs_con$")) %>%
  tidyr::pivot_longer(
    cols = -dplyr::all_of(id_cols),
    names_to = c("Metric", "treatment_raw"),
    names_pattern = "^(light|heavy|total|HL)_(tun|thg)_vs_con$",
    values_to = "pooled_log2FC"
  ) %>%
  dplyr::mutate(treatment = dplyr::recode(treatment_raw, tun = "Tm", thg = "Th")) %>%
  dplyr::select(dplyr::all_of(id_cols), treatment, Metric, pooled_log2FC)

Pooled_pvalue <- P %>%
  dplyr::select(dplyr::all_of(id_cols), dplyr::matches("^(light|heavy|total|HL)_(tun|thg)_vs_con_p$")) %>%
  tidyr::pivot_longer(
    cols = -dplyr::all_of(id_cols),
    names_to = c("Metric", "treatment_raw"),
    names_pattern = "^(light|heavy|total|HL)_(tun|thg)_vs_con_p$",
    values_to = "pooled_p_value"
  ) %>%
  dplyr::mutate(treatment = dplyr::recode(treatment_raw, tun = "Tm", thg = "Th")) %>%
  dplyr::select(dplyr::all_of(id_cols), treatment, Metric, pooled_p_value)

Pooled_stats <- Pooled_log2FC %>%
  dplyr::inner_join(Pooled_pvalue, by = c("PG.ProteinAccessions", "PG.Genes", "treatment", "Metric"))

trajectory_base <- TR_trajectory_wide %>%
  dplyr::inner_join(Pooled_stats, by = c("PG.ProteinAccessions", "PG.Genes", "treatment", "Metric"))

trajectory_df_simple <- trajectory_base %>%
  dplyr::mutate(
    trajectory_info_simple = purrr::pmap(
      list(status_6h, status_12h, status_24h, status_48h),
      classify_trajectory_simple
    ),
    trajectory_class   = purrr::map_chr(trajectory_info_simple, "trajectory_class"),
    response_direction = purrr::map_chr(trajectory_info_simple, "response_direction"),
    
    pooled_status = get_status(pooled_log2FC, pooled_p_value, fc_cutoff, p_cutoff),
    
    retained_binary = dplyr::case_when(
      trajectory_class %in% c("Sustained", "Transient") &
        !is.na(pooled_status) &
        pooled_status == response_direction ~ TRUE,
      
      trajectory_class %in% c("Sustained", "Transient") &
        !is.na(pooled_status) ~ FALSE,
      
      TRUE ~ NA
    )
  )
# -------------------- S3D: DMSO time-point contributions --------------------
all_protein_stats_th <- TR_stats %>%
  dplyr::mutate(
    protein_row_id = as.character(protein_row_id),
    treatment       = as.character(treatment),
    Metric          = tolower(trimws(as.character(Metric))),
    time_h          = as.numeric(as.character(time_h))
  ) %>%
  dplyr::filter(
    treatment == "Th",
    Metric %in% c("light", "heavy"),
    time_h %in% time_levels
  )

all_protein_weights <- all_protein_stats_th %>%
  dplyr::group_by(protein_row_id, Metric) %>%
  dplyr::filter(
    dplyr::n_distinct(time_h) == 4,
    all(time_levels %in% time_h),
    all(is.finite(control_mean)),
    all(control_mean > 0)
  ) %>%
  dplyr::mutate(control_weight = control_mean / sum(control_mean)) %>%
  dplyr::ungroup()

all_protein_weight_summary <- all_protein_weights %>%
  dplyr::group_by(Metric, time_h) %>%
  dplyr::summarise(
    n_proteins    = dplyr::n_distinct(protein_row_id),
    median_weight = stats::median(control_weight, na.rm = TRUE),
    q25 = stats::quantile(control_weight, 0.25, na.rm = TRUE, names = FALSE),
    q75 = stats::quantile(control_weight, 0.75, na.rm = TRUE, names = FALSE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(Metric = factor(Metric, levels = c("heavy", "light"), labels = c("Heavy", "Light")))

p_weight_time <- ggplot(
  all_protein_weight_summary,
  aes(x = time_h, y = median_weight, group = Metric)
) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = "#D9CBE8", alpha = 0.45) +
  geom_line(linewidth = 0.9, color = "#8F70B5") +
  geom_point(size = 2.3, color = "#8F70B5") +
  facet_wrap(~Metric, nrow = 1) +
  scale_x_continuous(breaks = time_levels) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Time after labeling (h)", y = "Contribution", title = NULL) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank()
  )
# -------------------- S3E: Direction-aligned temporal fold changes --------------------
# 7. PANEL 3 - DIRECTION-ALIGNED TEMPORAL TRAJECTORY, ALL PROTEINS
#    (TR_stats joined to direction info from trajectory_df_simple,
#     by PG.ProteinAccessions + PG.Genes + Metric - NOT protein_row_id,
#     since trajectory_df_simple has no protein_row_id column.
#     Any trajectory_class with a defined direction is included,
#     not just "Sustained".)

protein_direction_th <- trajectory_df_simple %>%
  dplyr::mutate(
    treatment = as.character(treatment),
    Metric    = tolower(trimws(as.character(Metric)))
  ) %>%
  dplyr::filter(
    treatment == "Th",
    Metric %in% c("light", "heavy"),
    !is.na(response_direction)
  ) %>%
  dplyr::transmute(
    PG.ProteinAccessions = as.character(PG.ProteinAccessions),
    PG.Genes             = as.character(PG.Genes),
    Metric,
    direction_sign = dplyr::if_else(response_direction == "Up", 1, -1)
  ) %>%
  dplyr::distinct()

tr_stats_th <- TR_stats %>%
  dplyr::mutate(
    protein_row_id        = as.character(protein_row_id),
    PG.ProteinAccessions  = as.character(PG.ProteinAccessions),
    PG.Genes              = as.character(PG.Genes),
    treatment             = as.character(treatment),
    Metric                = tolower(trimws(as.character(Metric))),
    time_h                = as.numeric(as.character(time_h))
  ) %>%
  dplyr::filter(
    treatment == "Th",
    Metric %in% c("light", "heavy"),
    time_h %in% time_levels
  )

all_protein_trajectory <- tr_stats_th %>%
  dplyr::inner_join(
    protein_direction_th,
    by = c("PG.ProteinAccessions", "PG.Genes", "Metric")
  ) %>%
  dplyr::mutate(aligned_log2FC = log2FC * direction_sign)

all_protein_trajectory_summary <- all_protein_trajectory %>%
  dplyr::group_by(Metric, time_h) %>%
  dplyr::summarise(
    n_proteins = dplyr::n_distinct(PG.ProteinAccessions),
    median_aligned_log2FC = stats::median(aligned_log2FC, na.rm = TRUE),
    q25 = stats::quantile(aligned_log2FC, 0.25, na.rm = TRUE, names = FALSE),
    q75 = stats::quantile(aligned_log2FC, 0.75, na.rm = TRUE, names = FALSE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(Metric = factor(Metric, levels = c("heavy", "light"), labels = c("Heavy", "Light")))

p_trajectory <- ggplot(
  all_protein_trajectory_summary,
  aes(x = time_h, y = median_aligned_log2FC, group = Metric)
) +
  geom_hline(yintercept = fc_cutoff, linetype = 2, linewidth = 0.5) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = "#D9CBE8", alpha = 0.45) +
  geom_line(linewidth = 0.9, color = "#8F70B5") +
  geom_point(size = 2.3, color = "#8F70B5") +
  facet_wrap(~Metric, nrow = 1) +
  scale_x_continuous(breaks = time_levels) +
  labs(x = "Time after labeling (h)", y = "Direction-aligned log2FC", title = NULL) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank()
  )

# -------------------- Save plots --------------------
# Direction-aligned fold changes are kept as in the original calculation.
# A negative aligned value means a response opposite to the assigned direction.
p_S3B <- p_coverage_both
p_S3C <- p_cv_both
p_S3D <- p_weight_time + theme(strip.text = element_text(face = "bold"))
p_S3E <- p_trajectory + theme(strip.text = element_text(face = "bold"))
ggsave(file.path(output_dir, "Figure S3B.pdf"), p_S3B, width = 7.5, height = 4, units = "in")
ggsave(file.path(output_dir, "Figure S3C.pdf"), p_S3C, width = 7.5, height = 4, units = "in")
ggsave(file.path(output_dir, "Figure S3D.pdf"), p_S3D, width = 5, height = 3, units = "in")
ggsave(file.path(output_dir, "Figure S3E.pdf"), p_S3E, width = 5, height = 3, units = "in")
p_S3 <- (p_S3D | p_S3E) / (p_S3B | p_S3C)
ggsave(file.path(output_dir, "Figure S3 B-E.pdf"), p_S3, width = 13, height = 7, units = "in")
# -------------------- Source Data helpers --------------------
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#E7EAF0", wrapText = TRUE, valign = "center")
write_panel <- function(sheet, description, data, summary = NULL, summary_description = "Summary statistics used in the plot") {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, description, startRow = 1, colNames = FALSE)
  writeData(wb, sheet, data, startRow = 3, headerStyle = header_style, keepNA = FALSE)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = 19)
  setRowHeights(wb, sheet, rows = 3, heights = 30)
  if (!is.null(summary)) {
    start <- nrow(data) + 6L
    writeData(wb, sheet, summary_description, startRow = start, colNames = FALSE)
    writeData(wb, sheet, summary, startRow = start + 2L, headerStyle = header_style, keepNA = FALSE)
    setColWidths(wb, sheet, cols = seq_len(ncol(summary)), widths = 19)
    setRowHeights(wb, sheet, rows = start + 2L, heights = 30)
  }
}
# Preserve the individual protein trajectories across time in wide format.
wide_time <- function(data, value, keys) {
  data %>%
    dplyr::select(all_of(keys), time_h, all_of(value)) %>%
    mutate(Time = paste0(time_h, " h")) %>%
    dplyr::select(-time_h) %>%
    pivot_wider(names_from = Time, values_from = all_of(value)) %>%
    dplyr::select(all_of(keys), all_of(paste0(c(6, 12, 24, 48), " h")))
}
# S3B: the 28 plotted protein counts only.
source_B <- quant_depth_both %>%
  dplyr::select(Combo, Dataset, channel, n_proteins) %>%
  pivot_wider(names_from = c(Dataset, channel), values_from = n_proteins, names_glue = "{Dataset} {channel}") %>%
  arrange(Combo) %>%
  dplyr::select(Combo, `HeLa light`, `RPE light`, `HeLa heavy`, `RPE heavy`)
# S3C: every CV, including values outside the visible axis range.
# Row numbers here are only within-column indices, not matched proteins.
source_C <- cv_both %>%
  arrange(Dataset, channel, Combo, ProteinID) %>%
  group_by(Dataset, channel, Combo) %>%
  mutate(index = row_number()) %>%
  ungroup() %>%
  dplyr::select(index, Dataset, channel, Combo, cv_percent) %>%
  pivot_wider(names_from = c(Dataset, channel, Combo), values_from = cv_percent, names_glue = "{Dataset} {channel} {Combo}") %>%
  arrange(index) %>% dplyr::select(-index)
summary_C <- cv_both %>% group_by(Dataset, channel, Combo) %>%
  summarise(n = n(), median_CV_percent = median(cv_percent), .groups = "drop")
source_D <- wide_time(all_protein_weights, "control_weight", c("protein_row_id", "PG.ProteinAccessions", "PG.Genes", "Metric"))
source_E <- wide_time(all_protein_trajectory, "aligned_log2FC", c("protein_row_id", "PG.ProteinAccessions", "PG.Genes", "Metric", "direction_sign"))
write_panel("Fig. S3b", "Protein counts for the seven pooling schemes, with three valid replicates per dataset and channel.", source_B)
write_panel("Fig. S3c", "All protein-level CV values (%); columns are independent distributions, not matched rows.", source_C, summary_C)
write_panel("Fig. S3d", "Individual DMSO time-point intensity contributions (fractions); summary shows the median and 25th/75th percentiles across proteins.", source_D, all_protein_weight_summary)
write_panel("Fig. S3e", "Individual Th versus DMSO direction-aligned log2 fold changes for proteins with a defined sustained or transient response direction.", source_E, all_protein_trajectory_summary)
saveWorkbook(wb, file.path(output_dir, "Figure S3 Source Data.xlsx"), overwrite = TRUE)
# Reference values from the supplied figure are used for comparison only.
expected_B <- matrix(c(8567,8474,8263,8134, 8281,8367,8266,8339, 7590,7823,7695,7864,
                       8856,8758,8693,8533, 8485,8443,8457,8364, 7867,7883,7913,7913,
                       8861,8895,8795,8845), ncol = 4, byrow = TRUE)
print(source_B)
if (identical(dim(as.matrix(source_B[-1])), dim(expected_B)) && isTRUE(all(as.matrix(source_B[-1]) == expected_B))) {
  message("S3B: all 28 counts match the supplied figure.")
} else warning("S3B: some counts differ from the supplied figure; check original inputs.")
print(p_S3)
message("Outputs saved under: ", normalizePath(output_dir))
