# Supplementary Figure S4 (A-F): ISDia temporal responses after pooling.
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
output_dir <- "Figure S4 outputs"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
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
# -------------------- S4B-C: Response retention and masking --------------------
retention_summary_simple <- trajectory_df_simple %>%
  dplyr::filter(
    trajectory_class %in%
      c("Sustained", "Transient")
  ) %>%
  dplyr::group_by(
    treatment,
    Metric,
    trajectory_class
  ) %>%
  dplyr::summarise(
    n_assessed = sum(!is.na(pooled_status)),
    n_retained = sum(
      retained_binary == TRUE,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    n_assessed > 0
  ) %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      Tm = "Tunicamycin",
      Th = "Thapsigargin"
    ),
    
    Metric = factor(
      Metric,
      levels = c(
        "light",
        "heavy",
        "total",
        "HL"
      ),
      labels = c(
        "Light",
        "Heavy",
        "Total (H + L)",
        "H/L ratio"
      )
    )
  )


retention_bar <- retention_summary_simple %>%
  dplyr::transmute(
    treatment,
    Metric,
    response_class =
      as.character(trajectory_class),
    n_assessed,
    outcome = "Retained",
    n_proteins = n_retained
  ) %>%
  dplyr::bind_rows(
    retention_summary_simple %>%
      dplyr::transmute(
        treatment,
        Metric,
        response_class =
          as.character(trajectory_class),
        n_assessed,
        outcome = "Not retained",
        n_proteins =
          n_assessed - n_retained
      )
  )


# -----------------------------
# 10. Direction-reversing outcomes
# -----------------------------

reversal_df <- trajectory_df_simple %>%
  dplyr::filter(
    trajectory_class ==
      "Direction-reversing"
  ) %>%
  dplyr::mutate(
    pooled_outcome = dplyr::case_when(
      pooled_status == "No" ~ "Masked",
      pooled_status %in% c("Up", "Down") ~
        "One-direction dominant",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(
    !is.na(pooled_outcome)
  )


reversal_assessed <- reversal_df %>%
  dplyr::count(
    treatment,
    Metric,
    name = "n_assessed"
  )


reversal_summary_simple <- reversal_df %>%
  dplyr::count(
    treatment,
    Metric,
    pooled_outcome,
    name = "n_proteins"
  ) %>%
  tidyr::complete(
    treatment,
    Metric,
    pooled_outcome = c(
      "Masked",
      "One-direction dominant"
    ),
    fill = list(
      n_proteins = 0
    )
  ) %>%
  dplyr::left_join(
    reversal_assessed,
    by = c(
      "treatment",
      "Metric"
    )
  ) %>%
  dplyr::filter(
    !is.na(n_assessed),
    n_assessed > 0
  ) %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      Tm = "Tunicamycin",
      Th = "Thapsigargin"
    ),
    
    Metric = factor(
      Metric,
      levels = c(
        "light",
        "heavy",
        "total",
        "HL"
      ),
      labels = c(
        "Light",
        "Heavy",
        "Total (H + L)",
        "H/L ratio"
      )
    )
  )


reversal_bar <- reversal_summary_simple %>%
  dplyr::transmute(
    treatment,
    Metric,
    response_class =
      "Direction-reversing",
    n_assessed,
    outcome =
      as.character(pooled_outcome),
    n_proteins
  )

response_levels <- c(
  "Sustained",
  "Transient",
  "Biphasic"
)

outcome_levels <- c(
  "Retained",
  "Not retained",
  "One-direction dominant",
  "Masked"
)


pooled_fate_df <- dplyr::bind_rows(
  retention_bar,
  reversal_bar
) %>%
  dplyr::mutate(
    percent = 100 * n_proteins / n_assessed,
    
    treatment = dplyr::recode(
      treatment,
      Tunicamycin = "Tm",
      Thapsigargin = "Th",
      Tm = "Tm",
      Th = "Th"
    ),
    
    treatment = factor(
      treatment,
      levels = c("Tm", "Th")
    ),
    
    Metric = factor(
      as.character(Metric),
      levels = c(
        "Light",
        "Heavy",
        "Total (H + L)",
        "H/L ratio"
      )
    ),
    
    # Rename Direction-reversing to Biphasic
    response_class = dplyr::recode(
      as.character(response_class),
      "Direction-reversing" = "Biphasic"
    ),
    
    response_class = factor(
      response_class,
      levels = response_levels
    ),
    
    outcome = factor(
      outcome,
      levels = outcome_levels
    ),
    
    percent_label = dplyr::if_else(
      percent >= 8,
      paste0(round(percent), "%"),
      ""
    )
  )
make_fate_plot <- function(
    plot_df,
    panel_title,
    legend_breaks
) {
  
  n_label_df <- plot_df %>%
    dplyr::distinct(
      treatment,
      Metric,
      response_class,
      n_assessed
    )
  
  ggplot(
    plot_df,
    aes(
      x = percent,
      y = Metric,
      fill = treatment,
      alpha = outcome,
      group = outcome
    )
  ) +
    geom_col(
      width = 0.72,
      color = "white",
      linewidth = 0.25,
      position = position_stack(reverse = TRUE)
    ) +
    geom_text(
      aes(label = percent_label),
      position = position_stack(
        vjust = 0.5,
        reverse = TRUE
      ),
      size = 3,
      color = "black",
      alpha = 1
    ) +
    geom_text(
      data = n_label_df,
      aes(
        x = 101.5,
        y = Metric,
        label = paste0("n=", n_assessed)
      ),
      inherit.aes = FALSE,
      hjust = 0,
      size = 3
    ) +
    facet_grid(
      treatment ~ response_class,
      scales = "free_y",
      space = "free_y",
      drop = TRUE
    ) +
    
    # Keep Tm and Th colors, but hide the Treatment legend
    scale_fill_manual(
      values = c(
        Tm = "#E3852E",
        Th = "#B9B9B9"
      ),
      guide = "none"
    ) +
    
    # Show only the requested outcomes in each plot
    scale_alpha_manual(
      values = c(
        "Retained" = 1,
        "Not retained" = 0.28,
        "One-direction dominant" = 0.80,
        "Masked" = 0.40
      ),
      breaks = legend_breaks,
      name = "Pooled outcome",
      drop = TRUE
    ) +
    
    guides(
      fill = "none",
      alpha = guide_legend(
        title.position = "left",
        title.hjust = 0,
        override.aes = list(
          fill = "grey35"
        )
      )
    ) +
    
    scale_x_continuous(
      breaks = seq(0, 100, by = 25),
      labels = function(x) paste0(x, "%"),
      limits = c(0, 120),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = "Percentage of proteins",
      y = NULL,
      title = panel_title
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      
      strip.background = element_rect(
        fill = "grey95",
        color = "grey70"
      ),
      
      strip.text = element_text(face = "bold"),
      axis.text.y = element_text(size = 8),
      
      plot.title = element_text(
        face = "bold",
        size = 11,
        hjust = 0.5
      ),
      
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.spacing.x = unit(4, "pt"),
      
      plot.margin = margin(
        5.5,
        20,
        5.5,
        5.5
      )
    ) +
    coord_cartesian(
      xlim = c(0, 118),
      clip = "off"
    )
}
p_sustained_transient <- pooled_fate_df %>%
  dplyr::filter(
    response_class %in% c(
      "Sustained",
      "Transient"
    )
  ) %>%
  droplevels() %>%
  make_fate_plot(
    panel_title = "Sustained and transient responses",
    legend_breaks = c(
      "Retained",
      "Not retained"
    )
  )


p_biphasic <- pooled_fate_df %>%
  dplyr::filter(
    response_class == "Biphasic"
  ) %>%
  droplevels() %>%
  make_fate_plot(
    panel_title = "Biphasic responses",
    legend_breaks = c(
      "One-direction dominant",
      "Masked"
    )
  )

# -------------------- S4A: Representative temporal heatmaps --------------------
# PART D. CREATE p_Th_light_heavy

# 12. Strict heatmap classification helpers

is_contiguous <- function(idx) {
  length(idx) <= 1 ||
    all(diff(idx) == 1)
}


nonresponse_is_clean <- function(
    status_vec,
    fc_vec,
    p_vec,
    no_fc_limit = 0.35,
    p_cutoff = 0.05
) {
  
  no_idx <- which(
    status_vec == "No"
  )
  
  if (length(no_idx) == 0) {
    return(TRUE)
  }
  
  all(
    is.finite(fc_vec[no_idx]) &
      is.finite(p_vec[no_idx]) &
      abs(fc_vec[no_idx]) <=
      no_fc_limit &
      p_vec[no_idx] >=
      p_cutoff
  )
}


is_true_transient <- function(
    status_vec,
    direction
) {
  
  idx <- which(
    status_vec == direction
  )
  
  if (
    length(idx) < 1 ||
    length(idx) > 2
  ) {
    return(FALSE)
  }
  
  if (!is_contiguous(idx)) {
    return(FALSE)
  }
  
  if (
    min(idx) == 1 ||
    max(idx) ==
    length(status_vec)
  ) {
    return(FALSE)
  }
  
  all(
    status_vec[-idx] == "No"
  )
}


classify_strict_heatmap_pattern <- function(
    status_6h,
    status_12h,
    status_24h,
    status_48h,
    log2FC_6h,
    log2FC_12h,
    log2FC_24h,
    log2FC_48h,
    p_value_6h,
    p_value_12h,
    p_value_24h,
    p_value_48h,
    no_fc_limit = 0.35,
    p_cutoff = 0.05
) {
  
  status_vec <- as.character(c(
    status_6h,
    status_12h,
    status_24h,
    status_48h
  ))
  
  fc_vec <- as.numeric(c(
    log2FC_6h,
    log2FC_12h,
    log2FC_24h,
    log2FC_48h
  ))
  
  p_vec <- as.numeric(c(
    p_value_6h,
    p_value_12h,
    p_value_24h,
    p_value_48h
  ))
  
  if (
    any(is.na(status_vec)) ||
    any(!is.finite(fc_vec)) ||
    any(!is.finite(p_vec))
  ) {
    return(NA_character_)
  }
  
  has_up <- any(
    status_vec == "Up"
  )
  
  has_down <- any(
    status_vec == "Down"
  )
  
  no_response_clean <-
    nonresponse_is_clean(
      status_vec,
      fc_vec,
      p_vec,
      no_fc_limit,
      p_cutoff
    )
  
  up_idx <- which(
    status_vec == "Up"
  )
  
  down_idx <- which(
    status_vec == "Down"
  )
  
  if (
    has_up &&
    has_down &&
    no_response_clean
  ) {
    
    if (
      is_contiguous(up_idx) &&
      is_contiguous(down_idx) &&
      max(up_idx) < min(down_idx)
    ) {
      return("Up-to-Down")
    }
    
    if (
      is_contiguous(up_idx) &&
      is_contiguous(down_idx) &&
      max(down_idx) < min(up_idx)
    ) {
      return("Down-to-Up")
    }
  }
  
  if (
    sum(status_vec == "Up") >= 3 &&
    !has_down &&
    no_response_clean
  ) {
    return("Sustained Up")
  }
  
  if (
    sum(status_vec == "Down") >= 3 &&
    !has_up &&
    no_response_clean
  ) {
    return("Sustained Down")
  }
  
  if (
    !has_down &&
    is_true_transient(
      status_vec,
      "Up"
    ) &&
    no_response_clean
  ) {
    return("Transient Up")
  }
  
  if (
    !has_up &&
    is_true_transient(
      status_vec,
      "Down"
    ) &&
    no_response_clean
  ) {
    return("Transient Down")
  }
  
  NA_character_
}


calculate_representative_score <- function(
    status_6h,
    status_12h,
    status_24h,
    status_48h,
    log2FC_6h,
    log2FC_12h,
    log2FC_24h,
    log2FC_48h
) {
  
  status_vec <- as.character(c(
    status_6h,
    status_12h,
    status_24h,
    status_48h
  ))
  
  fc_vec <- as.numeric(c(
    log2FC_6h,
    log2FC_12h,
    log2FC_24h,
    log2FC_48h
  ))
  
  response_idx <- which(
    status_vec %in% c(
      "Up",
      "Down"
    )
  )
  
  no_idx <- which(
    status_vec == "No"
  )
  
  if (length(response_idx) == 0) {
    return(NA_real_)
  }
  
  signal_score <- mean(
    abs(fc_vec[response_idx])
  )
  
  background_score <- if (
    length(no_idx) > 0
  ) {
    max(abs(fc_vec[no_idx]))
  } else {
    0
  }
  
  signal_score - background_score
}


# 13. Prepare strict heatmap candidates

fc_columns <- c(
  "log2FC_6h",
  "log2FC_12h",
  "log2FC_24h",
  "log2FC_48h",
  "pooled_log2FC"
)

p_columns <- c(
  "p_value_6h",
  "p_value_12h",
  "p_value_24h",
  "p_value_48h",
  "pooled_p_value"
)


trajectory_heatmap_strict <- trajectory_df_simple %>%
  dplyr::filter(
    dplyr::if_all(
      dplyr::all_of(fc_columns),
      ~ is.finite(.x)
    ),
    
    dplyr::if_all(
      dplyr::all_of(p_columns),
      ~ is.finite(.x)
    )
  ) %>%
  dplyr::mutate(
    heatmap_class = purrr::pmap_chr(
      list(
        status_6h,
        status_12h,
        status_24h,
        status_48h,
        log2FC_6h,
        log2FC_12h,
        log2FC_24h,
        log2FC_48h,
        p_value_6h,
        p_value_12h,
        p_value_24h,
        p_value_48h
      ),
      classify_strict_heatmap_pattern,
      no_fc_limit = 0.35,
      p_cutoff = 0.05
    ),
    
    representative_score =
      purrr::pmap_dbl(
        list(
          status_6h,
          status_12h,
          status_24h,
          status_48h,
          log2FC_6h,
          log2FC_12h,
          log2FC_24h,
          log2FC_48h
        ),
        calculate_representative_score
      ),
    
    primary_gene =
      dplyr::case_when(
        !is.na(PG.Genes) &
          PG.Genes != "" ~
          stringr::str_extract(
            PG.Genes,
            "^[^;]+"
          ),
        
        TRUE ~
          PG.ProteinAccessions
      )
  ) %>%
  dplyr::filter(
    !is.na(heatmap_class),
    is.finite(representative_score)
  )


# 14. Heatmap function

plot_strict_temporal_heatmap <- function(
    data,
    treatment_choice,
    metric_choice,
    n_per_class = 10,
    max_fill = 2
) {
  
  class_order <- c(
    "Sustained Up",
    "Sustained Down",
    "Transient Up",
    "Transient Down",
    "Up-to-Down",
    "Down-to-Up"
  )
  
  selected_proteins <- data %>%
    dplyr::filter(
      treatment == treatment_choice,
      Metric == metric_choice,
      heatmap_class %in% class_order
    ) %>%
    dplyr::mutate(
      heatmap_class = factor(
        heatmap_class,
        levels = class_order
      )
    ) %>%
    dplyr::group_by(
      heatmap_class
    ) %>%
    dplyr::slice_max(
      order_by =
        representative_score,
      n = n_per_class,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      heatmap_class,
      dplyr::desc(
        representative_score
      )
    ) %>%
    dplyr::mutate(
      protein_label =
        make.unique(primary_gene),
      
      protein_label = factor(
        protein_label,
        levels = rev(
          unique(protein_label)
        )
      )
    )
  
  if (
    nrow(selected_proteins) == 0
  ) {
    stop(
      paste0(
        "No strict representative proteins were available for ",
        treatment_choice,
        " ",
        metric_choice,
        "."
      )
    )
  }
  
  heatmap_long <- selected_proteins %>%
    dplyr::select(
      protein_label,
      heatmap_class,
      log2FC_6h,
      log2FC_12h,
      log2FC_24h,
      log2FC_48h,
      pooled_log2FC
    ) %>%
    tidyr::pivot_longer(
      cols = c(
        log2FC_6h,
        log2FC_12h,
        log2FC_24h,
        log2FC_48h,
        pooled_log2FC
      ),
      names_to = "Time",
      values_to = "log2FC"
    ) %>%
    dplyr::mutate(
      Time = dplyr::recode(
        Time,
        log2FC_6h = "6h",
        log2FC_12h = "12h",
        log2FC_24h = "24h",
        log2FC_48h = "48h",
        pooled_log2FC = "Pooled"
      ),
      
      Time = factor(
        Time,
        levels = c(
          "6h",
          "12h",
          "24h",
          "48h",
          "Pooled"
        )
      )
    )
  
  p <- ggplot(
    heatmap_long,
    aes(
      x = Time,
      y = protein_label,
      fill = log2FC
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.2
    ) +
    facet_grid(
      heatmap_class ~ .,
      scales = "free_y",
      space = "free_y",
      drop = TRUE
    ) +
    scale_fill_gradient2(
      low = "#8E77B8",
      mid = "white",
      high = "#F2B84B",
      midpoint = 0,
      limits = c(
        -max_fill,
        max_fill
      ),
      oob = scales::squish,
      na.value = "white",
      name = "log2FC"
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid =
        element_blank(),
      strip.background =
        element_rect(
          fill = "grey95",
          color = "grey70"
        ),
      strip.text.y =
        element_text(
          face = "bold",
          angle = 0,
          size = 9
        ),
      axis.text.y =
        element_text(size = 7),
      axis.text.x =
        element_text(
          face = "bold",
          size = 10
        ),
      plot.title =
        element_text(face = "bold"),
      legend.position = "right"
    )
  
  list(
    plot = p,
    selected_proteins =
      selected_proteins,
    heatmap_data =
      heatmap_long
  )
}


# 15. Th light and heavy heatmaps

hm_Th_light <-
  plot_strict_temporal_heatmap(
    data =
      trajectory_heatmap_strict,
    treatment_choice = "Th",
    metric_choice = "light",
    n_per_class = 10,
    max_fill = 2
  )


hm_Th_heavy <-
  plot_strict_temporal_heatmap(
    data =
      trajectory_heatmap_strict,
    treatment_choice = "Th",
    metric_choice = "heavy",
    n_per_class = 10,
    max_fill = 2
  )


p_Th_light_heavy <- (
  hm_Th_light$plot +
    labs(title = "Th vs DMSO – Light") |
    hm_Th_heavy$plot +
    labs(title = "Th vs DMSO – Heavy")
) +
  patchwork::plot_layout(
    guides = "collect"
  ) +
  patchwork::plot_annotation(
    title =
      "Representative temporal response patterns under Th treatment"
  ) &
  theme(
    legend.position = "right",
    plot.title =
      element_text(face = "bold")
  )

# -------------------- S4D-F: Sustained response retention analysis --------------------
# Preserve the original rounded 0.58 threshold in this final analysis block.
treatment_keep <- "Th"
metrics_keep   <- c("light", "heavy")
time_levels    <- c(6, 12, 24, 48)

fc_cutoff <- 0.58
p_cutoff  <- 0.05

retention_colors <- c(
  "Retained"     = "#8564A8",
  "Not retained" = "#CBB8DC"
)

normalize_metric <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    x %in% c("light", "l") ~ "light",
    x %in% c("heavy", "h") ~ "heavy",
    x %in% c("total", "h+l", "h + l") ~ "total",
    x %in% c("hl", "h/l", "ratio") ~ "HL",
    TRUE ~ x
  )
}

get_status_local <- function(log2FC, p_value, fc_cutoff = 0.58, p_cutoff = 0.05) {
  dplyr::case_when(
    is.na(log2FC) | is.na(p_value) ~ NA_character_,
    p_value < p_cutoff & log2FC >=  fc_cutoff ~ "Up",
    p_value < p_cutoff & log2FC <= -fc_cutoff ~ "Down",
    TRUE ~ "No"
  )
}

# ------------------------------------------------------------
# 1. LINK protein_row_id <-> PG.ProteinAccessions (needed to
#    match df3_cv, which only has accessions, to TR_stats)
# ------------------------------------------------------------

protein_key_accession <- TR_stats %>%
  dplyr::transmute(
    protein_row_id = as.character(protein_row_id),
    PG.ProteinAccessions = as.character(PG.ProteinAccessions)
  ) %>%
  dplyr::filter(!is.na(protein_row_id), !is.na(PG.ProteinAccessions)) %>%
  dplyr::distinct()

if (anyDuplicated(protein_key_accession$PG.ProteinAccessions)) {
  stop("Ambiguous accession-to-row mapping in TR_stats; check the original protein identifiers.")
}
if (!"protein_row_id" %in% colnames(trajectory_df_simple)) {
  trajectory_df_simple <- trajectory_df_simple %>%
    dplyr::mutate(PG.ProteinAccessions = as.character(PG.ProteinAccessions)) %>%
    dplyr::left_join(protein_key_accession, by = "PG.ProteinAccessions")
}

trajectory_df_simple <- trajectory_df_simple %>%
  dplyr::mutate(protein_row_id = as.character(protein_row_id))

# ------------------------------------------------------------
# 2. TIME-RESOLVED STATS FOR Th, LIGHT/HEAVY
# ------------------------------------------------------------

tr_stats_th <- TR_stats %>%
  dplyr::mutate(
    protein_row_id = as.character(protein_row_id),
    treatment = as.character(treatment),
    Metric = normalize_metric(Metric),
    time_h = as.numeric(as.character(time_h))
  ) %>%
  dplyr::filter(
    treatment == treatment_keep,
    Metric %in% metrics_keep,
    time_h %in% time_levels
  )

# ------------------------------------------------------------
# 3. REBUILD POOLED (UNCORRECTED) LIGHT/HEAVY STATS FROM df3_cv
# ------------------------------------------------------------

pooled_stats_df3 <- dplyr::bind_rows(
  df3_cv %>%
    dplyr::transmute(
      PG.ProteinAccessions = as.character(PG.ProteinAccessions),
      Metric = "light",
      pooled_log2FC  = light_thg_vs_con,
      pooled_p_value = light_thg_vs_con_p
    ),
  df3_cv %>%
    dplyr::transmute(
      PG.ProteinAccessions = as.character(PG.ProteinAccessions),
      Metric = "heavy",
      pooled_log2FC  = heavy_thg_vs_con,
      pooled_p_value = heavy_thg_vs_con_p
    )
) %>%
  dplyr::left_join(protein_key_accession, by = "PG.ProteinAccessions")

# ------------------------------------------------------------
# 4. SUSTAINED LIGHT/HEAVY PROTEINS + RETENTION STATUS
# ------------------------------------------------------------

sustained_base_th <- trajectory_df_simple %>%
  dplyr::mutate(
    protein_row_id = as.character(protein_row_id),
    treatment = as.character(treatment),
    Metric = normalize_metric(Metric)
  ) %>%
  dplyr::filter(
    treatment == treatment_keep,
    Metric %in% metrics_keep,
    trajectory_class == "Sustained"
  ) %>%
  dplyr::select(
    protein_row_id, treatment, Metric,
    status_6h, status_12h, status_24h, status_48h,
    trajectory_class, response_direction
  ) %>%
  dplyr::distinct()

sustained_th_assessed <- sustained_base_th %>%
  dplyr::left_join(
    pooled_stats_df3 %>% dplyr::select(protein_row_id, Metric, pooled_log2FC, pooled_p_value),
    by = c("protein_row_id", "Metric")
  ) %>%
  dplyr::mutate(
    pooled_status = get_status_local(pooled_log2FC, pooled_p_value, fc_cutoff, p_cutoff),
    retained_binary = !is.na(pooled_status) & pooled_status == response_direction,
    retention_group = dplyr::case_when(
      is.na(pooled_status) ~ NA_character_,
      retained_binary ~ "Retained",
      TRUE ~ "Not retained"
    ),
    retention_group = factor(retention_group, levels = c("Retained", "Not retained")),
    direction_sign = dplyr::if_else(response_direction == "Up", 1, -1)
  ) %>%
  dplyr::filter(!is.na(retention_group))

# ------------------------------------------------------------
# 5. PLOT 1 — TIME-POINT CONTRIBUTION WEIGHTS (p_weight_time)
# ------------------------------------------------------------

weight_protein <- tr_stats_th %>%
  dplyr::group_by(protein_row_id, Metric) %>%
  dplyr::filter(
    dplyr::n_distinct(time_h) == length(time_levels),
    all(time_levels %in% time_h),
    all(is.finite(control_mean)), all(control_mean > 0),
    all(is.finite(treatment_mean)), all(treatment_mean >= 0)
  ) %>%
  dplyr::mutate(control_weight = control_mean / sum(control_mean)) %>%
  dplyr::ungroup()

weight_sustained <- weight_protein %>%
  dplyr::inner_join(
    sustained_th_assessed %>%
      dplyr::select(protein_row_id, Metric, retention_group),
    by = c("protein_row_id", "Metric")
  )

weight_summary_by_retention <- weight_sustained %>%
  dplyr::group_by(Metric, retention_group, time_h) %>%
  dplyr::summarise(
    n_proteins = dplyr::n_distinct(protein_row_id),
    median_weight = stats::median(control_weight, na.rm = TRUE),
    q25 = stats::quantile(control_weight, 0.25, na.rm = TRUE, names = FALSE),
    q75 = stats::quantile(control_weight, 0.75, na.rm = TRUE, names = FALSE),
    .groups = "drop"
  )

p_weight_time <- ggplot(
  weight_summary_by_retention,
  aes(x = time_h, y = median_weight, group = retention_group,
      color = retention_group, fill = retention_group)
) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  facet_wrap(~Metric, nrow = 1) +
  scale_x_continuous(breaks = time_levels) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_color_manual(values = retention_colors) +
  scale_fill_manual(values = retention_colors) +
  labs(x = "Time after labeling (h)", y = "Contribution", color = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_blank())

# ------------------------------------------------------------
# 6. PLOT 2 — TEMPORAL TRAJECTORIES (p_trajectory)
# ------------------------------------------------------------

trajectory_long <- sustained_th_assessed %>%
  dplyr::select(protein_row_id, Metric, direction_sign, retention_group) %>%
  dplyr::inner_join(
    tr_stats_th %>% dplyr::select(protein_row_id, Metric, time_h, log2FC),
    by = c("protein_row_id", "Metric")
  ) %>%
  dplyr::mutate(aligned_log2FC = log2FC * direction_sign)

trajectory_summary <- trajectory_long %>%
  dplyr::group_by(Metric, retention_group, time_h) %>%
  dplyr::summarise(
    n_proteins = dplyr::n_distinct(protein_row_id),
    median_aligned_log2FC = stats::median(aligned_log2FC, na.rm = TRUE),
    q25 = stats::quantile(aligned_log2FC, 0.25, na.rm = TRUE, names = FALSE),
    q75 = stats::quantile(aligned_log2FC, 0.75, na.rm = TRUE, names = FALSE),
    .groups = "drop"
  )

p_trajectory <- ggplot(
  trajectory_summary,
  aes(x = time_h, y = median_aligned_log2FC, group = retention_group,
      color = retention_group, fill = retention_group)
) +
  geom_hline(yintercept = fc_cutoff, linetype = 2, linewidth = 0.5) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  facet_wrap(~Metric, nrow = 1) +
  scale_x_continuous(breaks = time_levels) +
  scale_color_manual(values = retention_colors) +
  scale_fill_manual(values = retention_colors) +
  labs(x = "Time after labeling (h)", y = "Direction-aligned log2FC", color = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_blank())

# ------------------------------------------------------------
# 7. PLOT 3 — WHY SUSTAINED RESPONSES WERE NOT RETAINED,
#    ACROSS ALL FOUR METRICS (p_not_retained_all_metrics)
#    Uses the pooled results already stored in trajectory_df_simple.
# ------------------------------------------------------------

reason_levels <- c(
  "Both FC and p fail",
  "FC below cutoff only",
  "p >= 0.05 only",
  "Opposite direction"
)

reason_colors <- c(
  "Both FC and p fail"    = "#6E4E8E",
  "FC below cutoff only"  = "#9272B1",
  "p >= 0.05 only"        = "#B79DCE",
  "Opposite direction"    = "#DCCEE8"
)

not_retained_data <- trajectory_df_simple %>%
  dplyr::filter(
    treatment == "Th",
    Metric %in% c("light", "heavy", "total", "HL"),
    trajectory_class == "Sustained"
  ) %>%
  dplyr::mutate(
    aligned_pooled_log2FC = dplyr::case_when(
      response_direction == "Up"   ~  pooled_log2FC,
      response_direction == "Down" ~ -pooled_log2FC,
      TRUE ~ NA_real_
    ),
    not_retained_reason = dplyr::case_when(
      is.na(pooled_log2FC) | is.na(pooled_p_value) ~ "Missing pooled result",
      retained_binary == TRUE ~ "Retained",
      aligned_pooled_log2FC <= 0 ~ "Opposite direction",
      aligned_pooled_log2FC > 0 & aligned_pooled_log2FC < fc_cutoff & pooled_p_value >= p_cutoff ~ "Both FC and p fail",
      aligned_pooled_log2FC > 0 & aligned_pooled_log2FC < fc_cutoff & pooled_p_value < p_cutoff  ~ "FC below cutoff only",
      aligned_pooled_log2FC >= fc_cutoff & pooled_p_value >= p_cutoff ~ "p >= 0.05 only",
      TRUE ~ "Other"
    ),
    Metric = dplyr::recode(Metric,
                           light = "Light", heavy = "Heavy",
                           total = "Total (H + L)", HL = "H/L ratio"
    ),
    Metric = factor(Metric, levels = c("Light", "Heavy", "Total (H + L)", "H/L ratio"))
  )

not_retained_reason_summary <- not_retained_data %>%
  dplyr::filter(not_retained_reason %in% reason_levels) %>%
  dplyr::mutate(not_retained_reason = factor(not_retained_reason, levels = reason_levels)) %>%
  dplyr::count(Metric, not_retained_reason, name = "n_proteins", .drop = FALSE) %>%
  dplyr::group_by(Metric) %>%
  dplyr::mutate(percentage = n_proteins / sum(n_proteins)) %>%
  dplyr::ungroup()

p_not_retained_all_metrics <- ggplot(
  not_retained_reason_summary,
  aes(x = Metric, y = percentage, fill = not_retained_reason)
) +
  geom_col(width = 0.68, position = position_stack(reverse = TRUE)) +
  geom_text(
    aes(label = dplyr::if_else(percentage >= 0.035, paste0(round(percentage * 100), "%"), "")),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3.8, color = "white"
  ) +
  coord_flip() +
  scale_y_continuous(
    limits = c(0, 1), breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1), expand = c(0, 0)
  ) +
  scale_fill_manual(values = reason_colors, breaks = reason_levels, drop = FALSE) +
  labs(x = NULL, y = "Percentage of not-retained sustained proteins", fill = NULL) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "bottom",
    legend.key.width = grid::unit(0.5, "cm"),
    axis.text.y = element_text(size = 11)
  )

# -------------------- Save plots --------------------
p_S4A <- (hm_Th_light$plot + labs(title = "Th vs DMSO – Light") |
          hm_Th_heavy$plot + labs(title = "Th vs DMSO – Heavy")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
p_S4B <- p_sustained_transient
p_S4C <- p_biphasic
p_S4D <- p_not_retained_all_metrics
p_S4E <- p_weight_time
p_S4F <- p_trajectory
ggsave(file.path(output_dir, "Figure S4A.pdf"), p_S4A, width = 12, height = 9, units = "in")
ggsave(file.path(output_dir, "Figure S4B.pdf"), p_S4B, width = 8, height = 6, units = "in")
ggsave(file.path(output_dir, "Figure S4C.pdf"), p_S4C, width = 4.7, height = 6, units = "in")
ggsave(file.path(output_dir, "Figure S4D.pdf"), p_S4D, width = 6, height = 3.5, units = "in")
ggsave(file.path(output_dir, "Figure S4E.pdf"), p_S4E, width = 5, height = 3.5, units = "in")
ggsave(file.path(output_dir, "Figure S4F.pdf"), p_S4F, width = 5, height = 3.5, units = "in")
p_S4 <- p_S4A / ((p_S4B | p_S4C) + plot_layout(widths = c(2, 1))) /
  ((p_S4D | p_S4E | p_S4F) + plot_layout(widths = c(1.3, 1, 1))) +
  plot_layout(heights = c(2.6, 1.8, 1))
ggsave(file.path(output_dir, "Figure S4.pdf"), p_S4, width = 15, height = 20, units = "in")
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
# S4A: export the exact representative proteins selected by the heatmap function.
# Unclipped log2FC values are retained even when the color scale saturates at +/-2.
heatmap_source <- function(hm, metric) {
  hm$selected_proteins %>%
    mutate(Metric = metric, protein_label = as.character(protein_label), heatmap_class = as.character(heatmap_class)) %>%
    dplyr::select(Metric, heatmap_class, protein_label, all_of(id_cols),
                  all_of(fc_columns), all_of(p_columns), representative_score)
}
source_A <- bind_rows(heatmap_source(hm_Th_light, "Light"), heatmap_source(hm_Th_heavy, "Heavy"))
# S4B/C: counts, denominators and percentages used for the stacked bars.
fate_source <- function(classes, outcomes) {
  pooled_fate_df %>%
    filter(response_class %in% classes) %>%
    mutate(outcome = factor(as.character(outcome), levels = outcomes)) %>%
    dplyr::select(treatment, Metric, response_class, n_assessed, outcome, n_proteins, percent) %>%
    pivot_wider(names_from = outcome, values_from = c(n_proteins, percent), names_glue = "{outcome} {.value}", values_fill = 0, names_expand = TRUE) %>%
    arrange(treatment, response_class, Metric)
}
source_B <- fate_source(c("Sustained", "Transient"), c("Retained", "Not retained"))
source_C <- fate_source("Biphasic", c("One-direction dominant", "Masked"))
# S4D: exactly the four plotted reasons (missing pooled results are excluded).
source_D <- not_retained_reason_summary %>%
  group_by(Metric) %>% mutate(n_not_retained = sum(n_proteins), percent = percentage * 100) %>% ungroup() %>%
  dplyr::select(Metric, n_not_retained, not_retained_reason, n_proteins, percent) %>%
  pivot_wider(names_from = not_retained_reason, values_from = c(n_proteins, percent), names_glue = "{not_retained_reason} {.value}", values_fill = 0)
# Attach protein identities from the original time-resolved input.
protein_key <- TR_stats %>% dplyr::select(protein_row_id, all_of(id_cols)) %>% distinct()
if (anyDuplicated(protein_key$protein_row_id)) stop("Ambiguous protein_row_id in TR_stats.")
source_E <- weight_sustained %>%
  wide_time("control_weight", c("protein_row_id", "Metric", "retention_group")) %>%
  left_join(protein_key, by = "protein_row_id") %>%
  relocate(all_of(id_cols), .after = protein_row_id)
source_F <- trajectory_long %>%
  wide_time("aligned_log2FC", c("protein_row_id", "Metric", "retention_group", "direction_sign")) %>%
  left_join(protein_key, by = "protein_row_id") %>%
  relocate(all_of(id_cols), .after = protein_row_id)
write_panel("Fig. S4a", "Selected representative Th-responsive proteins: original log2 fold changes and P values for each time point and pooled measurement.", source_A)
write_panel("Fig. S4b", "Sustained and transient response counts, denominators and retention percentages after pooling.", source_B)
write_panel("Fig. S4c", "Biphasic response counts, denominators and masked or one-direction-dominant percentages after pooling.", source_C)
write_panel("Fig. S4d", "Counts and percentages of non-retained sustained Th responses, grouped by reason; missing pooled results are excluded.", source_D)
write_panel("Fig. S4e", "Individual DMSO time-point intensity contributions (fractions) for retained and non-retained sustained responses; summary shows median and quartiles.", source_E, weight_summary_by_retention)
write_panel("Fig. S4f", "Individual direction-aligned Th versus DMSO log2 fold changes for retained and non-retained sustained responses; summary shows median and quartiles.", source_F, trajectory_summary)
saveWorkbook(wb, file.path(output_dir, "Figure S4 Source Data.xlsx"), overwrite = TRUE)
# Original figure denominators, for reproducibility checks only.
expected_n <- tibble::tribble(
  ~treatment, ~response_class, ~Metric, ~expected,
  "Tm", "Sustained", "Light", 1623, "Tm", "Sustained", "Heavy", 1614,
  "Tm", "Sustained", "Total (H + L)", 267, "Tm", "Sustained", "H/L ratio", 5128,
  "Tm", "Transient", "Light", 932, "Tm", "Transient", "Heavy", 1061,
  "Tm", "Transient", "Total (H + L)", 1223, "Tm", "Transient", "H/L ratio", 306,
  "Th", "Sustained", "Light", 1822, "Th", "Sustained", "Heavy", 2035,
  "Th", "Sustained", "Total (H + L)", 436, "Th", "Sustained", "H/L ratio", 5104,
  "Th", "Transient", "Light", 609, "Th", "Transient", "Heavy", 676,
  "Th", "Transient", "Total (H + L)", 862, "Th", "Transient", "H/L ratio", 216,
  "Tm", "Biphasic", "Light", 322, "Tm", "Biphasic", "Heavy", 309,
  "Tm", "Biphasic", "Total (H + L)", 245, "Tm", "Biphasic", "H/L ratio", 25,
  "Th", "Biphasic", "Light", 200, "Th", "Biphasic", "Heavy", 337,
  "Th", "Biphasic", "Total (H + L)", 174, "Th", "Biphasic", "H/L ratio", 32
)
check_n <- pooled_fate_df %>%
  distinct(treatment, response_class, Metric, n_assessed) %>%
  mutate(across(c(treatment, response_class, Metric), as.character)) %>%
  full_join(expected_n, by = c("treatment", "response_class", "Metric"))
if (nrow(check_n) == 24L && isTRUE(all(check_n$n_assessed == check_n$expected))) {
  message("S4B/C: all 24 denominators match the supplied figure.")
} else {
  warning("S4B/C: denominators differ from the supplied figure; check input statistics.")
  print(check_n %>% filter(is.na(n_assessed) | is.na(expected) | n_assessed != expected))
}
print(source_B)
print(source_C)
print(source_D)
print(p_S4)
message("Outputs saved under: ", normalizePath(output_dir))
