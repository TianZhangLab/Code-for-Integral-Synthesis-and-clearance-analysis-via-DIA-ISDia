# Figure 3: ISDia coverage and quantitative reproducibility
# Set the working directory to the repository containing the input TSV.
library(purrr)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(stringr)
library(patchwork)

df3 <- read.delim("20250402_121853_0327_A012_IT3.5_combine_Report.tsv", header = TRUE, sep = "\t")
df3 <- df3  %>%
  rename_with(
    ~gsub("X\\.[0-9]+\\.\\.[0-9]+_(con|tun|thg)([0-9]).*MS2Channel([0-9])", "\\1\\2_Channel\\3", .),
    starts_with("X.")
  )

#df3 CV calculate and count
# ---- Start of code block ----
safe_mean3 <- function(x) {
  if (sum(!is.na(x)) == 3) mean(x, na.rm = TRUE) else NA_real_
}

safe_se3 <- function(x) {
  if (sum(!is.na(x)) == 3) sd(x, na.rm = TRUE) / sqrt(3) else NA_real_
}

safe_sum2 <- function(x, y) {
  if_else(!is.na(x) & !is.na(y), x + y, NA_real_)
}

safe_ratio <- function(num, den) {
  if_else(!is.na(num) & !is.na(den), num / den, NA_real_)
}

safe_cv <- function(vec) {
  if (sum(!is.na(vec)) >= 3) {
    sd(vec, na.rm = TRUE) / mean(vec, na.rm = TRUE) * 100} else {
      NA_real_}}

safe_ttest_3 <- function(x, y) {
  if (sum(!is.na(x)) >= 3 && sum(!is.na(y)) >= 3) {
    tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
  } else {
    NA_real_
  }
}


calculate_cv <- function(df) {
  df %>%
    mutate(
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
    rowwise() %>%
    mutate(
      # Mean & SE
      con_light_mean = safe_mean3(c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_mean = safe_mean3(c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_mean = safe_mean3(c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      
      con_light_SE = safe_se3(c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_SE = safe_se3(c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_SE = safe_se3(c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      
      con_heavy_mean = safe_mean3(c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_mean = safe_mean3(c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_mean = safe_mean3(c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      
      con_heavy_SE = safe_se3(c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_SE = safe_se3(c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_SE = safe_se3(c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      
      con_total_mean = safe_mean3(c_across(c(con1_total, con2_total, con3_total))),
      tun_total_mean = safe_mean3(c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_mean = safe_mean3(c_across(c(thg1_total, thg2_total, thg3_total))),
      
      con_total_SE = safe_se3(c_across(c(con1_total, con2_total, con3_total))),
      tun_total_SE = safe_se3(c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_SE = safe_se3(c_across(c(thg1_total, thg2_total, thg3_total))),
      
      con_HL_mean = safe_mean3(c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_mean = safe_mean3(c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_mean = safe_mean3(c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      
      con_HL_SE = safe_se3(c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_SE = safe_se3(c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_SE = safe_se3(c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      
      # CVs
      con_light_CV = safe_cv(c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))),
      tun_light_CV = safe_cv(c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1))),
      thg_light_CV = safe_cv(c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1))),
      
      con_heavy_CV = safe_cv(c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))),
      tun_heavy_CV = safe_cv(c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2))),
      thg_heavy_CV = safe_cv(c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2))),
      
      con_total_CV = safe_cv(c_across(c(con1_total, con2_total, con3_total))),
      tun_total_CV = safe_cv(c_across(c(tun1_total, tun2_total, tun3_total))),
      thg_total_CV = safe_cv(c_across(c(thg1_total, thg2_total, thg3_total))),
      
      con_HL_CV = safe_cv(c_across(c(con1_HL, con2_HL, con3_HL))),
      tun_HL_CV = safe_cv(c_across(c(tun1_HL, tun2_HL, tun3_HL))),
      thg_HL_CV = safe_cv(c_across(c(thg1_HL, thg2_HL, thg3_HL))),
      
      # log2 fold change
      light_tun_vs_con = log2(tun_light_mean / con_light_mean),
      light_thg_vs_con = log2(thg_light_mean / con_light_mean),
      heavy_tun_vs_con = log2(tun_heavy_mean / con_heavy_mean),
      heavy_thg_vs_con = log2(thg_heavy_mean / con_heavy_mean),
      total_tun_vs_con = log2(tun_total_mean / con_total_mean),
      total_thg_vs_con = log2(thg_total_mean / con_total_mean),
      HL_tun_vs_con = log2(tun_HL_mean / con_HL_mean),
      HL_thg_vs_con = log2(thg_HL_mean / con_HL_mean),
      
      # p-values
      light_tun_vs_con_p = safe_ttest_3(
        c_across(c(tun1_Channel1, tun2_Channel1, tun3_Channel1)),
        c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))
      ),
      light_thg_vs_con_p = safe_ttest_3(
        c_across(c(thg1_Channel1, thg2_Channel1, thg3_Channel1)),
        c_across(c(con1_Channel1, con2_Channel1, con3_Channel1))
      ),
      heavy_tun_vs_con_p = safe_ttest_3(
        c_across(c(tun1_Channel2, tun2_Channel2, tun3_Channel2)),
        c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))
      ),
      heavy_thg_vs_con_p = safe_ttest_3(
        c_across(c(thg1_Channel2, thg2_Channel2, thg3_Channel2)),
        c_across(c(con1_Channel2, con2_Channel2, con3_Channel2))
      ),
      total_tun_vs_con_p = safe_ttest_3(
        c_across(c(tun1_total, tun2_total, tun3_total)),
        c_across(c(con1_total, con2_total, con3_total))
      ),
      total_thg_vs_con_p = safe_ttest_3(
        c_across(c(thg1_total, thg2_total, thg3_total)),
        c_across(c(con1_total, con2_total, con3_total))
      ),
      HL_tun_vs_con_p = safe_ttest_3(
        c_across(c(tun1_HL, tun2_HL, tun3_HL)),
        c_across(c(con1_HL, con2_HL, con3_HL))
      ),
      HL_thg_vs_con_p = safe_ttest_3(
        c_across(c(thg1_HL, thg2_HL, thg3_HL)),
        c_across(c(con1_HL, con2_HL, con3_HL))
      )
    ) %>%
    ungroup()
}
df3_cv <- calculate_cv(df3) 

# Recompute from the repository TSV; no external cached CSV required.

treat_colors<-c("DMSO" = "#1F81BD",
                "Tm"   = "#EB8124",
                "Th"   = "#B9B9B9")

#count protein with 3 replicates
count_proteins_with_3_reps <- function(df) {
  replicate_groups <- list(
    con_light = c("con1_Channel1", "con2_Channel1", "con3_Channel1"),
    con_heavy = c("con1_Channel2", "con2_Channel2", "con3_Channel2"),
    con_total = c("con1_total", "con2_total", "con3_total"),
    con_HL = c("con1_HL", "con2_HL", "con3_HL"),
    
    tun_light = c("tun1_Channel1", "tun2_Channel1", "tun3_Channel1"),
    tun_heavy = c("tun1_Channel2", "tun2_Channel2", "tun3_Channel2"),
    tun_total = c("tun1_total", "tun2_total", "tun3_total"),
    tun_HL = c("tun1_HL", "tun2_HL", "tun3_HL"),
    
    thg_light = c("thg1_Channel1", "thg2_Channel1", "thg3_Channel1"),
    thg_heavy = c("thg1_Channel2", "thg2_Channel2", "thg3_Channel2"),
    thg_total = c("thg1_total", "thg2_total", "thg3_total"),
    thg_HL = c("thg1_HL", "thg2_HL", "thg3_HL")
  )
  
  result <- data.frame(
    Condition = names(replicate_groups),
    Protein_Count = sapply(replicate_groups, function(cols) {
      sum(rowSums(!is.na(df[cols])) == 3)
    })
  )
  
  return(result)
}
cv_summary_df3 <- count_proteins_with_3_reps(df3_cv)

cv_summary_df3 <- cv_summary_df3 %>%
  mutate(
    Treatment = case_when(
      str_detect(Condition, "^con") ~ "DMSO",
      str_detect(Condition, "^tun") ~ "Tm",
      str_detect(Condition, "^thg") ~ "Th",
      TRUE ~ NA_character_
    ),
    Intensity = case_when(
      str_detect(Condition, "light") ~ "Light",
      str_detect(Condition, "heavy") ~ "Heavy",
      str_detect(Condition, "total") ~ "Total(H/L ratio)",
      str_detect(Condition, "HL") ~ "H/L",
      TRUE ~ NA_character_
    )
  )


df_facet <- cv_summary_df3 %>%
  filter(Intensity %in% c("Light", "Heavy", "Total(H/L ratio)")) %>%
  mutate(Intensity = recode(Intensity,
                            "Total(H/L ratio)" = "H+L (H/L)")) %>%
  mutate(Intensity = factor(Intensity, levels = c("Light", "Heavy", "H+L (H/L)")))

p_before <-ggplot(df_facet, aes(x = Treatment, y = Protein_Count, fill = Treatment)) +
  geom_col(width = 0.75)+
  geom_text(aes(label = Protein_Count), vjust = -0.3, size = 3, color = "black") +
  scale_fill_manual(values = treat_colors) +
  scale_y_continuous(limits = c(0, 10500),breaks=c(0,5000,10000)) +
  scale_x_discrete(limits = c("DMSO", "Tm", "Th"))+
  facet_wrap(~Intensity, nrow = 1, strip.position = "top") +
  labs(
    x = "Treatment",
    y = "Protein Count"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 9),
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 9, color = "black"),
    legend.position = "none",
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    panel.spacing = unit(1.5, "cm")
  )
# overlap counts (3 reps) for each metric
overlap_before <- tibble(
  Intensity = c("Light", "Heavy", "H+L (H/L)"),
  Protein_Count = c(
    sum(rowSums(!is.na(df3_cv[c("con1_Channel1","con2_Channel1","con3_Channel1")])) == 3 &
          rowSums(!is.na(df3_cv[c("tun1_Channel1","tun2_Channel1","tun3_Channel1")])) == 3 &
          rowSums(!is.na(df3_cv[c("thg1_Channel1","thg2_Channel1","thg3_Channel1")])) == 3),
    sum(rowSums(!is.na(df3_cv[c("con1_Channel2","con2_Channel2","con3_Channel2")])) == 3 &
          rowSums(!is.na(df3_cv[c("tun1_Channel2","tun2_Channel2","tun3_Channel2")])) == 3 &
          rowSums(!is.na(df3_cv[c("thg1_Channel2","thg2_Channel2","thg3_Channel2")])) == 3),
    sum(rowSums(!is.na(df3_cv[c("con1_total","con2_total","con3_total")])) == 3 &
          rowSums(!is.na(df3_cv[c("tun1_total","tun2_total","tun3_total")])) == 3 &
          rowSums(!is.na(df3_cv[c("thg1_total","thg2_total","thg3_total")])) == 3)
  )
) %>%
  mutate(Intensity = factor(Intensity, levels = c("Light","Heavy","H+L (H/L)")))

p_overlap_before <- ggplot(overlap_before, aes(x = Intensity, y = Protein_Count)) +
  geom_col(width = 0.75, fill = "#6C63B5") +
  geom_text(aes(label = Protein_Count), vjust = -0.3, size = 2.5, color = "black") +
  scale_y_continuous(limits = c(0, 10500), breaks = c(0, 5000, 10000)) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 9, color = "black"),
    legend.position = "none",
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.margin = margin(5, 5, 5, 5)
  )

# put overlap panel on the right
p_3b <- p_before + p_overlap_before + plot_layout(widths = c(3, 1))
print(p_3b)

#count protein in 3 replicates with CV<20%
count_proteins_3reps_cv20 <- function(df, cv_cutoff = 20) {
  groups <- tibble::tribble(
    ~Condition,     ~rep_cols,                                                       ~cv_col,
    "con_light",    c("con1_Channel1","con2_Channel1","con3_Channel1"),              "con_light_CV",
    "con_heavy",    c("con1_Channel2","con2_Channel2","con3_Channel2"),              "con_heavy_CV",
    "con_total",    c("con1_total","con2_total","con3_total"),                       "con_total_CV",
    "con_HL",       c("con1_HL","con2_HL","con3_HL"),                                "con_HL_CV",
    
    "tun_light",    c("tun1_Channel1","tun2_Channel1","tun3_Channel1"),              "tun_light_CV",
    "tun_heavy",    c("tun1_Channel2","tun2_Channel2","tun3_Channel2"),              "tun_heavy_CV",
    "tun_total",    c("tun1_total","tun2_total","tun3_total"),                       "tun_total_CV",
    "tun_HL",       c("tun1_HL","tun2_HL","tun3_HL"),                                "tun_HL_CV",
    
    "thg_light",    c("thg1_Channel1","thg2_Channel1","thg3_Channel1"),              "thg_light_CV",
    "thg_heavy",    c("thg1_Channel2","thg2_Channel2","thg3_Channel2"),              "thg_heavy_CV",
    "thg_total",    c("thg1_total","thg2_total","thg3_total"),                       "thg_total_CV",
    "thg_HL",       c("thg1_HL","thg2_HL","thg3_HL"),                                "thg_HL_CV"
  )
  
  out <- groups %>%
    rowwise() %>%
    mutate(
      Protein_Count = {
        reps_ok <- rowSums(!is.na(df[rep_cols])) == 3
        cv_ok <- !is.na(df[[cv_col]]) & df[[cv_col]] < cv_cutoff
        sum(reps_ok & cv_ok, na.rm = TRUE)
      }
    ) %>%
    ungroup() %>%
    dplyr::select(Condition, Protein_Count)
  
  out
}

cv_summary_df3 <- count_proteins_3reps_cv20(df3_cv, cv_cutoff = 20) %>%
  mutate(
    Treatment = case_when(
      str_detect(Condition, "^con") ~ "DMSO",
      str_detect(Condition, "^tun") ~ "Tm",
      str_detect(Condition, "^thg") ~ "Th",
      TRUE ~ NA_character_
    ),
    Intensity = case_when(
      str_detect(Condition, "light") ~ "Light",
      str_detect(Condition, "heavy") ~ "Heavy",
      str_detect(Condition, "total") ~ "Total",
      str_detect(Condition, "HL") ~ "H/L ratio",
      TRUE ~ NA_character_
    )
  )

df_facet <- cv_summary_df3 %>%
  filter(Intensity %in% c("Light", "Heavy", "H/L ratio", "Total")) %>%
  mutate(
    Intensity = factor(Intensity, levels = c("Light", "Heavy", "H/L ratio", "Total")),
    Treatment = factor(Treatment, levels = c("DMSO", "Tm", "Th"))
  )

p_after <- ggplot(df_facet, aes(x = Treatment, y = Protein_Count, fill = Treatment)) +
  geom_col(width = 0.75, color = NA) +
  geom_text(aes(label = Protein_Count), vjust = -0.25, size = 3) +
  scale_fill_manual(values = c("DMSO" = "#1F81BD", "Tm" = "#EB8124", "Th" = "#B9B9B9")) +
  facet_wrap(~Intensity, nrow = 1, labeller = as_labeller(c(Light = "Light", Heavy = "Heavy", `H/L ratio` = "H/L", Total = "H+L"))) +
  labs(
    title = "Protein coverage",
    subtitle = "3 replicates with CV < 20",
    x = NULL,
    y = "Protein count"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5),
    plot.subtitle = element_text(size = 8, hjust = 0.5),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 9, color = "black"),
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 9),
    plot.margin = margin(5, 8, 5, 8)
  ) +
  expand_limits(y = max(df_facet$Protein_Count, na.rm = TRUE) * 1.12)


cv_cutoff <- 20

overlap_after <- tibble(
  Intensity = c("Light", "Heavy", "H/L ratio", "Total"),
  Protein_Count = c(
    sum(
      rowSums(!is.na(df3_cv[c("con1_Channel1","con2_Channel1","con3_Channel1")])) == 3 &
        rowSums(!is.na(df3_cv[c("tun1_Channel1","tun2_Channel1","tun3_Channel1")])) == 3 &
        rowSums(!is.na(df3_cv[c("thg1_Channel1","thg2_Channel1","thg3_Channel1")])) == 3 &
        !is.na(df3_cv$con_light_CV) & df3_cv$con_light_CV < cv_cutoff &
        !is.na(df3_cv$tun_light_CV) & df3_cv$tun_light_CV < cv_cutoff &
        !is.na(df3_cv$thg_light_CV) & df3_cv$thg_light_CV < cv_cutoff,
      na.rm = TRUE
    ),
    sum(
      rowSums(!is.na(df3_cv[c("con1_Channel2","con2_Channel2","con3_Channel2")])) == 3 &
        rowSums(!is.na(df3_cv[c("tun1_Channel2","tun2_Channel2","tun3_Channel2")])) == 3 &
        rowSums(!is.na(df3_cv[c("thg1_Channel2","thg2_Channel2","thg3_Channel2")])) == 3 &
        !is.na(df3_cv$con_heavy_CV) & df3_cv$con_heavy_CV < cv_cutoff &
        !is.na(df3_cv$tun_heavy_CV) & df3_cv$tun_heavy_CV < cv_cutoff &
        !is.na(df3_cv$thg_heavy_CV) & df3_cv$thg_heavy_CV < cv_cutoff,
      na.rm = TRUE
    ),
    sum(
      rowSums(!is.na(df3_cv[c("con1_HL","con2_HL","con3_HL")])) == 3 &
        rowSums(!is.na(df3_cv[c("tun1_HL","tun2_HL","tun3_HL")])) == 3 &
        rowSums(!is.na(df3_cv[c("thg1_HL","thg2_HL","thg3_HL")])) == 3 &
        !is.na(df3_cv$con_HL_CV) & df3_cv$con_HL_CV < cv_cutoff &
        !is.na(df3_cv$tun_HL_CV) & df3_cv$tun_HL_CV < cv_cutoff &
        !is.na(df3_cv$thg_HL_CV) & df3_cv$thg_HL_CV < cv_cutoff,
      na.rm = TRUE
    ),
    sum(
      rowSums(!is.na(df3_cv[c("con1_total","con2_total","con3_total")])) == 3 &
        rowSums(!is.na(df3_cv[c("tun1_total","tun2_total","tun3_total")])) == 3 &
        rowSums(!is.na(df3_cv[c("thg1_total","thg2_total","thg3_total")])) == 3 &
        !is.na(df3_cv$con_total_CV) & df3_cv$con_total_CV < cv_cutoff &
        !is.na(df3_cv$tun_total_CV) & df3_cv$tun_total_CV < cv_cutoff &
        !is.na(df3_cv$thg_total_CV) & df3_cv$thg_total_CV < cv_cutoff,
      na.rm = TRUE
    )
  )
) %>%
  mutate(
    Intensity = factor(Intensity, levels = c("Light", "Heavy", "H/L ratio", "Total"))
  )

p_overlap_after <- ggplot(overlap_after, aes(x = Intensity, y = Protein_Count)) +
  scale_x_discrete(labels = c(Light = "Light", Heavy = "Heavy", `H/L ratio` = "H/L", Total = "H+L")) +
  geom_col(width = 0.75, fill = "#6C63B5", color = NA) +
  geom_text(aes(label = Protein_Count), vjust = -0.25, size = 3, color = "black") +
  scale_y_continuous(
    limits = c(0, max(df_facet$Protein_Count, na.rm = TRUE) * 1.12),
    breaks = c(0, 2500, 5000, 7500)
  ) +
  labs(
    x = NULL,
    y = "Protein count"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 9, color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(1, "mm"),
    legend.position = "none",
    plot.margin = margin(5, 8, 5, 8)
  )

p_3d <- p_after + p_overlap_after + plot_layout(widths = c(4, 1.2))
print(p_3d)


#CV boxplot
# 1) reshape CV columns to long
cv_cols <- c(
  "con_light_CV","tun_light_CV","thg_light_CV",
  "con_heavy_CV","tun_heavy_CV","thg_heavy_CV",
  "con_total_CV","tun_total_CV","thg_total_CV",
  "con_HL_CV","tun_HL_CV","thg_HL_CV"
)

cv_long <- df3_cv %>%
  dplyr::select(PG.ProteinAccessions, PG.Genes, all_of(cv_cols)) %>%
  pivot_longer(
    cols = all_of(cv_cols),
    names_to = "key",
    values_to = "CV"
  ) %>%
  filter(is.finite(CV)) %>%
  mutate(
    Treatment = case_when(
      str_detect(key, "^con_") ~ "DMSO",
      str_detect(key, "^tun_") ~ "Tm",
      str_detect(key, "^thg_") ~ "Th",
      TRUE ~ NA_character_
    ),
    Metric = case_when(
      str_detect(key, "_light_") ~ "Light",
      str_detect(key, "_heavy_") ~ "Heavy",
      str_detect(key, "_total_") ~ "Total",
      str_detect(key, "_HL_") ~ "H/L ratio",
      TRUE ~ NA_character_
    ),
    Treatment = factor(Treatment, levels = c("DMSO","Tm","Th")),
    Metric = factor(Metric, levels = c("Light","Heavy","Total","H/L ratio"))
  )

# 2) plot: CV boxplot with 20% dashed line
p_3c <- ggplot(cv_long, aes(x = Treatment, y = CV, fill = Treatment)) +
  geom_boxplot(width = 0.75, color = "black", outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", color = "black", shape = 18, size = 2.6) +
  geom_hline(yintercept = 20, linetype = "dashed", linewidth = 0.6) +
  coord_cartesian(ylim = c(0, 50)) +
  scale_fill_manual(values = treat_colors) +
  labs(x = "Treatment", y = "CV (%)") +
  facet_wrap(~Metric, nrow = 1) +
  theme_classic() +
  theme(
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    axis.ticks.length = unit(0.18, "cm"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 11)
  )

print(p_3c)

# Individual replicate values used by both HSPA5 plots and Source Data.
get_hspa5_replicates <- function(df, protein_id = "P11021") {
  protein <- df %>% filter(grepl(protein_id, PG.ProteinAccessions))
  stopifnot(nrow(protein) == 1L)
  tidyr::expand_grid(metric = c("Light", "Heavy", "H+L", "H/L ratio"),
                     condition = c("DMSO", "Tm", "Th"), Replicate = 1:3) %>%
    mutate(prefix = recode(condition, DMSO = "con", Tm = "tun", Th = "thg"),
           suffix = recode(metric, Light = "Channel1", Heavy = "Channel2",
                           `H+L` = "total", `H/L ratio` = "HL"),
           Intensity = purrr::map_dbl(paste0(prefix, Replicate, "_", suffix),
                                      ~ protein[[.x]][1]),
           condition = factor(condition, levels = c("DMSO", "Tm", "Th")),
           metric = factor(metric, levels = c("Light", "Heavy", "H+L", "H/L ratio"))) %>%
    dplyr::select(metric, condition, Replicate, Intensity)
}
rep_3e <- get_hspa5_replicates(df3_cv)
stopifnot(nrow(rep_3e) == 36L, all(is.finite(rep_3e$Intensity)))

#HSPA5 
plot_protein_expression <- function(df, df_name, protein_id) {
  
  
  protein_df <- df %>%
    filter(grepl(protein_id, PG.ProteinAccessions))   
  
  gene_name <- protein_df$PG.Genes[1]
  
  protein_long <- protein_df %>%
    dplyr::select(
      con_light_mean, tun_light_mean, thg_light_mean,
      con_heavy_mean, tun_heavy_mean, thg_heavy_mean,
      con_total_mean, tun_total_mean, thg_total_mean,
      con_light_SE, tun_light_SE, thg_light_SE,
      con_heavy_SE, tun_heavy_SE, thg_heavy_SE,
      con_total_SE, tun_total_SE, thg_total_SE
    ) %>%
    pivot_longer(
      cols = everything(),
      names_to = c("condition", "channel", "stat"),
      names_pattern = "(con|tun|thg)_(.+?)_(.+)",
      values_to = "value"
    ) %>%
    pivot_wider(
      names_from = stat,
      values_from = value,
      values_fn = mean
    ) %>%
    mutate(
      channel = factor(channel, 
                       levels = c("light", "heavy", "total"),
                       labels = c("Light", "Heavy", "H+L")),
      condition = factor(condition, 
                         levels = c("con","tun", "thg" ),
                         labels = c("DMSO","Tm", "Th"))
    )
  
  
  protein_p_values <- protein_df %>%
    dplyr::select(light_tun_vs_con_p, light_thg_vs_con_p, heavy_tun_vs_con_p, 
           heavy_thg_vs_con_p, total_tun_vs_con_p, total_thg_vs_con_p)
  
  protein_long <- protein_long %>%
    cross_join(protein_p_values)
  
  
  protein_long <- protein_long %>%
    mutate(
      p_label = case_when(
        condition == "Tm" & channel == "Light" & light_tun_vs_con_p < 0.001 ~ "***",
        condition == "Tm" & channel == "Light" & light_tun_vs_con_p < 0.01 ~ "**",
        condition == "Tm" & channel == "Light" & light_tun_vs_con_p < 0.05 ~ "*",
        
        condition == "Th" & channel == "Light" & light_thg_vs_con_p < 0.001 ~ "***",
        condition == "Th" & channel == "Light" & light_thg_vs_con_p < 0.01 ~ "**",
        condition == "Th" & channel == "Light" & light_thg_vs_con_p < 0.05 ~ "*",
        
        condition == "Tm" & channel == "Heavy" & heavy_tun_vs_con_p < 0.001 ~ "***",
        condition == "Tm" & channel == "Heavy" & heavy_tun_vs_con_p < 0.01 ~ "**",
        condition == "Tm" & channel == "Heavy" & heavy_tun_vs_con_p < 0.05 ~ "*",
        
        condition == "Th" & channel == "Heavy" & heavy_thg_vs_con_p < 0.001 ~ "***",
        condition == "Th" & channel == "Heavy" & heavy_thg_vs_con_p < 0.01 ~ "**",
        condition == "Th" & channel == "Heavy" & heavy_thg_vs_con_p < 0.05 ~ "*",
        
        condition == "Tm" & channel == "H+L" & total_tun_vs_con_p < 0.001 ~ "***",
        condition == "Tm" & channel == "H+L" & total_tun_vs_con_p < 0.01 ~ "**",
        condition == "Tm" & channel == "H+L" & total_tun_vs_con_p < 0.05 ~ "*",
        
        condition == "Th" & channel == "H+L" & total_thg_vs_con_p < 0.001 ~ "***",
        condition == "Th" & channel == "H+L" & total_thg_vs_con_p < 0.01 ~ "**",
        condition == "Th" & channel == "H+L" & total_thg_vs_con_p < 0.05 ~ "*",
        TRUE ~ ""
      )
    )
  
  pts <- get_hspa5_replicates(df, protein_id) %>%
    filter(metric != "H/L ratio") %>%
    mutate(x_point = as.integer(metric) + (as.integer(condition) - 2) * 0.85 / 3 +
             (Replicate - 2) * 0.055)
  protein_long$rep_max <- vapply(seq_len(nrow(protein_long)), function(i) {
    max(pts$Intensity[as.integer(pts$metric) == as.integer(protein_long$channel[i]) &
                        pts$condition == protein_long$condition[i]])
  }, numeric(1))
  p <- ggplot(protein_long, aes(x = channel, y = mean, fill = condition)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.85), width = 0.75) +
    geom_errorbar(
      aes(ymin = mean - SE, ymax = mean + SE),
      position = position_dodge(width = 0.85),
      width = 0.25
    ) +
    geom_point(data = pts, aes(x = x_point, y = Intensity),
               inherit.aes = FALSE, shape = 16, color = "black", size = 1.5) +
    geom_text(
      aes(label = p_label, y = pmax(mean + SE, rep_max) + max(mean) * 0.05),
      position = position_dodge(width = 0.85),
      size = 3.5,
      vjust = 0
    ) +
    scale_y_continuous(
      limits = c(0, max(4e6, max(protein_long$rep_max, protein_long$mean + protein_long$SE) + max(protein_long$mean) * 0.12)),
      breaks = c(0, 2e6, 4e6)
    ) +
    labs(
      title = paste(gene_name),
      x = "Channel",
      y = "Intensity",
      fill = "Treatment"
    ) +
    scale_fill_manual(values = treat_colors)+
    theme_classic() +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = 8, face = NULL),
      axis.text = element_text(size = 8),
      legend.title =element_blank(),
      legend.text = element_blank(),
      legend.position = "none",
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.line = element_line(color = "black")
    )
  
  return(p)
}
p_3e_intensity <- plot_protein_expression(df3_cv, "df3_cv","P11021")
print(p_3e_intensity)

#H/L ratio
plot_HL_expression <- function(df, protein_id) {
  
  protein_df <- df %>%
    filter(grepl(protein_id, PG.ProteinAccessions))
  
  if (nrow(protein_df) == 0) {
    warning("Protein not found.")
    return(NULL)
  }
  
  gene_name <- protein_df$PG.Genes[1]
  
  protein_long <- tibble(
    condition = c("DMSO", "Tm", "Th"),
    mean = c(protein_df$con_HL_mean, protein_df$tun_HL_mean, protein_df$thg_HL_mean),
    SE = c(protein_df$con_HL_SE, protein_df$tun_HL_SE, protein_df$thg_HL_SE),
    p_label = c(
      "",  
      case_when(
        protein_df$HL_tun_vs_con_p < 0.001 ~ "***",
        protein_df$HL_tun_vs_con_p < 0.01 ~ "**",
        protein_df$HL_tun_vs_con_p < 0.05 ~ "*",
        TRUE ~ ""
      ),
      case_when(
        protein_df$HL_thg_vs_con_p < 0.001 ~ "***",
        protein_df$HL_thg_vs_con_p < 0.01 ~ "**",
        protein_df$HL_thg_vs_con_p < 0.05 ~ "*",
        TRUE ~ ""
      )
    )
  )
  protein_long$condition <- factor(protein_long$condition, levels = c("DMSO", "Tm", "Th"))
  pts <- get_hspa5_replicates(df, protein_id) %>%
    filter(metric == "H/L ratio") %>%
    mutate(x_point = as.integer(condition) + (Replicate - 2) * 0.12)
  protein_long$rep_max <- vapply(as.character(protein_long$condition), function(c) {
    max(pts$Intensity[as.character(pts$condition) == c])
  }, numeric(1))
  ggplot(protein_long, aes(x = condition, y = mean, fill = condition)) +
    geom_bar(stat = "identity", width = 0.6) +
    geom_errorbar(aes(ymin = mean - SE, ymax = mean + SE), width = 0.2) +
    geom_point(data = pts, aes(x = x_point, y = Intensity),
               inherit.aes = FALSE, shape = 16, color = "black", size = 1.5) +
    geom_text(
      aes(label = p_label, y = pmax(mean + SE, rep_max) + max(mean, na.rm = TRUE) * 0.05),
      size = 3.5, vjust = 0
    ) +
    scale_fill_manual(values = treat_colors, name = NULL) +
    scale_y_continuous(
      limits = c(0, max(protein_long$mean + protein_long$SE, na.rm = TRUE) * 1.2),
      breaks = c(0, 2, 4)
    ) +
    labs(
      title = paste0(gene_name),
      y = "H/L ratio",
      x = NULL
    ) +
    theme_classic() +
    theme(
      plot.title =element_blank(),
      axis.title = element_text(size = 8, face = NULL),
      axis.text = element_text(size = 8),
      legend.title =element_blank(),
      legend.text = element_text(size = 8),
      legend.position = "none",
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.line = element_line(color = "black")
    )
}
p_3e_hl <- plot_HL_expression(df3_cv, "P11021")
print(p_3e_hl)
p_3e <- p_3e_intensity + p_3e_hl + plot_layout(widths = c(3, 1))


#histogram distribution 
plot_log2_histogram_faceted <- function(df, treatment, binwidth = 0.5) {
  colors <- list("thg" = "#b8b8b8", "tun" = "#ea801c")
  treatment <- tolower(treatment)  
  fill_color <- colors[[treatment]]
  
  
  value_cols <- c("light", "heavy", "HL", "total") %>%
    paste0("_", treatment, "_vs_con")
  
  combined_data <- purrr::map_df(value_cols, function(colname) {
    type <- str_split(colname, "_", simplify = TRUE)[1]
    df_sub <- df %>%
      filter(!is.na(.data[[colname]])) %>%
      mutate(log2_ratio = .data[[colname]],
             Type = case_when(
               type == "light" ~ "Light",
               type == "heavy" ~ "Heavy",
               type == "HL" ~ "H/L",
               type == "total" ~ "Total"
             ))
    return(df_sub)
  })
  combined_data$Type <- factor(combined_data$Type, 
                               levels = c("Light", "Heavy", 
                                          "H/L","Total"))
  annotation_data <- combined_data %>%
    group_by(Type) %>%
    summarise(
      n_count = n(),
      median_val = median(log2_ratio, na.rm = TRUE),
      .groups = "drop"
    )
  
  ggplot(combined_data, aes(x = log2_ratio)) +
    geom_histogram(binwidth = binwidth, fill = fill_color, color = "black") +
    geom_vline(data = annotation_data, aes(xintercept = median_val),
               linetype = "dashed", color = "red", linewidth = 0.7) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey40", linewidth = 1) +
    geom_text(data = annotation_data,
              aes(x = 4.5, y = Inf,
                  label = paste0("n = ", n_count, "\nmedian = ", round(median_val, 2))),
              vjust = 1, hjust = 1, size = 2.5) +
    facet_wrap(~Type, nrow = 1, scales = "free_y") +
    scale_x_continuous(limits = c(-4.5, 4.5),breaks = c(-4, -2, 0, 2, 4)) +
    scale_y_continuous(limits = c(0, 5500)) +
    labs(
      title = NULL,
      x = "log2(Ratio)",
      y = "Protein Count"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
      axis.text = element_text(size = 9, color = "black"),
      axis.title = element_text(size = 10, color = "black"),
      panel.border = element_rect(color = "black", fill = NA),
      panel.grid = element_blank(),
      axis.line = element_blank(),
      strip.text = element_text(size = 10, color = "black"),
      strip.background = element_rect(fill = "white", color = "black")
    )
}
p_3f_th <- plot_log2_histogram_faceted(df3_cv, treatment = "Thg")
p_3f_tm <- plot_log2_histogram_faceted(df3_cv, treatment = "Tun")
p_3f <- p_3f_tm / p_3f_th
print(p_3f)

# ---- PDF export ----
dir.create("Figures", showWarnings = FALSE, recursive = TRUE)
source_dir <- "Source Data"
dir.create(source_dir, showWarnings = FALSE, recursive = TRUE)
save_panel <- function(filename, plot, width, height) {
  ggsave(file.path("Figures", filename), plot = plot, width = width,
         height = height, units = "in", device = grDevices::pdf, useDingbats = FALSE)
}
save_panel("Fig. 3b.pdf", p_3b, 8.5, 2.8)
save_panel("Fig. 3c.pdf", p_3c, 8.5, 2.8)
save_panel("Fig. 3d.pdf", p_3d, 8.5, 2.8)
save_panel("Fig. 3e.pdf", p_3e, 7, 3.5)
save_panel("Fig. 3e intensity.pdf", p_3e_intensity, 5, 3.5)
save_panel("Fig. 3e HL.pdf", p_3e_hl, 2.5, 3.5)
save_panel("Fig. 3f.pdf", p_3f, 8.5, 5.5)

# ---- Source Data (one worksheet per panel, no frozen panes) ----
conditions <- c("DMSO", "Tm", "Th")
prefixes <- c("con", "tun", "thg")
metrics <- c("Light", "Heavy", "H+L", "H/L ratio")
metric_keys <- c("light", "heavy", "total", "HL")
make_count_table <- function(plot_obj, overlap, order, labels) {
  plot_obj$data %>% transmute(Metric = as.character(Intensity), Treatment = as.character(Treatment), Protein_Count) %>%
    pivot_wider(names_from = Treatment, values_from = Protein_Count) %>%
    left_join(overlap %>% transmute(Metric = as.character(Intensity), Overlap = Protein_Count), by = "Metric") %>%
    slice(match(order, Metric)) %>% mutate(Metric = labels) %>%
    dplyr::select(Metric, all_of(conditions), Overlap)
}
b_data <- make_count_table(p_before, overlap_before, c("Light", "Heavy", "H+L (H/L)"),
                           c("Light", "Heavy", "H+L (H/L)"))
d_data <- make_count_table(p_after, overlap_after, c("Light", "Heavy", "H/L ratio", "Total"),
                           c("Light", "Heavy", "H/L ratio", "H+L"))
wide_values <- function(cols) {
  n_max <- max(lengths(cols))
  as.data.frame(lapply(cols, function(v) c(v, rep(NA_real_, n_max - length(v)))), check.names = FALSE)
}
c_cols <- list()
for (i in seq_along(metrics)) for (j in seq_along(conditions)) {
  v <- df3_cv[[paste0(prefixes[j], "_", metric_keys[i], "_CV")]]
  c_cols[[paste(metrics[i], conditions[j], sep = " | ")]] <- v[is.finite(v)]
}
c_wide <- wide_values(c_cols)
stopifnot(sum(lengths(c_cols)) == nrow(cv_long))
c_summary <- tibble(Group = names(c_cols), `n protein groups` = lengths(c_cols),
                    Mean = vapply(c_cols, mean, numeric(1)), Median = vapply(c_cols, median, numeric(1)))
e_data <- rep_3e %>% group_by(metric, condition) %>%
  mutate(n = n(), Mean = mean(Intensity), SD = sd(Intensity), SEM = SD / sqrt(n)) %>%
  ungroup() %>% pivot_wider(names_from = Replicate, values_from = Intensity, names_prefix = "Rep ") %>%
  dplyr::select(Metric = metric, Treatment = condition, `Rep 1`, `Rep 2`, `Rep 3`, n, Mean, SD, SEM)
hspa5 <- df3_cv %>% filter(grepl("P11021", PG.ProteinAccessions))
e_tests <- tidyr::expand_grid(Metric = metrics, Treatment = c("Tm", "Th")) %>%
  mutate(key = metric_keys[match(Metric, metrics)], prefix = prefixes[match(Treatment, conditions)],
         `Exact P value (unadjusted)` = purrr::map2_dbl(key, prefix, ~hspa5[[paste0(.x, "_", .y, "_vs_con_p")]][1]),
         Comparison = paste(Treatment, "vs DMSO"), `n treated` = 3L, `n control` = 3L) %>%
  dplyr::select(Metric, Comparison, `n treated`, `n control`, `Exact P value (unadjusted)`)
f_cols <- list()
for (t in c("tun", "thg")) for (i in c(1, 2, 4, 3)) {
  v <- df3_cv[[paste0(metric_keys[i], "_", t, "_vs_con")]]
  f_cols[[paste(metrics[i], ifelse(t == "tun", "Tm/DMSO", "Th/DMSO"), sep = " | ")]] <- v[!is.na(v)]
}
stopifnot(all(vapply(f_cols, function(v) all(is.finite(v)), logical(1))))
f_wide <- wide_values(f_cols)
f_summary <- tibble(Group = names(f_cols), `n protein groups` = lengths(f_cols),
                    Median = vapply(f_cols, median, numeric(1)),
                    `n within plotted x limits` = vapply(f_cols, function(v) sum(v >= -4.5 & v <= 4.5), integer(1)))
wb <- openxlsx::createWorkbook()
header_style <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E7EAF0", wrapText = TRUE, valign = "center")
add_panel <- function(sheet, note) {
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, note, startRow = 1, colNames = FALSE)
}
write_block <- function(sheet, x, row = 3L) {
  openxlsx::writeData(wb, sheet, x, startRow = row, headerStyle = header_style, keepNA = FALSE, rowNames = FALSE)
  openxlsx::setRowHeights(wb, sheet, rows = row, heights = 30)
  openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(x)), widths = 22)
}
add_panel("Fig. 3b", "Protein groups quantified in three replicates; overlap across all three conditions.")
write_block("Fig. 3b", b_data)
add_panel("Fig. 3c", "CV (%), all values including hidden outliers. Blank cells pad columns; rows across groups are not paired.")
write_block("Fig. 3c", c_summary)
write_block("Fig. 3c", c_wide, nrow(c_summary) + 6L)
add_panel("Fig. 3d", "Three replicates and CV < 20%; overlap across conditions for each metric.")
write_block("Fig. 3d", d_data)
add_panel("Fig. 3e", "HSPA5 (P11021): three biological replicates; mean and SEM; two-sided Welch t-tests vs DMSO, unadjusted. H/L is not log2-transformed.")
write_block("Fig. 3e", e_data)
openxlsx::writeData(wb, "Fig. 3e", "Exact P values", startRow = nrow(e_data) + 5L, colNames = FALSE)
write_block("Fig. 3e", e_tests, nrow(e_data) + 7L)
openxlsx::addStyle(wb, "Fig. 3e", openxlsx::createStyle(numFmt = "0.000000E+00"),
                   rows = (nrow(e_data) + 8L):(nrow(e_data) + 7L + nrow(e_tests)), cols = 5L, gridExpand = TRUE, stack = TRUE)
add_panel("Fig. 3f", "All log2 fold changes, including values outside x-axis limits (-4.5 to 4.5). Binwidth 0.5. n and medians use all nonmissing values. Rows across groups are not paired.")
write_block("Fig. 3f", f_summary)
write_block("Fig. 3f", f_wide, nrow(f_summary) + 6L)
openxlsx::saveWorkbook(wb, file.path(source_dir, "Figure 3 Source Data.xlsx"), overwrite = TRUE)
print(b_data); print(c_summary, n = Inf); print(d_data); print(e_tests, n = Inf); print(f_summary, n = Inf)
message("Outputs saved under: ", normalizePath(getwd()))
