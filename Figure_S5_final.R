# Supplementary Figure S5 (A-C): Quality control and validation of the ISDia dataset.
# Original analyses: All code for suppplementary.R (old S3A/B) and
# 0728 external data comparison.R (eight-comparison benchmark only).
# Produces panel PDFs, combined PDF, and one Source Data workbook.

library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)
library(tibble)
library(patchwork)
library(readxl)
library(openxlsx)
library(AnnotationDbi)
library(org.Hs.eg.db)

# -------------------- Input and output settings --------------------
pooled_file <- "df3_cv.csv"
# Set to the directory containing the seven original external workbooks.
# Use "." if the files are in the current R project directory.
external_dir <- "."
output_dir <- "Figure S5 outputs"

external_files <- c(
  MO = "A multi-omics analysis reveals the unfolded protein response regulon and stress-induced resistance to folate-based_Supplementary Data 3.xlsx",
  SP = "Spatially resolved mapping of proteome turnover dynamics with subcellular precision.xlsx",
  SM = "The small molecule ISRIB reverses the effects of eIF2\u03b1 phosphorylation on translation and stress granule assembly.xlsx",
  NS = "eIF2B-capturing viral protein NSs suppresses the integrated stress response_fig_4d.xlsx",
  TP = "Functional Translatome Proteomics Reveal Converging and Dose-Dependent Regulation by mTORC1 and eIF2a_fig3C.xlsx",
  STh = "Simultaneous proteome localization and turnover analysis reveals spatiotemporal features of protein homeostasis_SD3.xlsx",
  STm = "Simultaneous proteome localization and turnover analysis reveals spatiotemporal features of protein homeostasis_SD5.xlsx"
)
external_sheets <- c(MO = 1L, SP = 1L, SM = 1L, NS = 1L, TP = 2L, STh = 1L, STm = 1L)
external_paths <- setNames(file.path(external_dir, external_files), names(external_files))
# Edit individual external_files entries if file names differ from the original.

if (file.exists(pooled_file)) {
  df3_cv <- read.csv(pooled_file, check.names = FALSE, stringsAsFactors = FALSE)
} else if (!exists("df3_cv", inherits = TRUE)) {
  stop("Missing df3_cv.csv. Set pooled_file or load the original df3_cv object.")
} else {
  message("Using df3_cv from the current R environment.")
}
missing_external <- external_paths[!file.exists(external_paths)]
if (length(missing_external)) {
  stop("Missing external workbooks:\n", paste(missing_external, collapse = "\n"),
       "\nSet external_dir and/or edit external_files at the top of this script.")
}

metric_order <- c("light", "heavy", "HL", "total")
metric_labels <- c(light = "Light", heavy = "Heavy", HL = "H/L ratio", total = "H+L")
metric_suffix <- c(light = "Channel1", heavy = "Channel2", HL = "HL", total = "total")
sample_prefix <- as.vector(outer(c("con", "tun", "thg"), 1:3, paste0))
rep_cols <- as.vector(outer(sample_prefix, unname(metric_suffix), paste, sep = "_"))
fc_cols <- as.vector(outer(metric_order, c("tun_vs_con", "thg_vs_con"), paste, sep = "_"))
required_cols <- c("PG.ProteinAccessions", "PG.Genes", rep_cols, fc_cols,
                   paste0(fc_cols, "_p"), "con_HL_mean", "tun_HL_mean", "thg_HL_mean")
missing_cols <- setdiff(required_cols, names(df3_cv))
if (length(missing_cols)) stop("Missing df3_cv columns: ", paste(missing_cols, collapse = ", "))
if (!all(vapply(df3_cv[setdiff(required_cols, c("PG.ProteinAccessions", "PG.Genes"))], is.numeric, logical(1)))) {
  stop("The required intensity, effect and P-value columns must be numeric.")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- S5A: WT PCA --------------------
# Preserve the original untransformed intensity PCA: protein-wise mean
# imputation of missing values, exclusion of nonfinite and constant protein
# columns, followed by centering and unit-variance scaling.
make_pca <- function(df, metric) {
  suffix <- unname(metric_suffix[metric])
  regex <- paste0("^(con|tun|thg)[123]_", suffix, "$")
  mat_df <- df %>%
    pivot_longer(cols = matches(regex), names_to = "sample", values_to = "value") %>%
    dplyr::select(sample, PG.ProteinAccessions, value) %>%
    pivot_wider(names_from = PG.ProteinAccessions, values_from = value,
                values_fn = mean, values_fill = NA)
  meta <- mat_df %>% dplyr::select(sample)
  X <- mat_df %>% dplyr::select(-sample) %>% as.matrix()
  if (nrow(X) != 9L) stop("S5A requires nine sample columns per metric: ", metric)
  for (j in seq_len(ncol(X))) {
    if (anyNA(X[, j])) X[is.na(X[, j]), j] <- mean(X[, j], na.rm = TRUE)
  }
  keep_finite <- apply(X, 2, function(v) all(is.finite(v)))
  X <- X[, keep_finite, drop = FALSE]
  vars <- apply(X, 2, var)
  X <- X[, vars > 0, drop = FALSE]
  if (ncol(X) < 2L) stop("Too few usable proteins for PCA: ", metric)
  pca <- prcomp(X, center = TRUE, scale. = TRUE)
  var_exp <- (pca$sdev^2) / sum(pca$sdev^2)
  scores <- as.data.frame(pca$x[, 1:2, drop = FALSE]) %>%
    bind_cols(meta) %>%
    mutate(condition = recode(str_extract(sample, "^(con|tun|thg)"),
                              con = "DMSO", tun = "Tm", thg = "Th"),
           condition = factor(condition, levels = c("DMSO", "Tm", "Th")),
           Replicate = as.integer(str_extract(sample, "[123]")),
           Metric = unname(metric_labels[metric]))
  p <- ggplot(scores, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3.5) +
    theme_classic(base_size = 12) +
    scale_color_manual(values = c(DMSO = "#1F81BD", Tm = "#EB8124", Th = "#B9B9B9")) +
    theme(aspect.ratio = 1, plot.title = element_text(face = "bold", hjust = 0.5)) +
    labs(title = unname(metric_labels[metric]), color = "Condition",
         x = paste0("PC1 (", round(100 * var_exp[1], 1), "%)"),
         y = paste0("PC2 (", round(100 * var_exp[2], 1), "%)"))
  list(plot = p, scores = scores,
       variance = tibble(Metric = unname(metric_labels[metric]),
                         PC1_percent = 100 * var_exp[1], PC2_percent = 100 * var_exp[2],
                         n_proteins = ncol(X), n_samples = nrow(X)))
}
pca_results <- setNames(lapply(metric_order, function(m) make_pca(df3_cv, m)), metric_order)
p_S5A <- wrap_plots(lapply(pca_results, `[[`, "plot"), nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")
pca_scores <- bind_rows(lapply(pca_results, `[[`, "scores"))
pca_variance <- bind_rows(lapply(pca_results, `[[`, "variance"))

# -------------------- S5B: Benchmark against external datasets --------------------
ISDia <- df3_cv
MO <- readxl::read_excel(external_paths[["MO"]], sheet = external_sheets[["MO"]])
SP <- readxl::read_excel(external_paths[["SP"]], sheet = external_sheets[["SP"]])
SM <- readxl::read_excel(external_paths[["SM"]], sheet = external_sheets[["SM"]])
NS <- readxl::read_excel(external_paths[["NS"]], sheet = external_sheets[["NS"]])
TP <- readxl::read_excel(external_paths[["TP"]], sheet = external_sheets[["TP"]])
STh <- readxl::read_excel(external_paths[["STh"]], sheet = external_sheets[["STh"]])
STm <- readxl::read_excel(external_paths[["STm"]], sheet = external_sheets[["STm"]])
top_bottom_fraction <- 0.05
mrf_pseudocount <- 0
# Original matching: each comparison is collapsed to one row per ISDia
# protein group with median effects and minimum available input P values.
# No P-value threshold is used for Spearman or tail assignment.
# The upper/lower 5% labels use inclusive quantile cutoffs, so ties can
# yield more than 5% of the matched protein groups.

# =========================================
# Helper functions
# =========================================
safe_num <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x <- stringr::str_replace_all(x, ",", "")
  x[x == "" | x == "NA" | x == "NaN" | x == "Inf" | x == "-Inf"] <- NA_character_
  suppressWarnings(as.numeric(x))
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  median(x, na.rm = TRUE)
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  min(x, na.rm = TRUE)
}

first_non_na <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  as.character(x[1])
}

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x) & x != ""]))
  if (length(x) == 0) return(NA_character_)
  paste(x, collapse = ";")
}

safe_log2_ratio <- function(numerator, denominator, eps = 0) {
  numerator <- safe_num(numerator) + eps
  denominator <- safe_num(denominator) + eps
  out <- rep(NA_real_, length(numerator))
  ok <- is.finite(numerator) & is.finite(denominator) & numerator > 0 & denominator > 0
  out[ok] <- log2(numerator[ok] / denominator[ok])
  out
}

safe_mrf_from_HL <- function(HL) {
  HL <- safe_num(HL)
  out <- rep(NA_real_, length(HL))
  ok <- !is.na(HL) & is.finite(HL) & HL >= 0
  out[ok] <- HL[ok] / (1 + HL[ok])
  out
}

clean_uniprot <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  pipe_match <- str_match(x, "^(?:sp|tr)\\|([^|]+)\\|")
  x <- ifelse(!is.na(pipe_match[, 2]), pipe_match[, 2], x)
  x <- str_replace(x, "-\\d+$", "")
  x <- str_trim(x)
  x[x == "" | is.na(x)] <- NA_character_
  x
}

clean_gene <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x <- str_to_upper(x)
  x[x == "" | is.na(x)] <- NA_character_
  x
}

clean_first_gene <- function(x) {
  x <- as.character(x)
  out <- map_chr(x, function(z) {
    if (is.na(z) || z == "") return(NA_character_)
    parts <- unlist(str_split(z, "[;,\\s]+"))
    parts <- parts[parts != ""]
    if (length(parts) == 0) return(NA_character_)
    parts[1]
  })
  clean_gene(out)
}

assign_extreme_direction <- function(x, frac = 0.05) {
  x <- safe_num(x)
  out <- rep("middle", length(x))
  ok <- is.finite(x)
  if (sum(ok) < 10) {
    out[!ok] <- NA_character_
    return(out)
  }
  low_cut <- quantile(x[ok], probs = frac, na.rm = TRUE, names = FALSE)
  high_cut <- quantile(x[ok], probs = 1 - frac, na.rm = TRUE, names = FALSE)
  out[ok & x <= low_cut] <- "down"
  out[ok & x >= high_cut] <- "up"
  out[!ok] <- NA_character_
  out
}

# =========================================
# Step 1: Prepare ISDia
# =========================================
isdia_base <- ISDia %>%
  dplyr::mutate(
    protein_group_id = dplyr::row_number(),
    isdia_accession_group = .data[["PG.ProteinAccessions"]],
    isdia_gene_raw = .data[["PG.Genes"]],
    isdia_gene_for_gsea = clean_first_gene(.data[["PG.Genes"]]),
    MRF_con = safe_mrf_from_HL(.data[["con_HL_mean"]]),
    MRF_thg = safe_mrf_from_HL(.data[["thg_HL_mean"]]),
    MRF_tun = safe_mrf_from_HL(.data[["tun_HL_mean"]]),
    MRF_log2ratio_thg_vs_con = safe_log2_ratio(MRF_thg, MRF_con, eps = mrf_pseudocount),
    MRF_log2ratio_tun_vs_con = safe_log2_ratio(MRF_tun, MRF_con, eps = mrf_pseudocount)
  )

isdia_acc <- isdia_base %>%
  dplyr::select(protein_group_id, isdia_accession_group, isdia_gene_raw, isdia_gene_for_gsea, dplyr::everything()) %>%
  tidyr::separate_rows(isdia_accession_group, sep = "[;,\\s]+") %>%
  dplyr::mutate(accession_clean = clean_uniprot(.data[["isdia_accession_group"]])) %>%
  dplyr::filter(!is.na(.data[["accession_clean"]]))

isdia_gene_long <- isdia_base %>%
  dplyr::select(protein_group_id, isdia_gene_raw, isdia_gene_for_gsea, dplyr::everything()) %>%
  tidyr::separate_rows(isdia_gene_raw, sep = "[;,\\s]+") %>%
  dplyr::mutate(gene_clean = clean_gene(.data[["isdia_gene_raw"]])) %>%
  dplyr::filter(!is.na(.data[["gene_clean"]]))

# =========================================
# Step 2: Comparison metadata
# =========================================
comparison_info <- tibble::tribble(
  ~study, ~comparison, ~external_id_column, ~external_effect_column, ~external_effect_meaning, ~external_p_column, ~isdia_effect_column, ~isdia_metric, ~match_type,
  
  "Reich et al.", "Reich_Thg_6h", "UniProtKB", "RDE.thaps.6h.log2FoldChange",
  "Thapsigargin 6h RDE log2FC; ribosome-profiling-derived effect",
  "RDE.thaps.6h.pvalue", "heavy_thg_vs_con", "ISDia heavy-channel Thg vs control log2FC", "UniProt accession",
  
  "Reich et al.", "Reich_Tun_6h", "UniProtKB", "RDE.tunica.6h.log2FoldChange",
  "Tunicamycin 6h RDE log2FC; ribosome-profiling-derived effect",
  "RDE.tunica.6h.pvalue", "heavy_tun_vs_con", "ISDia heavy-channel Tun vs control log2FC", "UniProt accession",
  
  "Yuan et al.", "Yuan_proxSILAC_Thg", "Uniprot ID", "log2(Stress_ave / Control_ave)",
  "Thapsigargin-induced MRF log2 ratio; Stress_ave and Control_ave are MRF values",
  "none", "MRF_log2ratio_thg_vs_con", "ISDia-derived MRF log2 ratio, Thg vs control", "UniProt accession",
  
  "Sidrauski et al.", "Sidrauski_Tm_RiboSeq", "Gene", "Ribo-seq(Tm/UT)",
  "Tunicamycin vs untreated Ribo-seq log2FC",
  "P value", "heavy_tun_vs_con", "ISDia heavy-channel Tun vs control log2FC", "Gene name",
  
  "Kashiwagi et al.", "Kashiwagi_RiboOccupancy", "Transcript ID", "log2(ribosome occupancy change)",
  "Ribosome occupancy change log2FC",
  "FDR", "heavy_thg_vs_con", "ISDia heavy-channel Thg vs control log2FC", "ENST to UniProt accession",
  
  "Klann et al.", "Klann_mePROD_Thg", "Accession", "Ratio Thaps/DMSO",
  "Thapsigargin vs DMSO nascent translation/protein production log2FC",
  "Adjusted P Tg", "heavy_thg_vs_con", "ISDia heavy-channel Thg vs control log2FC", "UniProt accession",
  
  "Currie et al.", "Currie_SPLAT_Thg", "Uniprot", "log2(Ratio.k)",
  "Thapsigargin vs untreated turnover-rate ratio; raw Ratio.k transformed to log2",
  "BH.Adjusted.p", "HL_thg_vs_con", "ISDia H/L Thg vs control log2FC", "UniProt accession",
  
  "Currie et al.", "Currie_SPLAT_Tun", "Uniprot", "log2(Ratio.k)",
  "Tunicamycin vs untreated turnover-rate ratio; raw Ratio.k transformed to log2",
  "BH.Adjusted.p", "HL_tun_vs_con", "ISDia H/L Tun vs control log2FC", "UniProt accession"
)

# =========================================
# Step 3: Matching functions
# =========================================
collapse_merged_matches <- function(df) {
  df %>%
    dplyr::group_by(.data[["comparison"]], .data[["protein_group_id"]]) %>%
    dplyr::summarise(
      study = first_non_na(.data[["study"]]),
      external_id_column = first_non_na(.data[["external_id_column"]]),
      external_effect_column = first_non_na(.data[["external_effect_column"]]),
      external_effect_meaning = first_non_na(.data[["external_effect_meaning"]]),
      external_p_column = first_non_na(.data[["external_p_column"]]),
      isdia_effect_column = first_non_na(.data[["isdia_effect_column"]]),
      isdia_metric = first_non_na(.data[["isdia_metric"]]),
      match_type = first_non_na(.data[["match_type"]]),
      external_id = collapse_unique(.data[["external_id"]]),
      external_gene = collapse_unique(.data[["external_gene"]]),
      external_effect = safe_median(.data[["external_effect"]]),
      external_p = safe_min(.data[["external_p"]]),
      isdia_accession_group = first_non_na(.data[["PG.ProteinAccessions"]]),
      isdia_gene = first_non_na(.data[["PG.Genes"]]),
      isdia_gene_for_gsea = first_non_na(.data[["isdia_gene_for_gsea"]]),
      isdia_effect = safe_median(.data[["isdia_effect"]]),
      isdia_p = safe_min(.data[["isdia_p"]]),
      .groups = "drop"
    ) %>%
    dplyr::filter(is.finite(.data[["external_effect"]]), is.finite(.data[["isdia_effect"]]))
}

match_by_accession <- function(ext_std, comparison_name, isdia_effect_col, isdia_p_col = NULL) {
  meta <- comparison_info %>% dplyr::filter(.data[["comparison"]] == comparison_name)
  if (nrow(meta) != 1) stop("comparison_name not found in comparison_info")
  
  isdia_use <- isdia_acc %>%
    dplyr::mutate(
      isdia_effect = safe_num(.data[[isdia_effect_col]]),
      isdia_p = if (!is.null(isdia_p_col)) safe_num(.data[[isdia_p_col]]) else NA_real_
    )
  
  ext_use <- ext_std %>%
    tidyr::separate_rows(external_id, sep = "[;,\\s]+") %>%
    dplyr::mutate(accession_clean = clean_uniprot(.data[["external_id"]])) %>%
    dplyr::filter(!is.na(.data[["accession_clean"]]))
  
  ext_use %>%
    dplyr::inner_join(isdia_use, by = "accession_clean") %>%
    dplyr::mutate(
      study = meta$study, external_id_column = meta$external_id_column,
      external_effect_column = meta$external_effect_column, external_effect_meaning = meta$external_effect_meaning,
      external_p_column = meta$external_p_column, isdia_effect_column = meta$isdia_effect_column,
      isdia_metric = meta$isdia_metric, match_type = meta$match_type
    ) %>%
    collapse_merged_matches()
}

match_by_gene <- function(ext_std, comparison_name, isdia_effect_col, isdia_p_col = NULL) {
  meta <- comparison_info %>% dplyr::filter(.data[["comparison"]] == comparison_name)
  if (nrow(meta) != 1) stop("comparison_name not found in comparison_info")
  
  isdia_use <- isdia_gene_long %>%
    dplyr::mutate(
      isdia_effect = safe_num(.data[[isdia_effect_col]]),
      isdia_p = if (!is.null(isdia_p_col)) safe_num(.data[[isdia_p_col]]) else NA_real_
    )
  
  ext_use <- ext_std %>%
    dplyr::mutate(gene_clean = clean_gene(.data[["external_gene"]])) %>%
    dplyr::filter(!is.na(.data[["gene_clean"]]))
  
  ext_use %>%
    dplyr::inner_join(isdia_use, by = "gene_clean") %>%
    dplyr::mutate(
      study = meta$study, external_id_column = meta$external_id_column,
      external_effect_column = meta$external_effect_column, external_effect_meaning = meta$external_effect_meaning,
      external_p_column = meta$external_p_column, isdia_effect_column = meta$isdia_effect_column,
      isdia_metric = meta$isdia_metric, match_type = meta$match_type
    ) %>%
    collapse_merged_matches()
}

# =========================================
# Step 4: Standardize external datasets
# =========================================
ext_reich_thg <- MO %>%
  dplyr::transmute(
    comparison = "Reich_Thg_6h", external_id = .data[["UniProtKB"]], external_gene = .data[["gene_name"]],
    external_effect = safe_num(.data[["RDE.thaps.6h.log2FoldChange"]]), external_p = safe_num(.data[["RDE.thaps.6h.pvalue"]])
  )

ext_reich_tun <- MO %>%
  dplyr::transmute(
    comparison = "Reich_Tun_6h", external_id = .data[["UniProtKB"]], external_gene = .data[["gene_name"]],
    external_effect = safe_num(.data[["RDE.tunica.6h.log2FoldChange"]]), external_p = safe_num(.data[["RDE.tunica.6h.pvalue"]])
  )

ext_yuan_thg <- SP %>%
  dplyr::transmute(
    comparison = "Yuan_proxSILAC_Thg", external_id = .data[["Uniprot ID"]], external_gene = .data[["Gene name"]],
    external_effect = safe_log2_ratio(.data[["Stress_ave"]], .data[["Control_ave"]], eps = mrf_pseudocount),
    external_p = NA_real_
  )

ext_sidrauski_tm <- SM %>%
  dplyr::transmute(
    comparison = "Sidrauski_Tm_RiboSeq", external_id = .data[["Gene"]], external_gene = .data[["Gene"]],
    external_effect = safe_num(.data[["Ribo-seq(Tm/UT)"]]), external_p = safe_num(.data[["P value"]])
  )

ext_klann_thg <- TP %>%
  dplyr::transmute(
    comparison = "Klann_mePROD_Thg", external_id = .data[["Accession"]], external_gene = .data[["Gene Symbol"]],
    external_effect = safe_num(.data[["Ratio Thaps/DMSO"]]), external_p = safe_num(.data[["Adjusted P Tg"]])
  )

clean_splat_for_benchmark <- function(df, comparison_name) {
  df %>%
    dplyr::mutate(SPLAT_row_id = dplyr::row_number()) %>%
    dplyr::transmute(
      comparison = comparison_name, external_id = .data[["Uniprot"]], external_gene = .data[["Gene.Names"]],
      external_protein_name = .data[["Protein.Names"]], external_location = .data[["Untreated.Location"]],
      Ratio_k_raw = safe_num(.data[["Ratio.k"]]),
      external_effect = dplyr::if_else(!is.na(Ratio_k_raw) & is.finite(Ratio_k_raw) & Ratio_k_raw > 0, log2(Ratio_k_raw), NA_real_),
      external_p = safe_num(.data[["BH.Adjusted.p"]])
    ) %>%
    tidyr::separate_rows(external_id, sep = ";") %>%
    dplyr::mutate(external_id = stringr::str_trim(.data[["external_id"]]), external_id = clean_uniprot(.data[["external_id"]])) %>%
    dplyr::filter(!is.na(.data[["external_id"]]), .data[["external_id"]] != "", is.finite(.data[["external_effect"]]))
}

ext_currie_thg <- clean_splat_for_benchmark(STh, "Currie_SPLAT_Thg")
ext_currie_tun <- clean_splat_for_benchmark(STm, "Currie_SPLAT_Tun")

# Step 5: Kashiwagi ENST -> UniProt mapping
ns_enst <- NS %>%
  dplyr::mutate(transcript_no_version = str_replace(.data[["Transcript ID"]], "\\.\\d+$", ""))

enst_keys <- unique(ns_enst$transcript_no_version)
enst_keys <- enst_keys[!is.na(enst_keys) & enst_keys != ""]

enst_map <- AnnotationDbi::select(
  org.Hs.eg.db, keys = enst_keys, keytype = "ENSEMBLTRANS", columns = c("UNIPROT", "SYMBOL")
) %>%
  dplyr::rename(transcript_no_version = ENSEMBLTRANS, mapped_uniprot = UNIPROT, mapped_gene = SYMBOL) %>%
  dplyr::filter(!is.na(.data[["mapped_uniprot"]]))

ext_kashiwagi <- ns_enst %>%
  dplyr::left_join(enst_map, by = "transcript_no_version") %>%
  dplyr::transmute(
    comparison = "Kashiwagi_RiboOccupancy", external_id = .data[["mapped_uniprot"]], external_gene = .data[["mapped_gene"]],
    external_effect = safe_num(.data[["log2(ribosome occupancy change)"]]), external_p = safe_num(.data[["FDR"]])
  ) %>%
  dplyr::filter(!is.na(.data[["external_id"]]))

# =========================================
# Step 6: Match all external datasets to ISDia
# =========================================
merged_reich_thg  <- match_by_accession(ext_reich_thg, "Reich_Thg_6h", "heavy_thg_vs_con", "heavy_thg_vs_con_p")
merged_reich_tun  <- match_by_accession(ext_reich_tun, "Reich_Tun_6h", "heavy_tun_vs_con", "heavy_tun_vs_con_p")
merged_yuan_thg   <- match_by_accession(ext_yuan_thg, "Yuan_proxSILAC_Thg", "MRF_log2ratio_thg_vs_con", "HL_thg_vs_con_p")
merged_sidrauski_tm <- match_by_gene(ext_sidrauski_tm, "Sidrauski_Tm_RiboSeq", "heavy_tun_vs_con", "heavy_tun_vs_con_p")
merged_kashiwagi  <- match_by_accession(ext_kashiwagi, "Kashiwagi_RiboOccupancy", "heavy_thg_vs_con", "heavy_thg_vs_con_p")
merged_klann_thg  <- match_by_accession(ext_klann_thg, "Klann_mePROD_Thg", "heavy_thg_vs_con", "heavy_thg_vs_con_p")
merged_currie_thg <- match_by_accession(ext_currie_thg, "Currie_SPLAT_Thg", "HL_thg_vs_con", "HL_thg_vs_con_p")
merged_currie_tun <- match_by_accession(ext_currie_tun, "Currie_SPLAT_Tun", "HL_tun_vs_con", "HL_tun_vs_con_p")

merged_all <- dplyr::bind_rows(
  merged_reich_thg, merged_reich_tun, merged_yuan_thg, merged_sidrauski_tm,
  merged_kashiwagi, merged_klann_thg, merged_currie_thg, merged_currie_tun
)

# =========================================
# Step 7: Overlap summary
# =========================================
overlap_summary <- merged_all %>%
  dplyr::group_by(.data[["comparison"]]) %>%
  dplyr::summarise(overlap_n = dplyr::n_distinct(.data[["protein_group_id"]]), .groups = "drop")

# =========================================
# Step 8: Spearman rank correlation (two-sided, unadjusted P values)
# =========================================
calc_spearman <- function(df) {
  df2 <- df %>% dplyr::filter(is.finite(.data[["external_effect"]]), is.finite(.data[["isdia_effect"]]))
  if (nrow(df2) < 3) return(tibble::tibble(spearman_rho = NA_real_, spearman_p = NA_real_))
  ct <- suppressWarnings(cor.test(df2$external_effect, df2$isdia_effect, method = "spearman", alternative = "two.sided", exact = FALSE))
  tibble::tibble(spearman_rho = unname(ct$estimate), spearman_p = ct$p.value)
}

spearman_summary <- merged_all %>%
  dplyr::group_by(.data[["comparison"]]) %>%
  tidyr::nest() %>%
  dplyr::mutate(stats = purrr::map(.data[["data"]], calc_spearman)) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(stats)

# =========================================
# Step 9: Directional concordance (eight comparisons across six studies)
# =========================================
direction_labeled <- merged_all %>%
  dplyr::group_by(.data[["comparison"]]) %>%
  dplyr::mutate(
    external_direction_5pct = assign_extreme_direction(.data[["external_effect"]], frac = top_bottom_fraction),
    isdia_direction_5pct = assign_extreme_direction(.data[["isdia_effect"]], frac = top_bottom_fraction)
  ) %>%
  dplyr::ungroup()

calc_direction_summary <- function(df) {
  df2 <- df %>%
    dplyr::filter(.data[["external_direction_5pct"]] %in% c("up", "down"), .data[["isdia_direction_5pct"]] %in% c("up", "down"))
  shared_extreme_n <- nrow(df2)
  if (shared_extreme_n == 0) {
    return(tibble::tibble(shared_extreme_n = 0L, same_direction_n = 0L, same_direction_percent = NA_real_))
  }
  same_direction_n <- sum(
    (df2$external_direction_5pct == "up" & df2$isdia_direction_5pct == "up") |
      (df2$external_direction_5pct == "down" & df2$isdia_direction_5pct == "down")
  )
  tibble::tibble(shared_extreme_n = shared_extreme_n, same_direction_n = same_direction_n, same_direction_percent = 100 * same_direction_n / shared_extreme_n)
}

direction_summary <- direction_labeled %>%
  dplyr::group_by(.data[["comparison"]]) %>%
  tidyr::nest() %>%
  dplyr::mutate(stats = purrr::map(.data[["data"]], calc_direction_summary)) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(stats)

# =========================================
# Step 10: Final summary table + plot data
# =========================================
benchmark_summary <- comparison_info %>%
  dplyr::left_join(overlap_summary, by = "comparison") %>%
  dplyr::left_join(spearman_summary, by = "comparison") %>%
  dplyr::left_join(direction_summary, by = "comparison") %>%
  dplyr::arrange(.data[["study"]], .data[["comparison"]])

plot_label_df <- benchmark_summary %>%
  dplyr::mutate(comparison_label = factor(.data[["comparison"]], levels = rev(unique(.data[["comparison"]]))))

# =========================================
# Step 11: p_overlap / p_spearman / p_direction (Study-level summary plots)
# =========================================
p_overlap <- plot_label_df %>%
  ggplot(aes(x = .data[["overlap_n"]], y = .data[["comparison_label"]])) +
  geom_col(width = 0.7, fill = "#B8A1D9") +
  geom_text(aes(label = .data[["overlap_n"]]), hjust = -0.1, size = 3.5) +
  labs(x = "Overlap proteins", y = NULL, title = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(size = 10), axis.title = element_text(size = 11)) +
  coord_cartesian(xlim = c(0, max(plot_label_df$overlap_n, na.rm = TRUE) * 1.15))

p_spearman_df <- plot_label_df %>%
  dplyr::mutate(
    p_label = dplyr::case_when(is.na(spearman_p) ~ "p=NA", spearman_p < 0.001 ~ "p<0.001", TRUE ~ paste0("p=", signif(spearman_p, 2))),
    label = paste0("rho=", round(spearman_rho, 2), ", ", p_label),
    label_hjust = -0.05
  )

p_spearman <- p_spearman_df %>%
  ggplot(aes(x = spearman_rho, y = comparison_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 3, color = "#8E77B8") +
  geom_text(aes(label = label, hjust = label_hjust), size = 3.2) +
  scale_x_continuous(limits = c(-0.2, 1), breaks = seq(0, 1, 0.5)) +
  labs(x = "Spearman rho", y = NULL, title = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(size = 10), axis.title = element_text(size = 11))

p_direction <- plot_label_df %>%
  ggplot(aes(x = .data[["same_direction_percent"]], y = .data[["comparison_label"]])) +
  geom_col(width = 0.7, fill = "#9F86C0") +
  geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.4) +
  geom_text(
    aes(label = paste0(round(.data[["same_direction_percent"]], 1), "%", " (n=", .data[["shared_extreme_n"]], ")")),
    hjust = -0.05, size = 3.3
  ) +
  labs(x = "Same-direction percentage", y = NULL, title = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(size = 10), axis.title = element_text(size = 11)) +
  scale_y_discrete(drop = FALSE) +
  coord_cartesian(xlim = c(0, 110))

# Remove duplicated y-axis labels while preserving the same row order.
p_spearman_noaxis <- p_spearman + theme(axis.text.y = element_blank(),
  axis.ticks.y = element_blank(), axis.title.y = element_blank())
p_direction_noaxis <- p_direction + theme(axis.text.y = element_blank(),
  axis.ticks.y = element_blank(), axis.title.y = element_blank())
p_S5B <- (p_overlap | p_spearman_noaxis | p_direction_noaxis) +
  plot_layout(widths = c(1.2, 1, 2))

# -------------------- S5C: Tm versus Th fold-change correlation --------------------
# Use the original ordinary least-squares regression on all finite paired
# protein-group effects. The slope test is two-sided and unadjusted.
# coord_cartesian limits the display without dropping observations from the fit.
make_treatment_correlation <- function(df, metric) {
  tun_col <- paste0(metric, "_tun_vs_con")
  thg_col <- paste0(metric, "_thg_vs_con")
  df_plot <- df %>%
    mutate(protein_group_id = row_number()) %>%
    transmute(protein_group_id, PG.ProteinAccessions, PG.Genes,
              Tun = .data[[tun_col]], Thg = .data[[thg_col]]) %>%
    filter(is.finite(Tun), is.finite(Thg))
  if (nrow(df_plot) < 3L) stop("Too few paired effects for regression: ", metric)
  lm_fit <- lm(Thg ~ Tun, data = df_plot)
  lm_summary <- summary(lm_fit)
  r_squared <- lm_summary$r.squared
  p_value <- lm_summary$coefficients[2, 4]
  n_prot <- nrow(df_plot)
  p_label <- if (p_value < 2.2e-16) "P < 2.2e-16" else paste0("P = ", signif(p_value, 3))
  annotation_text <- paste0("R\u00b2 = ", round(r_squared, 3), "\n", p_label, "\nn = ", n_prot)
  p <- ggplot(df_plot, aes(x = Tun, y = Thg)) +
    geom_point(alpha = 0.6, size = 1, color = "#00718b") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "grey60",
                linetype = "dashed", linewidth = 1) +
    annotate("text", x = -Inf, y = Inf, label = annotation_text,
             hjust = -0.05, vjust = 1.2, size = 3, color = "black") +
    scale_x_continuous(breaks = seq(-4, 4, 2)) +
    scale_y_continuous(breaks = seq(-4, 4, 2)) +
    coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
    labs(title = unname(metric_labels[metric]),
         x = expression("Tm/DMSO log"[2]*"(FC)"), y = expression("Th/DMSO log"[2]*"(FC)")) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          axis.line = element_line(color = "black"),
          axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black"),
          axis.text.x = element_text(angle = 0, hjust = 0.5),
          plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
  list(plot = p, data = mutate(df_plot, Metric = unname(metric_labels[metric])),
       stats = tibble(Metric = unname(metric_labels[metric]), n = n_prot,
                      R_squared = r_squared, Pearson_r = cor(df_plot$Tun, df_plot$Thg),
                      Intercept = unname(coef(lm_fit)[1]), Slope = unname(coef(lm_fit)[2]),
                      P_value = p_value,
                      log10_P_value = (log(2) + pt(abs(lm_summary$coefficients[2, 3]),
                                                   df = df.residual(lm_fit), lower.tail = FALSE, log.p = TRUE)) / log(10),
                      n_outside_axis_limits = sum(abs(df_plot$Tun) > 4 | abs(df_plot$Thg) > 4)))
}
cor_results <- setNames(lapply(metric_order, function(m) make_treatment_correlation(df3_cv, m)), metric_order)
p_S5C <- wrap_plots(lapply(cor_results, `[[`, "plot"), nrow = 1)
cor_data <- bind_rows(lapply(cor_results, `[[`, "data"))
cor_stats <- bind_rows(lapply(cor_results, `[[`, "stats"))

# -------------------- PDF exports --------------------
p_S5 <- wrap_plots(wrap_elements(full = p_S5A),
                   wrap_elements(full = p_S5B),
                   wrap_elements(full = p_S5C),
                   ncol = 1, heights = c(1, 1.2, 1.05)) +
  plot_annotation(tag_levels = "A")
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
save_panel <- function(plot, name, width, height) {
  ggsave(file.path(output_dir, name), plot = plot, width = width, height = height,
         units = "in", device = pdf_device, bg = "white")
}
save_panel(p_S5A, "Figure S5A.pdf", 12, 3.4)
save_panel(p_S5B, "Figure S5B.pdf", 13, 3.2)
save_panel(p_S5C, "Figure S5C.pdf", 12, 3.5)
save_panel(p_S5, "Figure S5.pdf", 13, 10.1)

# -------------------- Source Data workbook --------------------
# One sheet per panel, description on row 1, blank row 2, headers on row 3.
# Additional tables are written below the primary table on the same sheet.
# No frozen panes; raw paired observations and overlapping points are retained.
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#E8E4EF",
                            border = "Bottom", wrapText = TRUE, valign = "center")
write_block <- function(sheet, description, data, start = 1L) {
  data <- as.data.frame(data)
  if (any(vapply(data, is.list, logical(1)))) stop("Unexpected list columns in ", sheet)
  writeData(wb, sheet, description, startRow = start, colNames = FALSE)
  writeData(wb, sheet, data, startRow = start + 2L, headerStyle = header_style, keepNA = FALSE)
  setRowHeights(wb, sheet, rows = start + 2L, heights = 32)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = 20)
  invisible(start + nrow(data) + 5L)
}

# A: the nine plotted sample coordinates per metric in a wide table.
source_A <- pca_scores %>%
  dplyr::select(condition, Replicate, Metric, PC1, PC2) %>%
  mutate(Metric = factor(Metric, levels = unname(metric_labels))) %>%
  pivot_wider(names_from = Metric, values_from = c(PC1, PC2),
              names_glue = "{Metric} {.value}", names_vary = "slowest") %>%
  arrange(condition, Replicate) %>%
  dplyr::rename(Condition = condition)
addWorksheet(wb, "Fig. S5a")
next_A <- write_block("Fig. S5a", "PCA scores for each WT biological replicate and metric; the following table gives explained variance and protein counts.", source_A)
write_block("Fig. S5a", "Explained variance (percent) and numbers of samples and protein columns included in each PCA.", pca_variance, next_A)

# B: summary values used in the three plots, then all paired effect values
# used in Spearman correlation and the exact extreme-tail assignments.
source_B <- benchmark_summary %>%
  dplyr::select(comparison, study, overlap_n, spearman_rho, spearman_p,
                shared_extreme_n, same_direction_n, same_direction_percent,
                match_type, external_effect_column, isdia_effect_column,
                external_effect_meaning, isdia_metric, external_id_column, external_p_column)
source_B_matched <- direction_labeled %>%
  mutate(shared_extreme = external_direction_5pct %in% c("up", "down") &
                          isdia_direction_5pct %in% c("up", "down"),
         same_direction = if_else(shared_extreme, external_direction_5pct == isdia_direction_5pct, NA)) %>%
  dplyr::select(comparison, protein_group_id, isdia_accession_group, isdia_gene,
                external_id, external_gene, external_effect, isdia_effect,
                external_p, isdia_p, external_direction_5pct, isdia_direction_5pct,
                shared_extreme, same_direction) %>%
  arrange(comparison, protein_group_id)
# The original labels up/down refer to ranks, not necessarily positive/negative effects.
addWorksheet(wb, "Fig. S5b")
next_B <- write_block("Fig. S5b", "Eight external comparisons: overlap counts, Spearman coefficients and unadjusted P values, shared extreme counts and directional concordance percentages.", source_B)
next_B <- write_block("Fig. S5b", "All matched ISDia protein groups and corresponding effects; inclusive upper/lower 5% quantiles define up/down labels. Blank same_direction entries are outside the shared extreme set.", source_B_matched, next_B)
input_metadata <- tibble(Input = names(external_files), Workbook = unname(external_files), Sheet = unname(external_sheets))
write_block("Fig. S5b", "Original external input workbooks and sheets; repository accessions and citations must be verified in the manuscript.", input_metadata, next_B)
setColWidths(wb, "Fig. S5b", cols = 1, widths = 33)
setColWidths(wb, "Fig. S5b", cols = 2, widths = 30)

# C: all paired values from all four regressions, including those beyond
# the displayed limits. Blank cells indicate a protein not included for a metric.
source_C <- cor_data %>%
  dplyr::select(protein_group_id, PG.ProteinAccessions, PG.Genes, Metric, Tun, Thg) %>%
  mutate(Metric = factor(Metric, levels = unname(metric_labels))) %>%
  pivot_wider(names_from = Metric, values_from = c(Tun, Thg),
              names_glue = "{Metric} {.value}", names_vary = "slowest") %>%
  arrange(protein_group_id)
addWorksheet(wb, "Fig. S5c")
next_C <- write_block("Fig. S5c", "Paired Tm/DMSO and Th/DMSO log2 fold changes for all protein groups used in each regression, including overlapping and off-axis observations.", source_C)
write_block("Fig. S5c", "Regression results: R squared, Pearson r, two-sided unadjusted slope-test P value and log10(P) to preserve very small P values, fitted coefficients and exact protein-group counts.", cor_stats, next_C)
saveWorkbook(wb, file.path(output_dir, "Figure S5 Source Data.xlsx"), overwrite = TRUE)

# -------------------- Reproduction checks against the supplied figure --------------------
# Expected values are checks only; they never replace calculated results.
expected_A <- tibble(Metric = unname(metric_labels), PC1_expected = c(61.5, 64.9, 80, 45.9),
                     PC2_expected = c(13.2, 12.2, 4.7, 18.5))
check_A <- left_join(pca_variance, expected_A, by = "Metric")
if (isTRUE(all(abs(check_A$PC1_percent - check_A$PC1_expected) <= 0.11 &
               abs(check_A$PC2_percent - check_A$PC2_expected) <= 0.11))) {
  message("S5A: explained variance matches the supplied figure (within rounding).")
} else { warning("S5A: explained variance differs from the supplied figure."); print(check_A) }
expected_B <- tribble(
  ~comparison, ~overlap_expected, ~rho_expected, ~extreme_expected, ~percent_expected,
  "Currie_SPLAT_Thg", 2397, 0.39, 71, 94.4,
  "Currie_SPLAT_Tun", 2399, 0.33, 70, 91.4,
  "Kashiwagi_RiboOccupancy", 894, 0.09, 8, 37.5,
  "Klann_mePROD_Thg", 4540, 0.09, 49, 53.1,
  "Reich_Thg_6h", 7706, 0.27, 183, 84.2,
  "Reich_Tun_6h", 7722, 0.26, 183, 93.4,
  "Sidrauski_Tm_RiboSeq", 13, 0.13, NA_real_, NA_real_,
  "Yuan_proxSILAC_Thg", 243, -0.08, 6, 33.3
)
check_B <- full_join(source_B %>% dplyr::select(comparison, overlap_n, spearman_rho, shared_extreme_n, same_direction_percent),
                     expected_B, by = "comparison") %>%
  mutate(matches = overlap_n == overlap_expected & abs(spearman_rho - rho_expected) <= 0.0051 &
           if_else(is.na(extreme_expected), is.na(same_direction_percent),
                   shared_extreme_n == extreme_expected & abs(same_direction_percent - percent_expected) <= 0.051))
if (nrow(check_B) == 8L && isTRUE(all(check_B$matches))) {
  message("S5B: displayed counts, correlations and concordance match the supplied figure (within rounding).")
} else { warning("S5B: some values differ from the supplied figure."); print(check_B) }
expected_C <- tibble(Metric = unname(metric_labels), n_expected = c(8918, 8800, 8796, 8796),
                     R2_expected = c(0.569, 0.74, 0.69, 0.68))
check_C <- left_join(cor_stats, expected_C, by = "Metric")
if (isTRUE(all(check_C$n == check_C$n_expected & abs(check_C$R_squared - check_C$R2_expected) <= 0.0011))) {
  message("S5C: protein counts and R squared match the supplied figure (within rounding).")
} else { warning("S5C: counts or R squared differ from the supplied figure."); print(check_C) }
message("org.Hs.eg.db version: ", as.character(packageVersion("org.Hs.eg.db")))
message("AnnotationDbi version: ", as.character(packageVersion("AnnotationDbi")))
# Record versions to help with reproduction of the transcript-to-protein mapping.
writeLines(capture.output(sessionInfo()), file.path(output_dir, "Figure S5 sessionInfo.txt"))
print(pca_variance)
print(source_B %>% dplyr::select(comparison, overlap_n, spearman_rho, spearman_p, shared_extreme_n, same_direction_percent))
print(cor_stats)
print(p_S5)
message("Outputs saved under: ", normalizePath(output_dir))
