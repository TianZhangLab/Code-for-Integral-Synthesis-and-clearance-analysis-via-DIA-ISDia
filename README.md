# Code-for-Integral-Synthesis-and-clearance-analysis-via-DIA-ISDia


# Proteomics Data for Figure Generation (Update in 03 2026)

This repository contains the input data used to generate Figures 1–6. Each figure corresponds to a separate R script and specific input datasets.

## 📂 Data Overview

### Figures 1 

* **Scripts**:
  `Figure_1_1214.R`
* **Input files**:

  * `20251207_134746_V196_DIA_all_ratios_Report 1.tsv`
This file is the original input datasets for generating Figures 1.

### Figures 2 

* **Scripts**:
  `Figure_2_1214.R`
* **Input files**:
  * `20250204_132507_A012_SILAC_ALL2_Report with gene.tsv`
This file is the original input datasets for generating Figures 2.

---

### Figures 3, 4, 5 & 6

* **Input file**:
  * "cell growth under ER stress" and " pooled_factors"
  Used in *Figure 4**

   * `20250402_121853_0327_A012_IT3.5_combine_Report.tsv`
    Used in **Figure 3**, **Figure 4**, **Figure 5**, and **Figure 6**

* **Additional input for Figures 4, 5, 6**:

  * `20250420_162456_H730_SILAC_IT3.5_combined_Report.tsv`

* **Scripts**:

  * `Figure_3_1214.R`
  * `Figure_4_1214.R`
  * `Figure_5_1214.R`
  * `Figure_6_1214.R`

---

### Additional Data Sources

* **Figure 5 – Cellular Compartment Analysis**
  Based on annotation data in the `CC_folder/` directory.

* **Figure 6 – Protein Complex Analysis**
  Based on the following files:

  * `complex_results_Fig6.xlsx`
  * `ori_etal_protein_complexes.xlsx`
    
Software requirements

The R scripts were run using R version 4.4.1. Required R packages and their versions are listed in R_package_versions.csv. Recorded R session information is provided in All_sessionInfo.txt.
