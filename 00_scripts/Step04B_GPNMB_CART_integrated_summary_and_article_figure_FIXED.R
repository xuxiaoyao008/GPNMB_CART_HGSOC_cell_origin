# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 04B FIXED:
#   Integrated summary + article-ready figure drafts
#
# Fixed project directory:
#   <project root>
#
# Why this fixed version:
#   Step04 stopped at:
#     slice_head(n = min(12, n()))
#   because dplyr requires `n` in slice_head() to be a constant.
#   This version replaces that with head()/slice(seq_len(...)).
#
# Additional fixes:
#   1) Patient-wise plot now removes samples with NA fractions and exports them.
#   2) TAM phenotype panel is robust when fewer than 12 markers exist.
#   3) Combined figure is regenerated from existing Step01E/02A/02B/03A outputs.
#
# Run:
#   source("Step04B_GPNMB_CART_integrated_summary_and_article_figure_FIXED.R")
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("dplyr", "tidyr", "ggplot2", "readr", "scales", "stringr", "patchwork")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(scales)
  library(stringr)
  library(patchwork)
})

theme_set(theme_classic(base_size = 10))

# -----------------------------
# 1. Input files
# -----------------------------
f_step01_go      <- file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv")
f_step01_source  <- file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_HGSOC.csv")
f_step01_sample  <- file.path(tab_dir, "Step01E_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv")
f_step01_tam     <- file.path(tab_dir, "Step01E_GPNMB_positive_TAM_phenotype_markers.csv")

f_step02a_go     <- file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv")
f_step02a_source <- file.path(tab_dir, "Step02A_GPNMB_source_fraction_after_CNVlike_refinement_HGSOC.csv")
f_step02b_go     <- file.path(tab_dir, "Step02B_GO_NO_GO_CNVlike_sensitivity.csv")
f_step02b_ranked <- file.path(tab_dir, "Step02B_ranked_worst_case_CNVlike_GPNMB_malignant_fraction.csv")

f_step03_go      <- file.path(tab_dir, "Step03A_GSE118828_GO_NO_GO_external_validation.csv")
f_step03_source  <- file.path(tab_dir, "Step03A_GSE118828_GPNMB_source_fraction_high_grade.csv")
f_step03_sample  <- file.path(tab_dir, "Step03A_GSE118828_GPNMB_specificity_by_high_grade_sample.csv")

required_files <- c(
  f_step01_go, f_step01_source, f_step01_sample,
  f_step02a_go, f_step02a_source,
  f_step02b_go, f_step02b_ranked,
  f_step03_go, f_step03_source, f_step03_sample
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Missing required Step04B input files:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun Step01E, Step02A, Step02B and Step03A first."
  )
}

step01_go      <- read_csv(f_step01_go, show_col_types = FALSE)
step01_source  <- read_csv(f_step01_source, show_col_types = FALSE)
step01_sample  <- read_csv(f_step01_sample, show_col_types = FALSE)

step02a_go     <- read_csv(f_step02a_go, show_col_types = FALSE)
step02a_source <- read_csv(f_step02a_source, show_col_types = FALSE)
step02b_go     <- read_csv(f_step02b_go, show_col_types = FALSE)
step02b_ranked <- read_csv(f_step02b_ranked, show_col_types = FALSE)

step03_go      <- read_csv(f_step03_go, show_col_types = FALSE)
step03_source  <- read_csv(f_step03_source, show_col_types = FALSE)
step03_sample  <- read_csv(f_step03_sample, show_col_types = FALSE)

get_col <- function(df, nm) {
  if (nm %in% colnames(df)) df[[nm]][1] else NA
}
fmt_pct <- function(x) {
  ifelse(is.na(x), "NA", paste0(round(100 * as.numeric(x), 1), "%"))
}

# -----------------------------
# 2. Integrated key result table
# -----------------------------
key_results <- tibble::tibble(
  analysis_layer = c(
    "GSE184880 marker-defined HGSOC",
    "GSE184880 CNV-like epithelial refinement",
    "GSE184880 CNV-like sensitivity analysis",
    "GSE118828 external high-grade serous validation"
  ),
  total_cells = c(
    get_col(step01_go, "total_HGSOC_cells"),
    get_col(step02a_go, "total_HGSOC_cells"),
    NA,
    get_col(step03_go, "total_high_grade_cells")
  ),
  GPNMB_positive_cells = c(
    get_col(step01_go, "HGSOC_GPNMB_pos_total"),
    get_col(step02a_go, "HGSOC_GPNMB_pos_total"),
    get_col(step02b_go, "HGSOC_GPNMB_pos_total"),
    get_col(step03_go, "high_grade_GPNMB_pos_total")
  ),
  epithelial_or_upper_bound_fraction = c(
    get_col(step01_go, "epithelial_compartment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step03_go, "epithelial_fraction_among_high_grade_GPNMB_positive")
  ),
  CNVlike_malignant_epithelial_fraction = c(
    NA,
    get_col(step02a_go, "CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions"),
    NA
  ),
  microenvironment_fraction = c(
    get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")
  ),
  myeloid_TAM_fraction = c(
    get_col(step01_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive"),
    NA,
    get_col(step03_go, "myeloid_TAM_fraction_among_high_grade_GPNMB_positive")
  ),
  fibroblast_stromal_fraction = c(
    get_col(step01_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive"),
    NA,
    get_col(step03_go, "fibroblast_stromal_fraction_among_high_grade_GPNMB_positive")
  ),
  classification = c(
    get_col(step01_go, "preliminary_classification"),
    get_col(step02a_go, "preliminary_classification"),
    get_col(step02b_go, "preliminary_classification"),
    get_col(step03_go, "preliminary_classification")
  )
)
write_csv(key_results, file.path(tab_dir, "Step04B_integrated_key_results_for_text.csv"))

# -----------------------------
# 3. Integrated source-fraction panel
# -----------------------------
map_step01 <- function(x) {
  dplyr::case_when(
    x == "Epithelial" ~ "Epithelial compartment",
    x == "Myeloid_TAM" ~ "Myeloid/TAM",
    x == "Fibroblast_Stromal" ~ "Fibroblast/stromal",
    x %in% c("Endothelial", "Mesothelial", "T_NK", "B_Plasma", "Mast", "Cycling", "Unassigned_low_marker") ~ "Other non-epithelial",
    TRUE ~ "Other non-epithelial"
  )
}

source01 <- step01_source %>%
  transmute(
    analysis = "GSE184880\nmarker-defined",
    source_category = map_step01(major_cell_class),
    fraction = fraction_among_HGSOC_GPNMB_pos
  ) %>%
  group_by(analysis, source_category) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

source02a <- step02a_source %>%
  transmute(
    analysis = "GSE184880\nCNV-like refined",
    source_category = case_when(
      refined_GPNMB_source == "CNV-like malignant epithelial" ~ "CNV-like malignant epithelial",
      refined_GPNMB_source == "CNV-low / normal-like epithelial" ~ "CNV-low epithelial",
      refined_GPNMB_source == "Myeloid/TAM" ~ "Myeloid/TAM",
      refined_GPNMB_source == "Fibroblast/stromal" ~ "Fibroblast/stromal",
      TRUE ~ "Other non-epithelial"
    ),
    fraction = fraction_among_HGSOC_GPNMB_pos
  ) %>%
  group_by(analysis, source_category) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

source03 <- step03_source %>%
  transmute(
    analysis = "GSE118828\nexternal validation",
    source_category = map_step01(major_cell_class),
    fraction = fraction_among_high_grade_GPNMB_pos
  ) %>%
  group_by(analysis, source_category) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

source_integrated <- bind_rows(source01, source02a, source03)

source_levels <- c(
  "CNV-like malignant epithelial",
  "CNV-low epithelial",
  "Epithelial compartment",
  "Myeloid/TAM",
  "Fibroblast/stromal",
  "Other non-epithelial"
)
analysis_levels <- c(
  "GSE184880\nmarker-defined",
  "GSE184880\nCNV-like refined",
  "GSE118828\nexternal validation"
)

source_integrated <- source_integrated %>%
  mutate(
    source_category = factor(source_category, levels = source_levels),
    analysis = factor(analysis, levels = analysis_levels)
  )

write_csv(source_integrated, file.path(tab_dir, "Step04B_integrated_source_fraction_for_figure.csv"))

palette_sources <- c(
  "CNV-like malignant epithelial" = "#8B1E3F",
  "CNV-low epithelial" = "#E76F51",
  "Epithelial compartment" = "#F4A261",
  "Myeloid/TAM" = "#2A9D8F",
  "Fibroblast/stromal" = "#457B9D",
  "Other non-epithelial" = "#A8A8A8"
)

p_source <- ggplot(source_integrated, aes(x = analysis, y = fraction, fill = source_category)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.18) +
  scale_fill_manual(values = palette_sources, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "GPNMB-positive cell sources across ovarian cancer scRNA analyses",
    x = NULL,
    y = "Fraction among GPNMB-positive cancer-sample cells",
    fill = "Cell source"
  ) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(size = 9)
  )

ggsave(file.path(fig_dir, "Step04B_Fig1A_integrated_source_fraction.png"), p_source, width = 8.6, height = 4.5, dpi = 450)
ggsave(file.path(fig_dir, "Step04B_Fig1A_integrated_source_fraction.pdf"), p_source, width = 8.6, height = 4.5)

# -----------------------------
# 4. Patient-wise epithelial versus microenvironment panel
# -----------------------------
patient01 <- step01_sample %>%
  transmute(
    cohort = "GSE184880",
    sample = short_sample,
    epithelial_fraction = epithelial_compartment_fraction_among_GPNMB_pos,
    microenvironment_fraction = microenvironment_fraction_among_GPNMB_pos
  )

patient03 <- step03_sample %>%
  transmute(
    cohort = "GSE118828",
    sample = sample_label,
    epithelial_fraction = epithelial_fraction_among_GPNMB_pos,
    microenvironment_fraction = microenvironment_fraction_among_GPNMB_pos
  )

patient_integrated_raw <- bind_rows(patient01, patient03)

patient_missing <- patient_integrated_raw %>%
  filter(is.na(epithelial_fraction) | is.na(microenvironment_fraction))

write_csv(patient_missing, file.path(tab_dir, "Step04B_patientwise_samples_removed_due_to_NA.csv"))

patient_integrated <- patient_integrated_raw %>%
  filter(!is.na(epithelial_fraction), !is.na(microenvironment_fraction)) %>%
  pivot_longer(
    cols = c(epithelial_fraction, microenvironment_fraction),
    names_to = "source_binary",
    values_to = "fraction"
  ) %>%
  mutate(
    source_binary = recode(
      source_binary,
      epithelial_fraction = "Epithelial",
      microenvironment_fraction = "Non-epithelial / microenvironment"
    )
  )

write_csv(patient_integrated, file.path(tab_dir, "Step04B_patientwise_epithelial_vs_microenvironment.csv"))

p_patient <- ggplot(patient_integrated, aes(x = sample, y = fraction, fill = source_binary)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.12) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Epithelial" = "#F4A261", "Non-epithelial / microenvironment" = "#2A9D8F")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Sample-wise GPNMB source is frequently non-epithelial",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = NULL
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, size = 8),
    strip.background = element_blank()
  )

ggsave(file.path(fig_dir, "Step04B_Fig1B_patientwise_source_fraction.png"), p_patient, width = 9.6, height = 4.2, dpi = 450)
ggsave(file.path(fig_dir, "Step04B_Fig1B_patientwise_source_fraction.pdf"), p_patient, width = 9.6, height = 4.2)

# -----------------------------
# 5. CNV-like sensitivity panel
# -----------------------------
sens_plot <- step02b_ranked %>%
  mutate(
    definition_type = case_when(
      definition_type == "normal_reference_quantile" ~ "Normal-reference thresholds",
      definition_type == "hgsoc_top_burden" ~ "HGSOC top-burden thresholds",
      definition_type == "max_arm_z" ~ "Max-arm deviation thresholds",
      TRUE ~ definition_type
    ),
    display_name = factor(display_name, levels = rev(display_name[order(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive)]))
  )

p_sens <- ggplot(sens_plot, aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.3) +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), alpha = 0.85, color = "#8B1E3F") +
  facet_grid(definition_type ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, max(0.30, max(sens_plot$malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE) * 1.12))) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.4, 5.5), name = "Epithelial cells\ncalled malignant") +
  labs(
    title = "CNV-like definition sensitivity for malignant-cell attribution",
    subtitle = "Dashed line, 25% of all HGSOC GPNMB-positive cells",
    x = "Candidate malignant-epithelial fraction among GPNMB-positive cells",
    y = NULL
  ) +
  theme(
    strip.background = element_blank(),
    strip.text.y = element_text(angle = 0, hjust = 0),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Step04B_Fig1C_CNVlike_sensitivity.png"), p_sens, width = 8.6, height = 7.8, dpi = 450)
ggsave(file.path(fig_dir, "Step04B_Fig1C_CNVlike_sensitivity.pdf"), p_sens, width = 8.6, height = 7.8)

# -----------------------------
# 6. GPNMB+ TAM phenotype panel
# -----------------------------
if (file.exists(f_step01_tam)) {
  tam <- read_csv(f_step01_tam, show_col_types = FALSE)

  if (nrow(tam) > 0 && "delta_pos_minus_neg" %in% colnames(tam)) {
    tam_plot <- tam %>%
      arrange(desc(delta_pos_minus_neg)) %>%
      head(12) %>%
      mutate(gene = factor(gene, levels = rev(gene)))

    p_tam <- ggplot(tam_plot, aes(x = delta_pos_minus_neg, y = gene)) +
      geom_vline(xintercept = 0, linewidth = 0.25) +
      geom_col(width = 0.72, fill = "#2A9D8F") +
      labs(
        title = "GPNMB-positive TAM phenotype in GSE184880",
        x = "Mean expression difference: GPNMB+ TAM minus GPNMB- TAM",
        y = NULL
      )
  } else {
    p_tam <- ggplot() +
      annotate("text", x = 0, y = 0, label = "TAM phenotype table is empty or malformed") +
      theme_void()
  }
} else {
  p_tam <- ggplot() +
    annotate("text", x = 0, y = 0, label = "TAM phenotype table not found") +
    theme_void()
}

ggsave(file.path(fig_dir, "Step04B_Fig1D_GPNMB_positive_TAM_phenotype.png"), p_tam, width = 5.8, height = 4.5, dpi = 450)
ggsave(file.path(fig_dir, "Step04B_Fig1D_GPNMB_positive_TAM_phenotype.pdf"), p_tam, width = 5.8, height = 4.5)

# -----------------------------
# 7. Combined figure draft
# -----------------------------
combined <- (p_source / p_patient / p_sens / p_tam) +
  plot_annotation(
    title = "Malignant-cell specificity refines GPNMB CAR T target prioritization in ovarian cancer",
    tag_levels = "A"
  )

ggsave(file.path(fig_dir, "Step04B_Figure1_integrated_GPNMB_cell_of_origin.png"), combined, width = 10.5, height = 17.5, dpi = 450)
ggsave(file.path(fig_dir, "Step04B_Figure1_integrated_GPNMB_cell_of_origin.pdf"), combined, width = 10.5, height = 17.5)

# -----------------------------
# 8. Manuscript sentence bank
# -----------------------------
sentence_bank <- c(
  "Proposed title:",
  "Malignant-cell specificity refines GPNMB CAR T target prioritization in gynecologic cancers",
  "",
  "Key result sentence:",
  paste0(
    "In GSE184880, ", format(get_col(step01_go, "HGSOC_GPNMB_pos_total"), big.mark = ","),
    " GPNMB-positive cells were detected in HGSOC samples; only ",
    fmt_pct(get_col(step01_go, "epithelial_compartment_fraction_among_HGSOC_GPNMB_positive")),
    " were assigned to the epithelial compartment, whereas ",
    fmt_pct(get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
    " were non-epithelial, including ",
    fmt_pct(get_col(step01_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive")),
    " myeloid/TAM and ",
    fmt_pct(get_col(step01_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive")),
    " fibroblast/stromal cells."
  ),
  "",
  "CNV-like refinement sentence:",
  paste0(
    "After chromosome-arm CNV-like epithelial refinement, the CNV-like malignant epithelial fraction among HGSOC GPNMB-positive cells was ",
    fmt_pct(get_col(step02a_go, "CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive")),
    ", whereas the non-epithelial microenvironment fraction remained ",
    fmt_pct(get_col(step02a_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
    "."
  ),
  "",
  "Sensitivity sentence:",
  paste0(
    "Across CNV-like threshold sensitivity definitions, the maximum candidate malignant-epithelial attribution reached ",
    fmt_pct(get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions")),
    " and the median attribution was ",
    fmt_pct(get_col(step02b_go, "median_malignant_fraction_across_sensitivity_definitions")),
    ", supporting a generally limited malignant-cell contribution to the GPNMB-positive pool."
  ),
  "",
  "External validation sentence:",
  paste0(
    "In the independent GSE118828 high-grade serous validation cohort, ",
    format(get_col(step03_go, "high_grade_GPNMB_pos_total"), big.mark = ","),
    " GPNMB-positive cells were detected; ",
    fmt_pct(get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")),
    " were non-epithelial and ",
    fmt_pct(get_col(step03_go, "epithelial_fraction_among_high_grade_GPNMB_positive")),
    " were epithelial, supporting reproducible but cohort-variable non-epithelial GPNMB contribution."
  ),
  "",
  "Recommended interpretation:",
  "GPNMB should not be framed as invalid as a CAR-T target. The stronger and more defensible claim is that GPNMB CAR-T prioritization requires cell-of-origin resolution, because tumor-level GPNMB expression can be carried substantially by macrophage and stromal compartments rather than by malignant epithelial cells alone."
)

writeLines(sentence_bank, file.path(tab_dir, "Step04B_manuscript_sentence_bank.txt"))

sink(file.path(tab_dir, "Step04B_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step04B fixed integrated summary and figure drafts completed.")
message("Key output table:")
message("  ", file.path(tab_dir, "Step04B_integrated_key_results_for_text.csv"))
message("Combined figure:")
message("  ", file.path(fig_dir, "Step04B_Figure1_integrated_GPNMB_cell_of_origin.png"))
message("Sentence bank:")
message("  ", file.path(tab_dir, "Step04B_manuscript_sentence_bank.txt"))
if (nrow(patient_missing) > 0) {
  message("Note: Some patient-wise rows had NA fractions and were excluded from Fig1B. See:")
  message("  ", file.path(tab_dir, "Step04B_patientwise_samples_removed_due_to_NA.csv"))
}
