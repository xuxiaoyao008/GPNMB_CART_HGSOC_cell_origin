# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 06:
#   Final integrated Figure 1 + manuscript-ready result text
#
# Fixed project directory:
#   <project root>
#
# Purpose:
#   Integrate the now-complete evidence chain:
#     Step01E: GSE184880 scRNA cell-of-origin discovery
#     Step02A: CNV-like epithelial refinement
#     Step02B: CNV-like sensitivity / worst-case analysis
#     Step03A: GSE118828 external ovarian scRNA validation
#     Step05A: GSE211956 HGSOC Visium spatial validation
#
# Main outputs:
#   <project root>/99_article_tables/
#     Step06_final_key_result_table.csv
#     Step06_main_text_result_sentences.txt
#     Step06_figure1_legend_draft.txt
#
#   <project root>/99_article_figures/
#     Step06_Final_Figure1_GPNMB_cell_of_origin_spatial_validation.png/pdf
#     Step06_Fig1A_scRNA_source_summary.png/pdf
#     Step06_Fig1B_CNVlike_sensitivity_summary.png/pdf
#     Step06_Fig1C_external_validation_summary.png/pdf
#     Step06_Fig1D_spatial_validation_summary.png/pdf
#
# Run:
#   source("Step06_GPNMB_CART_final_figure_and_text_package.R")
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
# 1. Required input files
# -----------------------------
files <- list(
  step01_go      = file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"),
  step01_source  = file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_HGSOC.csv"),
  step01_sample  = file.path(tab_dir, "Step01E_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv"),
  step02a_go     = file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv"),
  step02a_source = file.path(tab_dir, "Step02A_GPNMB_source_fraction_after_CNVlike_refinement_HGSOC.csv"),
  step02b_go     = file.path(tab_dir, "Step02B_GO_NO_GO_CNVlike_sensitivity.csv"),
  step02b_ranked = file.path(tab_dir, "Step02B_ranked_worst_case_CNVlike_GPNMB_malignant_fraction.csv"),
  step03_go      = file.path(tab_dir, "Step03A_GSE118828_GO_NO_GO_external_validation.csv"),
  step03_source  = file.path(tab_dir, "Step03A_GSE118828_GPNMB_source_fraction_high_grade.csv"),
  step03_sample  = file.path(tab_dir, "Step03A_GSE118828_GPNMB_specificity_by_high_grade_sample.csv"),
  step05_go      = file.path(tab_dir, "Step05A_GSE211956_GO_NO_GO_spatial_validation.csv"),
  step05_summary = file.path(tab_dir, "Step05A_GSE211956_spatial_GPNMB_spot_program_summary.csv"),
  step05_source  = file.path(tab_dir, "Step05A_GSE211956_GPNMB_high_spot_dominant_program_fraction.csv"),
  step05_sample  = file.path(tab_dir, "Step05A_GSE211956_GPNMB_high_spot_dominant_program_fraction_by_sample.csv"),
  step01_tam     = file.path(tab_dir, "Step01E_GPNMB_positive_TAM_phenotype_markers.csv")
)

missing_files <- unlist(files)[!file.exists(unlist(files))]
if (length(missing_files) > 0) {
  stop(
    "Missing required Step06 input files:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun Step01E, Step02A, Step02B, Step03A and Step05A first."
  )
}

read1 <- function(path) readr::read_csv(path, show_col_types = FALSE)

step01_go      <- read1(files$step01_go)
step01_source  <- read1(files$step01_source)
step01_sample  <- read1(files$step01_sample)
step02a_go     <- read1(files$step02a_go)
step02a_source <- read1(files$step02a_source)
step02b_go     <- read1(files$step02b_go)
step02b_ranked <- read1(files$step02b_ranked)
step03_go      <- read1(files$step03_go)
step03_source  <- read1(files$step03_source)
step03_sample  <- read1(files$step03_sample)
step05_go      <- read1(files$step05_go)
step05_summary <- read1(files$step05_summary)
step05_source  <- read1(files$step05_source)
step05_sample  <- read1(files$step05_sample)
step01_tam     <- read1(files$step01_tam)

get_col <- function(df, nm) {
  if (nm %in% colnames(df)) df[[nm]][1] else NA
}
fmt_pct <- function(x, digits = 1) {
  ifelse(is.na(x), "NA", paste0(round(100 * as.numeric(x), digits), "%"))
}
fmt_num <- function(x) {
  ifelse(is.na(x), "NA", format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE))
}

# -----------------------------
# 2. Final key result table
# -----------------------------
final_key <- tibble::tibble(
  evidence_layer = c(
    "GSE184880 scRNA discovery",
    "GSE184880 CNV-like epithelial refinement",
    "GSE184880 CNV-like sensitivity analysis",
    "GSE118828 external scRNA validation",
    "GSE211956 Visium spatial validation"
  ),
  assay_type = c("single-cell RNA-seq", "single-cell RNA-seq + CNV-like scoring", "threshold sensitivity", "single-cell RNA-seq", "spatial transcriptomics"),
  total_units = c(
    get_col(step01_go, "total_HGSOC_cells"),
    get_col(step02a_go, "total_HGSOC_cells"),
    NA,
    get_col(step03_go, "total_high_grade_cells"),
    get_col(step05_go, "total_spots_after_QC")
  ),
  GPNMB_positive_or_high_units = c(
    get_col(step01_go, "HGSOC_GPNMB_pos_total"),
    get_col(step02a_go, "HGSOC_GPNMB_pos_total"),
    get_col(step02b_go, "HGSOC_GPNMB_pos_total"),
    get_col(step03_go, "high_grade_GPNMB_pos_total"),
    get_col(step05_go, "GPNMB_high_spots")
  ),
  epithelial_or_tumor_program_fraction = c(
    get_col(step01_go, "epithelial_compartment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step03_go, "epithelial_fraction_among_high_grade_GPNMB_positive"),
    get_col(step05_go, "epithelial_program_fraction_among_GPNMB_high_spots")
  ),
  CNVlike_malignant_epithelial_fraction = c(
    NA,
    get_col(step02a_go, "CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions"),
    NA,
    NA
  ),
  microenvironment_fraction = c(
    get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02b_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive"),
    get_col(step05_go, "microenvironment_program_fraction_among_GPNMB_high_spots")
  ),
  myeloid_TAM_fraction = c(
    get_col(step01_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive"),
    NA,
    get_col(step03_go, "myeloid_TAM_fraction_among_high_grade_GPNMB_positive"),
    get_col(step05_go, "myeloid_TAM_program_fraction_among_GPNMB_high_spots")
  ),
  fibroblast_stromal_fraction = c(
    get_col(step01_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive"),
    get_col(step02a_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive"),
    NA,
    get_col(step03_go, "fibroblast_stromal_fraction_among_high_grade_GPNMB_positive"),
    get_col(step05_go, "fibroblast_stromal_program_fraction_among_GPNMB_high_spots")
  ),
  classification = c(
    get_col(step01_go, "preliminary_classification"),
    get_col(step02a_go, "preliminary_classification"),
    get_col(step02b_go, "preliminary_classification"),
    get_col(step03_go, "preliminary_classification"),
    get_col(step05_go, "preliminary_classification")
  )
)

write_csv(final_key, file.path(tab_dir, "Step06_final_key_result_table.csv"))

# -----------------------------
# 3. Panel A: scRNA source summary
# -----------------------------
map_scRNA_source <- function(x) {
  case_when(
    x == "Epithelial" ~ "Epithelial compartment",
    x == "Myeloid_TAM" ~ "Myeloid/TAM",
    x == "Fibroblast_Stromal" ~ "Fibroblast/stromal",
    x %in% c("Endothelial", "Mesothelial", "T_NK", "B_Plasma", "Mast", "Cycling", "Unassigned_low_marker") ~ "Other non-epithelial",
    TRUE ~ "Other non-epithelial"
  )
}

sc_source_184880 <- step01_source %>%
  transmute(
    cohort = "GSE184880\nHGSOC",
    source = map_scRNA_source(major_cell_class),
    fraction = fraction_among_HGSOC_GPNMB_pos
  ) %>%
  group_by(cohort, source) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc_source_118828 <- step03_source %>%
  transmute(
    cohort = "GSE118828\nhigh-grade serous",
    source = map_scRNA_source(major_cell_class),
    fraction = fraction_among_high_grade_GPNMB_pos
  ) %>%
  group_by(cohort, source) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc_source <- bind_rows(sc_source_184880, sc_source_118828)

source_levels <- c("Epithelial compartment", "Myeloid/TAM", "Fibroblast/stromal", "Other non-epithelial")
source_pal <- c(
  "Epithelial compartment" = "#F4A261",
  "Myeloid/TAM" = "#2A9D8F",
  "Fibroblast/stromal" = "#457B9D",
  "Other non-epithelial" = "#A8A8A8"
)

sc_source <- sc_source %>%
  mutate(
    source = factor(source, levels = source_levels),
    cohort = factor(cohort, levels = c("GSE184880\nHGSOC", "GSE118828\nhigh-grade serous"))
  )

pA <- ggplot(sc_source, aes(x = cohort, y = fraction, fill = source)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.18) +
  scale_fill_manual(values = source_pal, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Single-cell GPNMB-positive cell sources",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = "Cell source"
  ) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(size = 9)
  )

ggsave(file.path(fig_dir, "Step06_Fig1A_scRNA_source_summary.png"), pA, width = 6.8, height = 4.2, dpi = 450)
ggsave(file.path(fig_dir, "Step06_Fig1A_scRNA_source_summary.pdf"), pA, width = 6.8, height = 4.2)

# -----------------------------
# 4. Panel B: CNV-like sensitivity summary
# -----------------------------
sens_top <- step02b_ranked %>%
  mutate(
    definition_group = case_when(
      definition_type == "normal_reference_quantile" ~ "Normal-reference",
      definition_type == "hgsoc_top_burden" ~ "HGSOC top-burden",
      definition_type == "max_arm_z" ~ "Max-arm |z|",
      TRUE ~ definition_type
    )
  ) %>%
  arrange(desc(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive)) %>%
  mutate(display_name = factor(display_name, levels = rev(display_name)))

pB <- ggplot(sens_top, aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.35) +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), color = "#8B1E3F", alpha = 0.85) +
  facet_grid(definition_group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, max(0.30, max(sens_top$malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE) * 1.12))) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.2, 5.4), name = "Epithelial cells\ncalled malignant") +
  labs(
    title = "CNV-like malignant-cell attribution remains limited",
    subtitle = "Dashed line, 25% of all HGSOC GPNMB-positive cells",
    x = "Candidate malignant-epithelial fraction",
    y = NULL
  ) +
  theme(
    strip.background = element_blank(),
    strip.text.y = element_text(angle = 0, hjust = 0),
    legend.position = "right",
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(fig_dir, "Step06_Fig1B_CNVlike_sensitivity_summary.png"), pB, width = 7.8, height = 7.8, dpi = 450)
ggsave(file.path(fig_dir, "Step06_Fig1B_CNVlike_sensitivity_summary.pdf"), pB, width = 7.8, height = 7.8)

# -----------------------------
# 5. Panel C: sample-wise external validation
# -----------------------------
patient01 <- step01_sample %>%
  transmute(
    cohort = "GSE184880",
    sample = short_sample,
    epithelial = epithelial_compartment_fraction_among_GPNMB_pos,
    non_epithelial = microenvironment_fraction_among_GPNMB_pos
  )

patient03 <- step03_sample %>%
  transmute(
    cohort = "GSE118828",
    sample = sample_label,
    epithelial = epithelial_fraction_among_GPNMB_pos,
    non_epithelial = microenvironment_fraction_among_GPNMB_pos
  )

patient_all <- bind_rows(patient01, patient03)

patient_removed <- patient_all %>%
  filter(is.na(epithelial) | is.na(non_epithelial))
write_csv(patient_removed, file.path(tab_dir, "Step06_patientwise_samples_removed_due_to_NA.csv"))

patient_plot <- patient_all %>%
  filter(!is.na(epithelial), !is.na(non_epithelial)) %>%
  pivot_longer(cols = c(epithelial, non_epithelial), names_to = "source", values_to = "fraction") %>%
  mutate(
    source = recode(source, epithelial = "Epithelial", non_epithelial = "Non-epithelial"),
    source = factor(source, levels = c("Epithelial", "Non-epithelial"))
  )

pC <- ggplot(patient_plot, aes(x = sample, y = fraction, fill = source)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.12) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Epithelial" = "#F4A261", "Non-epithelial" = "#2A9D8F")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Patient-wise GPNMB source heterogeneity",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = NULL
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, size = 8),
    strip.background = element_blank()
  )

ggsave(file.path(fig_dir, "Step06_Fig1C_external_validation_summary.png"), pC, width = 9.2, height = 4.2, dpi = 450)
ggsave(file.path(fig_dir, "Step06_Fig1C_external_validation_summary.pdf"), pC, width = 9.2, height = 4.2)

# -----------------------------
# 6. Panel D: spatial validation
# -----------------------------
spatial_source_levels <- c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned")
spatial_pal <- c(
  "Epithelial_tumor" = "#F4A261",
  "Myeloid_TAM" = "#2A9D8F",
  "Fibroblast_stromal" = "#457B9D",
  "Endothelial" = "#90BE6D",
  "Lymphoid" = "#7B2CBF",
  "Unassigned" = "#A8A8A8"
)

spatial_fraction <- step05_source %>%
  mutate(
    dominant_spatial_program = factor(dominant_spatial_program, levels = spatial_source_levels)
  )

pD1 <- ggplot(spatial_fraction, aes(x = "", y = fraction_among_GPNMB_high_spots, fill = dominant_spatial_program)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.18) +
  coord_flip() +
  scale_fill_manual(values = spatial_pal, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "Spatial programs in GPNMB-high Visium spots",
    x = NULL,
    y = "Fraction among GPNMB-high spots",
    fill = "Dominant program"
  ) +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

spatial_cor <- step05_summary %>%
  mutate(program = factor(program, levels = rev(program)))

pD2 <- ggplot(spatial_cor, aes(x = median_spearman_rho, y = program)) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  geom_col(width = 0.72, fill = "#2A9D8F") +
  labs(
    title = "GPNMB spatial program correlation",
    x = "Median Spearman rho",
    y = NULL
  )

pD <- pD1 / pD2 + plot_layout(heights = c(1, 1))

ggsave(file.path(fig_dir, "Step06_Fig1D_spatial_validation_summary.png"), pD, width = 8.0, height = 6.8, dpi = 450)
ggsave(file.path(fig_dir, "Step06_Fig1D_spatial_validation_summary.pdf"), pD, width = 8.0, height = 6.8)

# -----------------------------
# 7. Optional TAM phenotype panel for supplement
# -----------------------------
tam_plot <- step01_tam %>%
  arrange(desc(delta_pos_minus_neg)) %>%
  head(12) %>%
  mutate(gene = factor(gene, levels = rev(gene)))

pTAM <- ggplot(tam_plot, aes(x = delta_pos_minus_neg, y = gene)) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  geom_col(width = 0.72, fill = "#2A9D8F") +
  labs(
    title = "GPNMB-positive TAM phenotype in GSE184880",
    x = "Mean expression difference: GPNMB+ TAM minus GPNMB鈭?TAM",
    y = NULL
  )

ggsave(file.path(fig_dir, "Step06_SuppFig_GPNMB_positive_TAM_phenotype.png"), pTAM, width = 5.8, height = 4.5, dpi = 450)
ggsave(file.path(fig_dir, "Step06_SuppFig_GPNMB_positive_TAM_phenotype.pdf"), pTAM, width = 5.8, height = 4.5)

# -----------------------------
# 8. Final combined Figure 1
# -----------------------------
final_fig <- (pA | pD1) / (pB | pD2) / pC +
  plot_layout(heights = c(1.0, 1.45, 1.0)) +
  plot_annotation(
    title = "Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer",
    tag_levels = "A"
  )

ggsave(file.path(fig_dir, "Step06_Final_Figure1_GPNMB_cell_of_origin_spatial_validation.png"), final_fig, width = 13.5, height = 14.8, dpi = 450)
ggsave(file.path(fig_dir, "Step06_Final_Figure1_GPNMB_cell_of_origin_spatial_validation.pdf"), final_fig, width = 13.5, height = 14.8)

# -----------------------------
# 9. Manuscript-ready text and legend
# -----------------------------
sentences <- c(
  "TITLE OPTIONS",
  "1. Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer",
  "2. Malignant-cell specificity refines GPNMB CAR T target prioritization in gynecologic cancers",
  "",
  "MAIN RESULT PARAGRAPH DRAFT",
  paste0(
    "To evaluate whether tumor-level GPNMB expression reflects malignant-cell antigenicity in high-grade serous ovarian cancer (HGSOC), we reanalysed public ovarian cancer single-cell and spatial transcriptomic cohorts. In GSE184880, ",
    fmt_num(get_col(step01_go, "HGSOC_GPNMB_pos_total")),
    " GPNMB-positive cells were detected across HGSOC samples; only ",
    fmt_pct(get_col(step01_go, "epithelial_compartment_fraction_among_HGSOC_GPNMB_positive")),
    " were assigned to the epithelial compartment, whereas ",
    fmt_pct(get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
    " were non-epithelial, including ",
    fmt_pct(get_col(step01_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive")),
    " myeloid/TAM and ",
    fmt_pct(get_col(step01_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive")),
    " fibroblast/stromal cells."
  ),
  paste0(
    "Chromosome-arm CNV-like epithelial refinement further limited malignant-epithelial attribution: the CNV-like malignant epithelial fraction among HGSOC GPNMB-positive cells was ",
    fmt_pct(get_col(step02a_go, "CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive")),
    ", and across threshold sensitivity definitions the maximum candidate malignant-epithelial attribution reached ",
    fmt_pct(get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions")),
    " with a median of ",
    fmt_pct(get_col(step02b_go, "median_malignant_fraction_across_sensitivity_definitions")),
    "."
  ),
  paste0(
    "In the independent GSE118828 high-grade serous validation cohort, ",
    fmt_pct(get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")),
    " of GPNMB-positive cells were non-epithelial, supporting a reproducible but cohort-variable microenvironment contribution."
  ),
  paste0(
    "Spatial transcriptomic validation in GSE211956 showed that ",
    fmt_pct(get_col(step05_go, "microenvironment_program_fraction_among_GPNMB_high_spots")),
    " of GPNMB-high Visium spots were microenvironment-program dominant, whereas ",
    fmt_pct(get_col(step05_go, "epithelial_program_fraction_among_GPNMB_high_spots")),
    " were epithelial-program dominant; the top GPNMB-correlated spatial program was ",
    get_col(step05_go, "top_GPNMB_correlated_program"),
    " (median Spearman rho = ",
    round(as.numeric(get_col(step05_go, "top_GPNMB_correlated_program_median_rho")), 3),
    ")."
  ),
  "",
  "INTERPRETATION SENTENCE",
  "Together, these data do not invalidate GPNMB as a therapeutic antigen, but they show that GPNMB CAR T target prioritization in HGSOC requires cell-of-origin and malignant-cell specificity resolution, because tumor-level GPNMB expression can be substantially carried by macrophage and stromal compartments rather than malignant epithelial cells alone."
)

writeLines(sentences, file.path(tab_dir, "Step06_main_text_result_sentences.txt"))

legend <- c(
  "Figure 1 | Cell-of-origin resolution refines GPNMB CAR T target prioritization in HGSOC.",
  "a, Cellular sources of GPNMB-positive cells in GSE184880 HGSOC and GSE118828 high-grade serous ovarian cancer single-cell RNA-seq cohorts.",
  "b, Sensitivity analysis of candidate malignant-epithelial attribution using CNV-like epithelial definitions in GSE184880. The dashed line indicates 25% of all HGSOC GPNMB-positive cells.",
  "c, Patient-wise epithelial versus non-epithelial source fractions across GSE184880 and GSE118828.",
  "d, Spatial transcriptomic validation in GSE211956 Visium samples, showing dominant niche programs among GPNMB-high spots and median Spearman correlations between GPNMB and spatial program scores across samples.",
  "Together, the analyses distinguish tumor-level GPNMB expression from malignant epithelial-cell antigenicity and support cell-of-origin resolution for GPNMB CAR T target prioritization."
)

writeLines(legend, file.path(tab_dir, "Step06_figure1_legend_draft.txt"))

sink(file.path(tab_dir, "Step06_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step06 final figure and manuscript text package completed.")
message("Final key result table:")
message("  ", file.path(tab_dir, "Step06_final_key_result_table.csv"))
message("Final Figure 1:")
message("  ", file.path(fig_dir, "Step06_Final_Figure1_GPNMB_cell_of_origin_spatial_validation.png"))
message("Main text sentences:")
message("  ", file.path(tab_dir, "Step06_main_text_result_sentences.txt"))
message("Figure legend draft:")
message("  ", file.path(tab_dir, "Step06_figure1_legend_draft.txt"))
