# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 06B:
#   Cell-polished final Figure 1
#
# Fixed project directory:
#   <project root>
#
# Purpose:
#   Redraw Step06 final figure into a cleaner, publication-oriented layout:
#     A. scRNA source summary across two ovarian cancer cohorts
#     B. CNV-like malignant epithelial sensitivity summary
#     C. Spatial validation in GSE211956
#     D. Spatial GPNMB program correlations
#     E. Patient-wise epithelial vs non-epithelial source heterogeneity
#
# Design changes versus Step06:
#   - larger fonts
#   - fewer overloaded labels
#   - representative CNV sensitivity definitions in main figure
#   - worst-case/crowded full CNV sensitivity remains for supplement
#   - less empty space
#   - explicit subtitles with key percentages
#
# Main outputs:
#   <project root>/99_article_figures/
#     Step06B_Final_Figure1_Cell_polished.png
#     Step06B_Final_Figure1_Cell_polished.pdf
#     Step06B_Figure1_panels_individual/
#
# Run:
#   source("Step06B_GPNMB_CART_Cell_polished_final_figure.R")
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
panel_dir <- file.path(fig_dir, "Step06B_Figure1_panels_individual")
for (d in c(fig_dir, tab_dir, panel_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("dplyr", "tidyr", "ggplot2", "readr", "scales", "stringr", "patchwork", "forcats")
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
  library(forcats)
})

theme_set(theme_classic(base_size = 11, base_family = "Arial"))

theme_cell <- function(base_size = 11) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0, color = "grey25"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1, color = "black"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size - 1),
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
}

# -----------------------------
# 1. Inputs
# -----------------------------
files <- list(
  step01_go      = file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"),
  step01_source  = file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_HGSOC.csv"),
  step01_sample  = file.path(tab_dir, "Step01E_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv"),
  step02a_go     = file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv"),
  step02b_go     = file.path(tab_dir, "Step02B_GO_NO_GO_CNVlike_sensitivity.csv"),
  step02b_ranked = file.path(tab_dir, "Step02B_ranked_worst_case_CNVlike_GPNMB_malignant_fraction.csv"),
  step03_go      = file.path(tab_dir, "Step03A_GSE118828_GO_NO_GO_external_validation.csv"),
  step03_source  = file.path(tab_dir, "Step03A_GSE118828_GPNMB_source_fraction_high_grade.csv"),
  step03_sample  = file.path(tab_dir, "Step03A_GSE118828_GPNMB_specificity_by_high_grade_sample.csv"),
  step05_go      = file.path(tab_dir, "Step05A_GSE211956_GO_NO_GO_spatial_validation.csv"),
  step05_summary = file.path(tab_dir, "Step05A_GSE211956_spatial_GPNMB_spot_program_summary.csv"),
  step05_source  = file.path(tab_dir, "Step05A_GSE211956_GPNMB_high_spot_dominant_program_fraction.csv")
)

missing_files <- unlist(files)[!file.exists(unlist(files))]
if (length(missing_files) > 0) {
  stop(
    "Missing required inputs:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun Step01E/02A/02B/03A/05A first."
  )
}

read1 <- function(x) readr::read_csv(x, show_col_types = FALSE)

step01_go      <- read1(files$step01_go)
step01_source  <- read1(files$step01_source)
step01_sample  <- read1(files$step01_sample)
step02a_go     <- read1(files$step02a_go)
step02b_go     <- read1(files$step02b_go)
step02b_ranked <- read1(files$step02b_ranked)
step03_go      <- read1(files$step03_go)
step03_source  <- read1(files$step03_source)
step03_sample  <- read1(files$step03_sample)
step05_go      <- read1(files$step05_go)
step05_summary <- read1(files$step05_summary)
step05_source  <- read1(files$step05_source)

get_col <- function(df, nm) {
  if (nm %in% colnames(df)) df[[nm]][1] else NA
}
fmt_pct <- function(x, digits = 1) {
  ifelse(is.na(x), "NA", paste0(round(100 * as.numeric(x), digits), "%"))
}

# -----------------------------
# 2. Colors
# -----------------------------
pal_source <- c(
  "Epithelial" = "#E9A05D",
  "Myeloid/TAM" = "#249C8C",
  "Fibroblast/stromal" = "#4E7FA3",
  "Other non-epithelial" = "#B8B8B8",
  "CNV-like malignant epithelial" = "#8B1E3F",
  "CNV-low epithelial" = "#E76F51"
)

pal_binary <- c(
  "Epithelial" = "#E9A05D",
  "Non-epithelial" = "#249C8C"
)

pal_spatial <- c(
  "Epithelial_tumor" = "#E9A05D",
  "Myeloid_TAM" = "#249C8C",
  "Fibroblast_stromal" = "#4E7FA3",
  "Endothelial" = "#8FBF6A",
  "Lymphoid" = "#7A5195",
  "Unassigned" = "#B8B8B8"
)

# -----------------------------
# 3. Panel A: scRNA source summary
# -----------------------------
map_sc <- function(x) {
  case_when(
    x == "Epithelial" ~ "Epithelial",
    x == "Myeloid_TAM" ~ "Myeloid/TAM",
    x == "Fibroblast_Stromal" ~ "Fibroblast/stromal",
    TRUE ~ "Other non-epithelial"
  )
}

sc184 <- step01_source %>%
  transmute(
    cohort = "GSE184880\nHGSOC",
    source = map_sc(major_cell_class),
    fraction = fraction_among_HGSOC_GPNMB_pos
  ) %>%
  group_by(cohort, source) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc118 <- step03_source %>%
  transmute(
    cohort = "GSE118828\nHG serous",
    source = map_sc(major_cell_class),
    fraction = fraction_among_high_grade_GPNMB_pos
  ) %>%
  group_by(cohort, source) %>%
  summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc_source <- bind_rows(sc184, sc118) %>%
  mutate(
    source = factor(source, levels = c("Epithelial", "Myeloid/TAM", "Fibroblast/stromal", "Other non-epithelial")),
    cohort = factor(cohort, levels = c("GSE184880\nHGSOC", "GSE118828\nHG serous"))
  )

pA <- ggplot(sc_source, aes(x = cohort, y = fraction, fill = source)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.25) +
  geom_text(
    data = sc_source %>% group_by(cohort) %>% summarise(y = 1.04, .groups = "drop"),
    aes(x = cohort, y = y, label = ""),
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = pal_source, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.08), expand = c(0, 0)) +
  labs(
    title = "GPNMB+ cells are frequently non-epithelial",
    subtitle = paste0(
      "Non-epithelial: ",
      fmt_pct(get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
      " in GSE184880; ",
      fmt_pct(get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")),
      " in GSE118828"
    ),
    x = NULL,
    y = "Fraction among GPNMB+ cells",
    fill = NULL
  ) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  )

ggsave(file.path(panel_dir, "Step06B_Fig1A_scRNA_source_summary.png"), pA, width = 5.6, height = 4.5, dpi = 450)
ggsave(file.path(panel_dir, "Step06B_Fig1A_scRNA_source_summary.pdf"), pA, width = 5.6, height = 4.5)

# -----------------------------
# 4. Panel B: CNV-like sensitivity, simplified main version
# -----------------------------
# Keep representative definitions plus all worst-case definitions above 5%.
sens <- step02b_ranked %>%
  mutate(
    definition_group = case_when(
      definition_type == "normal_reference_quantile" ~ "Normal-reference",
      definition_type == "hgsoc_top_burden" ~ "HGSOC top-burden",
      definition_type == "max_arm_z" ~ "Max-arm deviation",
      TRUE ~ definition_type
    )
  )

# Representative definitions for main figure
rep_names <- c(
  "Max arm |z|>=1.5",
  "HGSOC top 40% burden",
  "HGSOC top 20% burden",
  "HGSOC top 10% burden",
  "Normal q80 + arms>=1",
  "Normal q90 + arms>=2",
  "Normal q95 + arms>=3"
)

sens_main <- sens %>%
  filter(display_name %in% rep_names |
           malignant_epithelial_fraction_among_HGSOC_GPNMB_positive >= 0.05) %>%
  distinct(display_name, .keep_all = TRUE) %>%
  arrange(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive) %>%
  mutate(
    display_name = factor(display_name, levels = display_name),
    label_pct = percent(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, accuracy = 0.1)
  )

write_csv(sens_main, file.path(tab_dir, "Step06B_CNVlike_sensitivity_main_figure_definitions.csv"))

pB <- ggplot(sens_main, aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.35, color = "grey35") +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), color = "#8B1E3F", alpha = 0.9) +
  geom_text(aes(label = label_pct), nudge_x = 0.018, size = 3.1, family = "Arial", hjust = 0) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.32), expand = c(0, 0)) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(2.0, 6.0), name = "Epithelial cells\ncalled malignant") +
  labs(
    title = "Malignant epithelial attribution remains limited",
    subtitle = paste0(
      "Worst case: ",
      fmt_pct(get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions")),
      "; median: ",
      fmt_pct(get_col(step02b_go, "median_malignant_fraction_across_sensitivity_definitions"))
    ),
    x = "Candidate malignant-epithelial fraction among GPNMB+ cells",
    y = NULL
  ) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(size = 9)
  )

ggsave(file.path(panel_dir, "Step06B_Fig1B_CNVlike_sensitivity_simplified.png"), pB, width = 6.5, height = 4.8, dpi = 450)
ggsave(file.path(panel_dir, "Step06B_Fig1B_CNVlike_sensitivity_simplified.pdf"), pB, width = 6.5, height = 4.8)

# Full sensitivity as supplemental
sens_full <- sens %>%
  arrange(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive) %>%
  mutate(display_name = factor(display_name, levels = display_name))

pB_full <- ggplot(sens_full, aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.35, color = "grey35") +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), color = "#8B1E3F", alpha = 0.85) +
  facet_grid(definition_group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.32), expand = c(0, 0)) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.2, 5.2), name = "Epithelial cells\ncalled malignant") +
  labs(
    title = "Full CNV-like sensitivity analysis",
    x = "Candidate malignant-epithelial fraction among GPNMB+ cells",
    y = NULL
  ) +
  theme_cell(10) +
  theme(
    strip.text.y = element_text(angle = 0, hjust = 0),
    axis.text.y = element_text(size = 7),
    legend.position = "bottom"
  )

ggsave(file.path(fig_dir, "Step06B_SuppFig_full_CNVlike_sensitivity.png"), pB_full, width = 8.5, height = 8.5, dpi = 450)
ggsave(file.path(fig_dir, "Step06B_SuppFig_full_CNVlike_sensitivity.pdf"), pB_full, width = 8.5, height = 8.5)

# -----------------------------
# 5. Panel C: spatial source summary
# -----------------------------
spatial_source <- step05_source %>%
  mutate(
    dominant_spatial_program = factor(
      dominant_spatial_program,
      levels = c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned")
    )
  )

pC <- ggplot(spatial_source, aes(x = "", y = fraction_among_GPNMB_high_spots, fill = dominant_spatial_program)) +
  geom_col(width = 0.58, color = "white", linewidth = 0.25) +
  coord_flip() +
  scale_fill_manual(values = pal_spatial, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.03), expand = c(0, 0)) +
  labs(
    title = "GPNMB-high spots are microenvironment-program dominant",
    subtitle = paste0(
      "Microenvironment-program: ",
      fmt_pct(get_col(step05_go, "microenvironment_program_fraction_among_GPNMB_high_spots")),
      "; epithelial-program: ",
      fmt_pct(get_col(step05_go, "epithelial_program_fraction_among_GPNMB_high_spots"))
    ),
    x = NULL,
    y = "Fraction among GPNMB-high Visium spots",
    fill = NULL
  ) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(panel_dir, "Step06B_Fig1C_spatial_source_summary.png"), pC, width = 6.0, height = 3.6, dpi = 450)
ggsave(file.path(panel_dir, "Step06B_Fig1C_spatial_source_summary.pdf"), pC, width = 6.0, height = 3.6)

# -----------------------------
# 6. Panel D: spatial correlation
# -----------------------------
sp_cor <- step05_summary %>%
  mutate(
    program = factor(program, levels = rev(program)),
    label = sprintf("%.2f", median_spearman_rho)
  )

pD <- ggplot(sp_cor, aes(x = median_spearman_rho, y = program)) +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey40") +
  geom_col(width = 0.65, fill = "#249C8C") +
  geom_text(aes(label = label), hjust = -0.15, size = 3.2, family = "Arial") +
  scale_x_continuous(limits = c(min(-0.03, min(sp_cor$median_spearman_rho, na.rm = TRUE) - 0.02),
                                max(sp_cor$median_spearman_rho, na.rm = TRUE) + 0.06),
                     expand = c(0, 0)) +
  labs(
    title = "GPNMB correlates most with the TAM spatial program",
    subtitle = paste0(
      "Top program: ",
      get_col(step05_go, "top_GPNMB_correlated_program"),
      "; median rho = ",
      round(as.numeric(get_col(step05_go, "top_GPNMB_correlated_program_median_rho")), 3)
    ),
    x = "Median Spearman rho across Visium samples",
    y = NULL
  ) +
  theme_cell(11)

ggsave(file.path(panel_dir, "Step06B_Fig1D_spatial_correlation.png"), pD, width = 5.2, height = 3.6, dpi = 450)
ggsave(file.path(panel_dir, "Step06B_Fig1D_spatial_correlation.pdf"), pD, width = 5.2, height = 3.6)

# -----------------------------
# 7. Panel E: patient-wise source heterogeneity
# -----------------------------
pt184 <- step01_sample %>%
  transmute(
    cohort = "GSE184880",
    sample = short_sample,
    epithelial = epithelial_compartment_fraction_among_GPNMB_pos,
    non_epithelial = microenvironment_fraction_among_GPNMB_pos
  )

pt118 <- step03_sample %>%
  transmute(
    cohort = "GSE118828",
    sample = sample_label,
    epithelial = epithelial_fraction_among_GPNMB_pos,
    non_epithelial = microenvironment_fraction_among_GPNMB_pos
  )

pt_raw <- bind_rows(pt184, pt118)

pt_removed <- pt_raw %>%
  filter(is.na(epithelial) | is.na(non_epithelial))
write_csv(pt_removed, file.path(tab_dir, "Step06B_patientwise_samples_removed_due_to_NA.csv"))

pt <- pt_raw %>%
  filter(!is.na(epithelial), !is.na(non_epithelial)) %>%
  group_by(cohort) %>%
  arrange(desc(non_epithelial), .by_group = TRUE) %>%
  mutate(sample = factor(sample, levels = unique(sample))) %>%
  ungroup() %>%
  pivot_longer(cols = c(epithelial, non_epithelial), names_to = "source", values_to = "fraction") %>%
  mutate(
    source = recode(source, epithelial = "Epithelial", non_epithelial = "Non-epithelial"),
    source = factor(source, levels = c("Epithelial", "Non-epithelial"))
  )

pE <- ggplot(pt, aes(x = sample, y = fraction, fill = source)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal_binary) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.02), expand = c(0, 0)) +
  labs(
    title = "Patient-wise GPNMB source heterogeneity",
    x = NULL,
    y = "Fraction among GPNMB+ cells",
    fill = NULL
  ) +
  theme_cell(11) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, size = 8)
  )

ggsave(file.path(panel_dir, "Step06B_Fig1E_patientwise_source_heterogeneity.png"), pE, width = 10.0, height = 4.1, dpi = 450)
ggsave(file.path(panel_dir, "Step06B_Fig1E_patientwise_source_heterogeneity.pdf"), pE, width = 10.0, height = 4.1)

# -----------------------------
# 8. Final combined figure
# -----------------------------
# Layout:
#   top row: A | C
#   middle row: B | D
#   bottom row: E full width
final_fig <- (pA | pC) /
             (pB | pD) /
             pE +
  plot_layout(
    widths = c(1.05, 1.0),
    heights = c(1.0, 1.25, 1.0)
  ) +
  plot_annotation(
    title = "Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(family = "Arial", face = "bold", size = 15, hjust = 0.5),
      plot.tag = element_text(family = "Arial", face = "bold", size = 13)
    )
  )

ggsave(file.path(fig_dir, "Step06B_Final_Figure1_Cell_polished.png"), final_fig, width = 13.5, height = 14.0, dpi = 500)
ggsave(file.path(fig_dir, "Step06B_Final_Figure1_Cell_polished.pdf"), final_fig, width = 13.5, height = 14.0)

# -----------------------------
# 9. Updated figure legend and text
# -----------------------------
legend <- c(
  "Figure 1 | Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer.",
  "",
  "A, Cellular sources of GPNMB-positive cells in GSE184880 HGSOC and GSE118828 high-grade serous ovarian cancer single-cell RNA-seq cohorts.",
  "B, Representative CNV-like epithelial sensitivity definitions in GSE184880. The x-axis shows the candidate malignant-epithelial fraction among all HGSOC GPNMB-positive cells. The dashed line indicates 25%. The full sensitivity analysis is provided as a supplementary figure.",
  "C, Dominant spatial niche programs among GPNMB-high spots in GSE211956 Visium HGSOC samples.",
  "D, Median Spearman correlations between GPNMB expression and spatial program scores across GSE211956 samples.",
  "E, Patient-wise epithelial versus non-epithelial source fractions among GPNMB-positive cells across GSE184880 and GSE118828.",
  "",
  "Together, these analyses separate tumor-level GPNMB expression from malignant epithelial-cell antigenicity and support cell-of-origin resolution for GPNMB CAR T target prioritization in HGSOC."
)

writeLines(legend, file.path(tab_dir, "Step06B_figure1_legend_polished.txt"))

text <- c(
  "MAIN CLAIM",
  "GPNMB remains a potentially actionable antigen, but in HGSOC its expression is frequently carried by macrophage and stromal compartments rather than being restricted to malignant epithelial cells. Therefore, GPNMB CAR T target prioritization should distinguish tumor-level expression from malignant-cell antigenicity.",
  "",
  "RESULT SENTENCE 1",
  paste0(
    "In GSE184880, only ",
    fmt_pct(get_col(step01_go, "epithelial_compartment_fraction_among_HGSOC_GPNMB_positive")),
    " of GPNMB-positive HGSOC cells were epithelial, whereas ",
    fmt_pct(get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
    " were non-epithelial, including ",
    fmt_pct(get_col(step01_go, "myeloid_TAM_fraction_among_HGSOC_GPNMB_positive")),
    " myeloid/TAM and ",
    fmt_pct(get_col(step01_go, "fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive")),
    " fibroblast/stromal cells."
  ),
  "",
  "RESULT SENTENCE 2",
  paste0(
    "Across CNV-like threshold sensitivity definitions, the maximum candidate malignant-epithelial attribution was ",
    fmt_pct(get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions")),
    " and the median was ",
    fmt_pct(get_col(step02b_go, "median_malignant_fraction_across_sensitivity_definitions")),
    ", indicating that the malignant-cell contribution to the GPNMB-positive pool remained limited under representative and worst-case definitions."
  ),
  "",
  "RESULT SENTENCE 3",
  paste0(
    "In GSE118828, ",
    fmt_pct(get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")),
    " of high-grade serous GPNMB-positive cells were non-epithelial, supporting an independent but cohort-variable microenvironment contribution."
  ),
  "",
  "RESULT SENTENCE 4",
  paste0(
    "In GSE211956 Visium samples, ",
    fmt_pct(get_col(step05_go, "microenvironment_program_fraction_among_GPNMB_high_spots")),
    " of GPNMB-high spots were microenvironment-program dominant, and GPNMB correlated most strongly with the ",
    get_col(step05_go, "top_GPNMB_correlated_program"),
    " spatial program."
  )
)

writeLines(text, file.path(tab_dir, "Step06B_polished_main_text_sentences.txt"))

sink(file.path(tab_dir, "Step06B_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step06B Cell-polished final figure completed.")
message("Final polished figure:")
message("  ", file.path(fig_dir, "Step06B_Final_Figure1_Cell_polished.png"))
message("Individual panels:")
message("  ", panel_dir)
message("Legend:")
message("  ", file.path(tab_dir, "Step06B_figure1_legend_polished.txt"))
message("Main text sentences:")
message("  ", file.path(tab_dir, "Step06B_polished_main_text_sentences.txt"))
