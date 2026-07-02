# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 06E:
#   Figure 1 compact no-y-title revision (v3)
#
# Fixed project directory:
#   <project root>
#
# Purpose:
#   Compact revision after Step06D review:
#   Remove vertical Y-axis titles from the main combined figure because patchwork
#   places them too far from the axes. Put the fraction meaning into titles/subtitles.
#
#   Fix visual issues identified after Step06C/06D review:
#     1) Y-axis titles too far from axes
#     2) panel title / tag readability
#     3) cohort order in patient-wise panel
#     4) compact legends
#     5) better spacing and ordering in spatial-correlation panel
#
# Main outputs:
#   <project root>/99_article_figures/
#     Step06E_Final_Figure1_Cell_polished_v2.png
#     Step06E_Final_Figure1_Cell_polished_v2.pdf
#
# Run:
#   source("Step06E_GPNMB_CART_Figure1_visual_QC_revision_v2.R")
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
panel_dir <- file.path(fig_dir, "Step06E_Figure1_panels_individual")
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

theme_set(theme_classic(base_size = 11))

theme_cell <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.0, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1.0, hjust = 0, color = "grey25"),
      axis.title.x = element_text(size = base_size, margin = margin(t = 5)),
      axis.title.y = element_blank(),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.line = element_line(linewidth = 0.4, color = "black"),
      axis.ticks = element_line(linewidth = 0.35, color = "black"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      legend.key.size = grid::unit(0.35, "cm"),
      legend.spacing.x = grid::unit(0.15, "cm"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      plot.margin = margin(4, 5, 4, 5)
    )
}

# -----------------------------
# Inputs
# -----------------------------
files <- list(
  step01_go      = file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"),
  step01_source  = file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_HGSOC.csv"),
  step01_sample  = file.path(tab_dir, "Step01E_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv"),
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
if (length(missing_files) > 0) stop("Missing required inputs:\n", paste(missing_files, collapse = "\n"))

read1 <- function(x) readr::read_csv(x, show_col_types = FALSE)
step01_go      <- read1(files$step01_go)
step01_source  <- read1(files$step01_source)
step01_sample  <- read1(files$step01_sample)
step02b_go     <- read1(files$step02b_go)
step02b_ranked <- read1(files$step02b_ranked)
step03_go      <- read1(files$step03_go)
step03_source  <- read1(files$step03_source)
step03_sample  <- read1(files$step03_sample)
step05_go      <- read1(files$step05_go)
step05_summary <- read1(files$step05_summary)
step05_source  <- read1(files$step05_source)

get_col <- function(df, nm) if (nm %in% colnames(df)) df[[nm]][1] else NA
fmt_pct <- function(x, digits = 1) ifelse(is.na(x), "NA", paste0(round(100 * as.numeric(x), digits), "%"))

pal_source <- c(
  "Epithelial" = "#E9A05D",
  "Myeloid/TAM" = "#249C8C",
  "Fibroblast/stromal" = "#4E7FA3",
  "Other non-epithelial" = "#B8B8B8"
)
pal_binary <- c("Epithelial" = "#E9A05D", "Non-epithelial" = "#249C8C")
pal_spatial <- c(
  "Epithelial_tumor" = "#E9A05D",
  "Myeloid_TAM" = "#249C8C",
  "Fibroblast_stromal" = "#4E7FA3",
  "Endothelial" = "#8FBF6A",
  "Lymphoid" = "#7A5195",
  "Unassigned" = "#B8B8B8"
)

# -----------------------------
# Panel A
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
  transmute(cohort = "GSE184880\nHGSOC", source = map_sc(major_cell_class), fraction = fraction_among_HGSOC_GPNMB_pos) %>%
  group_by(cohort, source) %>% summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc118 <- step03_source %>%
  transmute(cohort = "GSE118828\nHG serous", source = map_sc(major_cell_class), fraction = fraction_among_high_grade_GPNMB_pos) %>%
  group_by(cohort, source) %>% summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop")

sc_source <- bind_rows(sc184, sc118) %>%
  mutate(
    source = factor(source, levels = c("Epithelial", "Myeloid/TAM", "Fibroblast/stromal", "Other non-epithelial")),
    cohort = factor(cohort, levels = c("GSE184880\nHGSOC", "GSE118828\nHG serous"))
  )

pA <- ggplot(sc_source, aes(x = cohort, y = fraction, fill = source)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = pal_source, drop = TRUE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.02), expand = c(0, 0)) +
  labs(
    title = "GPNMB+ cell-source fractions",
    subtitle = paste0("Fraction among GPNMB+ cells; non-epithelial: ", fmt_pct(get_col(step01_go, "microenvironment_fraction_among_HGSOC_GPNMB_positive")),
                      " in GSE184880; ", fmt_pct(get_col(step03_go, "microenvironment_fraction_among_high_grade_GPNMB_positive")),
                      " in GSE118828"),
    x = NULL, y = NULL, fill = NULL
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  )

# -----------------------------
# Panel B
# -----------------------------
sens <- step02b_ranked %>%
  mutate(
    definition_group = case_when(
      definition_type == "normal_reference_quantile" ~ "Normal-reference",
      definition_type == "hgsoc_top_burden" ~ "HGSOC top-burden",
      definition_type == "max_arm_z" ~ "Max-arm deviation",
      TRUE ~ definition_type
    )
  )

rep_names <- c(
  "Max arm |z|>=1.5",
  "Max arm |z|>=2",
  "HGSOC top 40% burden",
  "HGSOC top 20% burden",
  "HGSOC top 10% burden",
  "Normal q80 + arms>=1",
  "Normal q90 + arms>=2",
  "Normal q95 + arms>=3"
)

sens_main <- sens %>%
  filter(display_name %in% rep_names | malignant_epithelial_fraction_among_HGSOC_GPNMB_positive >= 0.05) %>%
  distinct(display_name, .keep_all = TRUE) %>%
  arrange(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive) %>%
  mutate(
    display_name = factor(display_name, levels = display_name),
    label_pct = percent(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, accuracy = 0.1)
  )

pB <- ggplot(sens_main, aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.35, color = "grey35") +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), color = "#8B1E3F", alpha = 0.9) +
  geom_text(aes(label = label_pct), nudge_x = 0.015, size = 3.0, hjust = 0) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.32), expand = c(0, 0)) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(2.0, 5.5), name = "Epithelial cells\ncalled malignant") +
  labs(
    title = "Malignant epithelial attribution remains limited",
    subtitle = paste0("Worst case: ", fmt_pct(get_col(step02b_go, "max_malignant_fraction_across_sensitivity_definitions")),
                      "; median: ", fmt_pct(get_col(step02b_go, "median_malignant_fraction_across_sensitivity_definitions"))),
    x = "Candidate malignant-epithelial fraction among GPNMB+ cells",
    y = NULL
  ) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(size = 8.8)
  )

# -----------------------------
# Panel C
# -----------------------------
spatial_source <- step05_source %>%
  filter(!is.na(fraction_among_GPNMB_high_spots)) %>%
  mutate(
    dominant_spatial_program = factor(
      dominant_spatial_program,
      levels = c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned")
    )
  )

# keep legend for present categories only
present_levels <- as.character(unique(spatial_source$dominant_spatial_program))
present_levels <- c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned")[c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned") %in% present_levels]
spatial_source$dominant_spatial_program <- factor(spatial_source$dominant_spatial_program, levels = present_levels)

pC <- ggplot(spatial_source, aes(x = "", y = fraction_among_GPNMB_high_spots, fill = dominant_spatial_program)) +
  geom_col(width = 0.58, color = "white", linewidth = 0.25) +
  coord_flip() +
  scale_fill_manual(values = pal_spatial[present_levels], drop = TRUE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.02), expand = c(0, 0)) +
  labs(
    title = "GPNMB-high spatial-program fractions",
    subtitle = paste0("Fraction among GPNMB-high Visium spots; microenvironment-program: ", fmt_pct(get_col(step05_go, "microenvironment_program_fraction_among_GPNMB_high_spots")),
                      "; epithelial-program: ", fmt_pct(get_col(step05_go, "epithelial_program_fraction_among_GPNMB_high_spots"))),
    x = NULL, y = NULL, fill = NULL
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_cell(11) +
  theme(
    legend.position = "bottom",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

# -----------------------------
# Panel D
# -----------------------------
sp_cor <- step05_summary %>%
  filter(!is.na(median_spearman_rho)) %>%
  arrange(desc(median_spearman_rho)) %>%
  mutate(
    program = factor(program, levels = rev(program)),
    label = sprintf("%.2f", median_spearman_rho)
  )

x_min <- min(0, min(sp_cor$median_spearman_rho, na.rm = TRUE)) - 0.03
x_max <- max(sp_cor$median_spearman_rho, na.rm = TRUE) + 0.05

pD <- ggplot(sp_cor, aes(x = median_spearman_rho, y = program)) +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey40") +
  geom_col(width = 0.65, fill = "#249C8C") +
  geom_text(aes(label = label),
            hjust = ifelse(sp_cor$median_spearman_rho >= 0, -0.15, 1.15),
            size = 3.1) +
  scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
  labs(
    title = "GPNMB correlates most with the TAM spatial program",
    subtitle = paste0("Top program: ", get_col(step05_go, "top_GPNMB_correlated_program"),
                      "; median rho = ", round(as.numeric(get_col(step05_go, "top_GPNMB_correlated_program_median_rho")), 3)),
    x = "Median Spearman rho across Visium samples",
    y = NULL
  ) +
  theme_cell(11)

# -----------------------------
# Panel E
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
pt_removed <- pt_raw %>% filter(is.na(epithelial) | is.na(non_epithelial))
write_csv(pt_removed, file.path(tab_dir, "Step06E_patientwise_samples_removed_due_to_NA.csv"))

# discovery cohort first, then validation
pt_ordered <- bind_rows(
  pt_raw %>% filter(cohort == "GSE184880") %>% filter(!is.na(epithelial), !is.na(non_epithelial)) %>% arrange(desc(non_epithelial)),
  pt_raw %>% filter(cohort == "GSE118828") %>% filter(!is.na(epithelial), !is.na(non_epithelial)) %>% arrange(desc(non_epithelial))
)

pt_plot <- pt_ordered %>%
  group_by(cohort) %>%
  mutate(sample = factor(sample, levels = unique(sample))) %>%
  ungroup() %>%
  pivot_longer(cols = c(epithelial, non_epithelial), names_to = "source", values_to = "fraction") %>%
  mutate(
    source = recode(source, epithelial = "Epithelial", non_epithelial = "Non-epithelial"),
    source = factor(source, levels = c("Epithelial", "Non-epithelial")),
    cohort = factor(cohort, levels = c("GSE184880", "GSE118828"))
  )

pE <- ggplot(pt_plot, aes(x = sample, y = fraction, fill = source)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal_binary, drop = TRUE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.02), expand = c(0, 0)) +
  labs(
    title = "Patient-wise GPNMB+ cell-source fractions",
    x = NULL,
    y = NULL,
    fill = NULL
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_cell(11) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 40, hjust = 1, size = 8.2),
    strip.text = element_text(face = "bold", size = 10)
  )

# Save panels
ggsave(file.path(panel_dir, "Step06E_Fig1A_scRNA_source_summary.png"), pA, width = 5.7, height = 4.5, dpi = 500)
ggsave(file.path(panel_dir, "Step06E_Fig1B_CNVlike_sensitivity_simplified.png"), pB, width = 6.6, height = 4.9, dpi = 500)
ggsave(file.path(panel_dir, "Step06E_Fig1C_spatial_source_summary.png"), pC, width = 6.0, height = 3.8, dpi = 500)
ggsave(file.path(panel_dir, "Step06E_Fig1D_spatial_correlation.png"), pD, width = 5.4, height = 3.8, dpi = 500)
ggsave(file.path(panel_dir, "Step06E_Fig1E_patientwise_source_heterogeneity.png"), pE, width = 10.2, height = 4.2, dpi = 500)

# Combined figure
final_fig <- (pA | pC) /
             (pB | pD) /
             pE +
  plot_layout(widths = c(1.05, 1.0), heights = c(1.0, 1.15, 1.05)) +
  plot_annotation(
    title = "Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
      plot.tag = element_text(face = "bold", size = 13)
    )
  )

ggsave(file.path(fig_dir, "Step06E_Final_Figure1_Cell_polished_v3_compact.png"), final_fig, width = 13.2, height = 12.8, dpi = 550, bg = "white")
ggsave(file.path(fig_dir, "Step06E_Final_Figure1_Cell_polished_v3_compact.pdf"), final_fig, width = 13.2, height = 12.8)

# QC notes
qc_notes <- c(
  "Step06E visual QC changes:",
  "1. Removed vertical Y-axis titles from the combined main figure because patchwork placed them too far from axes.",
  "2. Moved fraction meaning into panel titles/subtitles.",
  "3. Kept discovery cohort (GSE184880) first, then validation cohort (GSE118828).",
  "4. Simplified and compacted legends; removed unused spatial legend categories.",
  "5. Tightened panel margins and reduced combined figure height."
)
writeLines(qc_notes, file.path(tab_dir, "Step06E_visual_QC_notes.txt"))

sink(file.path(tab_dir, "Step06E_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step06E visual QC revision completed.")
message("Final figure:")
message("  ", file.path(fig_dir, "Step06E_Final_Figure1_Cell_polished_v3_compact.png"))
message("QC notes:")
message("  ", file.path(tab_dir, "Step06E_visual_QC_notes.txt"))
