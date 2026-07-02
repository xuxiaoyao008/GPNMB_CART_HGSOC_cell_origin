# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 02B:
#   CNV-like threshold sensitivity / worst-case analysis
#
# Fixed project directory:
#   <project root>
#
# Why this step:
#   Step02A gave an extremely strong result:
#     CNV-like malignant epithelial GPNMB+ fraction = 0%.
#   This could be biologically meaningful, but for a Cell Matters Arising
#   we must prove it is not just caused by an overly strict CNV-like threshold.
#
# Step02B therefore asks:
#   Under multiple liberal-to-stringent malignant-epithelial definitions,
#   how much of the HGSOC GPNMB+ pool can be attributed to malignant-like
#   epithelial cells?
#
# Main inputs:
#   <project root>/02_processed_data/
#     Step02A_GSE184880_seurat_GPNMB_CNVlike_refined.rds
#   <project root>/99_article_tables/
#     Step02A_epithelial_CNVlike_scores_by_cell.csv
#
# Main outputs:
#   <project root>/99_article_tables/
#     Step02B_CNVlike_threshold_sensitivity_summary.csv
#     Step02B_GO_NO_GO_CNVlike_sensitivity.csv
#
#   <project root>/99_article_figures/
#     Step02B_Fig1K_CNVlike_definition_sensitivity.png/pdf
#     Step02B_Fig1L_CNVlike_definition_by_sample_sensitivity.png/pdf
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
proc_dir <- file.path(root_dir, "02_processed_data")
for (d in c(fig_dir, tab_dir, proc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("Seurat", "dplyr", "tidyr", "ggplot2", "readr", "scales", "stringr")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(scales)
  library(stringr)
})

theme_set(theme_classic(base_size = 10))

# -----------------------------
# 1. Load Step02A outputs
# -----------------------------
step02a_rds <- file.path(proc_dir, "Step02A_GSE184880_seurat_GPNMB_CNVlike_refined.rds")
epi_score_csv <- file.path(tab_dir, "Step02A_epithelial_CNVlike_scores_by_cell.csv")
step02a_go_csv <- file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv")

if (!file.exists(step02a_rds)) {
  stop("Missing Step02A RDS:\n", step02a_rds, "\nRun Step02A first.")
}
if (!file.exists(epi_score_csv)) {
  stop("Missing epithelial CNV-like score table:\n", epi_score_csv, "\nRun Step02A first.")
}

message("Loading Step02A object:")
message("  ", step02a_rds)
seu <- readRDS(step02a_rds)

epi <- read_csv(epi_score_csv, show_col_types = FALSE)

if (file.exists(step02a_go_csv)) {
  step02a_go <- read_csv(step02a_go_csv, show_col_types = FALSE)
} else {
  step02a_go <- NULL
}

required_epi_cols <- c(
  "cell", "condition", "short_sample", "GPNMB_pos", "GPNMB_expr",
  "cnv_like_burden", "n_altered_arms_abs_z_ge_1p5", "max_abs_arm_z"
)

missing_cols <- setdiff(required_epi_cols, colnames(epi))
if (length(missing_cols) > 0) {
  stop("Step02A epithelial table is missing columns: ", paste(missing_cols, collapse = ", "))
}

meta <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    major_cell_class = as.character(major_cell_class),
    condition = as.character(condition),
    short_sample = as.character(short_sample),
    GPNMB_pos = as.logical(GPNMB_pos)
  )

total_hgsoc_gpnmb_pos <- meta %>%
  filter(condition == "HGSOC") %>%
  summarise(n = sum(GPNMB_pos, na.rm = TRUE)) %>%
  pull(n)

microenvironment_gpnmb_pos <- meta %>%
  filter(condition == "HGSOC") %>%
  summarise(n = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE)) %>%
  pull(n)

epithelial_upper_bound_gpnmb_pos <- meta %>%
  filter(condition == "HGSOC") %>%
  summarise(n = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE)) %>%
  pull(n)

message("HGSOC GPNMB+ total: ", total_hgsoc_gpnmb_pos)
message("Epithelial upper-bound GPNMB+ count: ", epithelial_upper_bound_gpnmb_pos)
message("Microenvironment GPNMB+ count: ", microenvironment_gpnmb_pos)

epi <- epi %>%
  mutate(
    GPNMB_pos = as.logical(GPNMB_pos),
    condition = as.character(condition),
    short_sample = as.character(short_sample)
  )

normal_epi <- epi %>% filter(condition == "Normal")
hgsoc_epi <- epi %>% filter(condition == "HGSOC")

if (nrow(normal_epi) < 50) {
  stop("Too few normal epithelial reference cells in Step02A table.")
}
if (nrow(hgsoc_epi) < 50) {
  stop("Too few HGSOC epithelial cells in Step02A table.")
}

# -----------------------------
# 2. Build sensitivity definitions
# -----------------------------
normal_quantiles <- c(0.80, 0.85, 0.90, 0.95, 0.975)
altered_cutoffs <- c(1, 2, 3)
top_fracs <- c(0.05, 0.10, 0.20, 0.30, 0.40)

definition_list <- list()

# A) Normal-reference burden threshold + altered-arm cutoff
for (q in normal_quantiles) {
  threshold <- as.numeric(quantile(normal_epi$cnv_like_burden, q, na.rm = TRUE))
  for (narm in altered_cutoffs) {
    def_name <- paste0("NormalRef_q", round(q * 1000) / 10, "_arms", narm)
    definition_list[[def_name]] <- list(
      definition_type = "normal_reference_quantile",
      definition_name = def_name,
      display_name = paste0("Normal q", round(q * 100), " + arms>=", narm),
      burden_threshold = threshold,
      altered_arm_cutoff = narm,
      top_fraction = NA_real_,
      malignant_cells = hgsoc_epi %>%
        filter(cnv_like_burden >= threshold, n_altered_arms_abs_z_ge_1p5 >= narm) %>%
        pull(cell)
    )
  }
}

# B) HGSOC epithelial top-X% burden: deliberately liberal worst-case definition.
for (tf in top_fracs) {
  threshold <- as.numeric(quantile(hgsoc_epi$cnv_like_burden, 1 - tf, na.rm = TRUE))
  def_name <- paste0("HGSOC_top", round(tf * 100), "pct_burden")
  definition_list[[def_name]] <- list(
    definition_type = "hgsoc_top_burden",
    definition_name = def_name,
    display_name = paste0("HGSOC top ", round(tf * 100), "% burden"),
    burden_threshold = threshold,
    altered_arm_cutoff = NA_real_,
    top_fraction = tf,
    malignant_cells = hgsoc_epi %>%
      filter(cnv_like_burden >= threshold) %>%
      pull(cell)
  )
}

# C) Max-arm deviation definition.
max_z_cutoffs <- c(1.5, 2.0, 2.5)
for (mz in max_z_cutoffs) {
  def_name <- paste0("MaxArmZ_ge_", gsub("\\.", "p", as.character(mz)))
  definition_list[[def_name]] <- list(
    definition_type = "max_arm_z",
    definition_name = def_name,
    display_name = paste0("Max arm |z|>=", mz),
    burden_threshold = NA_real_,
    altered_arm_cutoff = NA_real_,
    top_fraction = NA_real_,
    malignant_cells = hgsoc_epi %>%
      filter(max_abs_arm_z >= mz) %>%
      pull(cell)
  )
}

# -----------------------------
# 3. Summarise each sensitivity definition
# -----------------------------
summarise_definition <- function(def) {
  malignant_cells <- unique(def$malignant_cells)
  malignant_gpnmb_cells <- intersect(
    malignant_cells,
    hgsoc_epi %>% filter(GPNMB_pos) %>% pull(cell)
  )

  tibble(
    definition_type = def$definition_type,
    definition_name = def$definition_name,
    display_name = def$display_name,
    burden_threshold = def$burden_threshold,
    altered_arm_cutoff = def$altered_arm_cutoff,
    top_fraction = def$top_fraction,

    HGSOC_epithelial_cells_classified_malignant = length(malignant_cells),
    fraction_of_HGSOC_epithelial_cells_classified_malignant = length(malignant_cells) / nrow(hgsoc_epi),

    HGSOC_GPNMB_pos_total = total_hgsoc_gpnmb_pos,
    malignant_epithelial_GPNMB_pos = length(malignant_gpnmb_cells),
    malignant_epithelial_fraction_among_HGSOC_GPNMB_positive = length(malignant_gpnmb_cells) / total_hgsoc_gpnmb_pos,

    epithelial_upper_bound_GPNMB_pos = epithelial_upper_bound_gpnmb_pos,
    epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive = epithelial_upper_bound_gpnmb_pos / total_hgsoc_gpnmb_pos,

    microenvironment_GPNMB_pos = microenvironment_gpnmb_pos,
    microenvironment_fraction_among_HGSOC_GPNMB_positive = microenvironment_gpnmb_pos / total_hgsoc_gpnmb_pos,

    residual_non_malignant_source_fraction = 1 - length(malignant_gpnmb_cells) / total_hgsoc_gpnmb_pos
  )
}

sensitivity_summary <- bind_rows(lapply(definition_list, summarise_definition)) %>%
  arrange(definition_type, desc(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive))

write_csv(sensitivity_summary, file.path(tab_dir, "Step02B_CNVlike_threshold_sensitivity_summary.csv"))

# -----------------------------
# 4. Patient-wise sensitivity table for representative definitions
# -----------------------------
representative_defs <- c(
  "NormalRef_q80_arms1",
  "NormalRef_q90_arms2",
  "NormalRef_q95_arms3",
  "HGSOC_top10pct_burden",
  "HGSOC_top20pct_burden",
  "HGSOC_top40pct_burden",
  "MaxArmZ_ge_1p5"
)
representative_defs <- intersect(representative_defs, names(definition_list))

patient_sens <- lapply(representative_defs, function(nm) {
  def <- definition_list[[nm]]
  malignant_cells <- unique(def$malignant_cells)

  meta %>%
    filter(condition == "HGSOC", GPNMB_pos) %>%
    group_by(short_sample) %>%
    summarise(
      HGSOC_GPNMB_pos_sample_total = n(),
      malignant_candidate_GPNMB_pos = sum(cell %in% malignant_cells),
      malignant_candidate_fraction_among_sample_GPNMB_positive =
        malignant_candidate_GPNMB_pos / HGSOC_GPNMB_pos_sample_total,
      .groups = "drop"
    ) %>%
    mutate(
      definition_name = def$definition_name,
      display_name = def$display_name
    )
}) %>%
  bind_rows()

write_csv(patient_sens, file.path(tab_dir, "Step02B_CNVlike_threshold_sensitivity_by_sample.csv"))

# -----------------------------
# 5. GO/NO-GO sensitivity conclusion
# -----------------------------
max_liberal <- sensitivity_summary %>%
  filter(definition_type %in% c("hgsoc_top_burden", "max_arm_z", "normal_reference_quantile")) %>%
  summarise(
    max_malignant_fraction_across_all_definitions =
      max(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE),
    median_malignant_fraction_across_all_definitions =
      median(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE),
    min_microenvironment_fraction =
      min(microenvironment_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE),
    n_definitions_tested = n()
  )

go_no_go <- tibble(
  HGSOC_GPNMB_pos_total = total_hgsoc_gpnmb_pos,
  epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive =
    epithelial_upper_bound_gpnmb_pos / total_hgsoc_gpnmb_pos,
  microenvironment_fraction_among_HGSOC_GPNMB_positive =
    microenvironment_gpnmb_pos / total_hgsoc_gpnmb_pos,
  max_malignant_fraction_across_sensitivity_definitions =
    max_liberal$max_malignant_fraction_across_all_definitions,
  median_malignant_fraction_across_sensitivity_definitions =
    max_liberal$median_malignant_fraction_across_all_definitions,
  n_CNVlike_definitions_tested = max_liberal$n_definitions_tested,
  preliminary_classification = case_when(
    max_malignant_fraction_across_sensitivity_definitions < 0.25 &
      microenvironment_fraction_among_HGSOC_GPNMB_positive > 0.60 ~
      "Robust microenvironment-dominant GPNMB signal under CNV-like sensitivity analysis",
    max_malignant_fraction_across_sensitivity_definitions >= 0.25 &
      max_malignant_fraction_across_sensitivity_definitions <= 0.50 ~
      "Sensitive to malignant-epithelial definition; use target-state stratification framing",
    max_malignant_fraction_across_sensitivity_definitions > 0.50 ~
      "Malignant-epithelial contribution can dominate under liberal definitions; external validation required before claiming microenvironment-dominance",
    TRUE ~ "Unclear"
  ),
  recommendation = case_when(
    grepl("Robust microenvironment", preliminary_classification) ~
      "Proceed: include Step02B as robustness analysis. Next add an external ovarian cancer cohort and/or CopyKAT/inferCNV.",
    grepl("target-state", preliminary_classification) ~
      "Proceed cautiously: avoid overclaiming microenvironment-dominance; frame as malignant-cell specificity stratification.",
    grepl("external validation", preliminary_classification) ~
      "Pause: run external validation before writing the Cell Matters Arising.",
    TRUE ~ "Review outputs manually."
  )
)

write_csv(go_no_go, file.path(tab_dir, "Step02B_GO_NO_GO_CNVlike_sensitivity.csv"))

# -----------------------------
# 6. Figures
# -----------------------------
plot_df <- sensitivity_summary %>%
  mutate(
    definition_group = case_when(
      definition_type == "normal_reference_quantile" ~ "Normal-reference thresholds",
      definition_type == "hgsoc_top_burden" ~ "HGSOC top-burden thresholds",
      definition_type == "max_arm_z" ~ "Max-arm deviation thresholds",
      TRUE ~ definition_type
    ),
    display_name = factor(display_name, levels = display_name[order(definition_type, malignant_epithelial_fraction_among_HGSOC_GPNMB_positive)])
  )

p_sens <- ggplot(
  plot_df,
  aes(x = malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, y = display_name)
) +
  geom_vline(xintercept = 0.25, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0.50, linetype = "dotted", linewidth = 0.3) +
  geom_point(aes(size = fraction_of_HGSOC_epithelial_cells_classified_malignant), alpha = 0.85) +
  facet_grid(definition_group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, max(0.55, max(plot_df$malignant_epithelial_fraction_among_HGSOC_GPNMB_positive, na.rm = TRUE) * 1.05))) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.5, 6), name = "HGSOC epithelial\ncalled malignant") +
  labs(
    title = "Sensitivity of GPNMB malignant-cell attribution to CNV-like definitions",
    subtitle = "Dashed line, 25%; dotted line, 50% of all HGSOC GPNMB-positive cells",
    x = "Candidate malignant-epithelial fraction among HGSOC GPNMB-positive cells",
    y = NULL
  ) +
  theme(
    strip.background = element_blank(),
    strip.text.y = element_text(angle = 0, hjust = 0),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Step02B_Fig1K_CNVlike_definition_sensitivity.png"), p_sens, width = 8.8, height = 8.5, dpi = 450)
ggsave(file.path(fig_dir, "Step02B_Fig1K_CNVlike_definition_sensitivity.pdf"), p_sens, width = 8.8, height = 8.5)

patient_plot <- patient_sens %>%
  mutate(
    display_name = factor(display_name, levels = unique(display_name)),
    short_sample = factor(short_sample, levels = paste0("HGSOC", 1:7))
  )

p_patient <- ggplot(
  patient_plot,
  aes(x = short_sample, y = display_name, fill = malignant_candidate_fraction_among_sample_GPNMB_positive)
) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    labels = percent_format(accuracy = 1),
    limits = c(0, max(0.50, max(patient_plot$malignant_candidate_fraction_among_sample_GPNMB_positive, na.rm = TRUE))),
    oob = scales::squish,
    name = "Candidate malignant\nfraction"
  ) +
  labs(
    title = "Patient-wise sensitivity of GPNMB malignant-cell attribution",
    x = NULL,
    y = NULL
  ) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Step02B_Fig1L_CNVlike_definition_by_sample_sensitivity.png"), p_patient, width = 8.2, height = 4.8, dpi = 450)
ggsave(file.path(fig_dir, "Step02B_Fig1L_CNVlike_definition_by_sample_sensitivity.pdf"), p_patient, width = 8.2, height = 4.8)

# Also export a compact ranked table for easy reading
ranked <- sensitivity_summary %>%
  select(
    definition_type, display_name,
    HGSOC_epithelial_cells_classified_malignant,
    fraction_of_HGSOC_epithelial_cells_classified_malignant,
    malignant_epithelial_GPNMB_pos,
    malignant_epithelial_fraction_among_HGSOC_GPNMB_positive,
    microenvironment_fraction_among_HGSOC_GPNMB_positive
  ) %>%
  arrange(desc(malignant_epithelial_fraction_among_HGSOC_GPNMB_positive))

write_csv(ranked, file.path(tab_dir, "Step02B_ranked_worst_case_CNVlike_GPNMB_malignant_fraction.csv"))

sink(file.path(tab_dir, "Step02B_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step02B CNV-like threshold sensitivity analysis completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step02B_GO_NO_GO_CNVlike_sensitivity.csv"))
message("  ", file.path(tab_dir, "Step02B_ranked_worst_case_CNVlike_GPNMB_malignant_fraction.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step02B_Fig1K_CNVlike_definition_sensitivity.png"))
message("  ", file.path(fig_dir, "Step02B_Fig1L_CNVlike_definition_by_sample_sensitivity.png"))
