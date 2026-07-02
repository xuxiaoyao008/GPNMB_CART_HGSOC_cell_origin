# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 02A:
#   CNV-like malignant epithelial refinement for GSE184880 HGSOC
#
# Fixed project directory:
#   <project root>
#
# Why this step:
#   Step01E showed GPNMB is microenvironment-dominant in HGSOC, but
#   epithelial cells were marker-defined, not CNV-proven malignant.
#   Step02A refines HGSOC epithelial cells into:
#     1) CNV-like malignant epithelial
#     2) CNV-low / normal-like epithelial
#   using normal epithelial cells as reference and chromosome-arm
#   transcriptomic dosage deviation scores.
#
# This is a fast, robust CNV-like refinement. It is not a full copy-number
# caller like CopyKAT/inferCNV, but it provides an article-useful
# intermediate check and helps decide whether to proceed to heavier CNV tools.
#
# Main input:
#   <project root>/02_processed_data/
#     Step01E_GSE184880_seurat_GPNMB_cell_origin_annotated.rds
#
# Main outputs:
#   <project root>/99_article_tables/
#     Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv
#     Step02A_GPNMB_source_fraction_after_CNVlike_refinement_HGSOC.csv
#     Step02A_epithelial_CNVlike_scores_by_cell.csv
#
#   <project root>/99_article_figures/
#     Step02A_Fig1G_GPNMB_source_after_CNVlike_refinement_HGSOC.png/pdf
#     Step02A_Fig1H_GPNMB_source_after_CNVlike_refinement_by_sample.png/pdf
#     Step02A_Fig1I_epithelial_CNVlike_burden_distribution.png/pdf
#     Step02A_Fig1J_chromosome_arm_CNVlike_heatmap.png/pdf
# ============================================================

options(stringsAsFactors = FALSE)
options(timeout = 3600)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
proc_dir <- file.path(root_dir, "02_processed_data")
for (d in c(fig_dir, tab_dir, proc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "dplyr", "tidyr", "ggplot2",
  "readr", "scales", "stringr", "msigdbr"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(scales)
  library(stringr)
  library(msigdbr)
})

theme_set(theme_classic(base_size = 10))

# -----------------------------
# 1. Load Step01E object
# -----------------------------
step01e_rds <- file.path(proc_dir, "Step01E_GSE184880_seurat_GPNMB_cell_origin_annotated.rds")

if (file.exists(step01e_rds)) {
  message("Loading Step01E annotated Seurat object:")
  message("  ", step01e_rds)
  seu <- readRDS(step01e_rds)
} else if (exists("seu")) {
  message("Step01E RDS not found; using current in-memory object `seu`.")
} else {
  stop(
    "Cannot find Step01E annotated object and no in-memory `seu` exists.\n",
    "Expected file:\n", step01e_rds, "\n",
    "Run Step01E first."
  )
}

DefaultAssay(seu) <- "RNA"
message("Object loaded: ", ncol(seu), " cells x ", nrow(seu), " genes")

required_meta <- c("condition", "short_sample", "major_cell_class", "GPNMB_pos", "GPNMB_expr")
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop(
    "Missing Step01E metadata columns: ", paste(missing_meta, collapse = ", "), "\n",
    "Run Step01E first."
  )
}

# -----------------------------
# 2. Seurat v5 layer helpers
# -----------------------------
assay_obj <- seu[["RNA"]]
layers_available <- SeuratObject::Layers(assay_obj)
data_layers <- grep("^data(\\.|$)", layers_available, value = TRUE)

if (length(data_layers) == 0) {
  stop("No data.* layers found in RNA assay. Available layers: ", paste(layers_available, collapse = ", "))
}

message("Data layers to use:")
message("  ", paste(data_layers, collapse = ", "))

get_one_layer <- function(obj, layer_name, assay = "RNA") {
  mat <- SeuratObject::LayerData(
    object = obj[[assay]],
    layer = layer_name,
    fast = FALSE
  )

  if (ncol(mat) == nrow(obj) && nrow(mat) != nrow(obj)) {
    mat <- Matrix::t(mat)
  }

  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Layer ", layer_name, " lacks rownames/colnames after LayerData(fast=FALSE).")
  }

  mat
}

score_gene_set_for_cells_across_layers <- function(obj, genes, layers, cells, assay = "RNA") {
  out <- rep(NA_real_, length(cells))
  names(out) <- cells

  for (lyr in layers) {
    mat <- get_one_layer(obj, lyr, assay = assay)

    cells_layer <- intersect(cells, colnames(mat))
    if (length(cells_layer) == 0) {
      rm(mat)
      gc()
      next
    }

    genes_present <- intersect(genes, rownames(mat))
    if (length(genes_present) >= 5) {
      out[cells_layer] <- as.numeric(Matrix::colMeans(mat[genes_present, cells_layer, drop = FALSE]))
    } else {
      out[cells_layer] <- NA_real_
    }

    rm(mat)
    gc()
  }

  out
}

# -----------------------------
# 3. Build chromosome-arm gene sets using MSigDB C1 positional sets
# -----------------------------
message("Loading MSigDB C1 positional gene sets through msigdbr...")

msig_formals <- names(formals(msigdbr::msigdbr))
msig_c1 <- tryCatch({
  if ("collection" %in% msig_formals) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = "C1")
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", category = "C1")
  }
}, error = function(e) {
  stop(
    "Failed to load MSigDB C1 gene sets via msigdbr.\n",
    "Error: ", conditionMessage(e), "\n",
    "If this is an internet/package issue, install msigdbr manually and rerun."
  )
})

if (!all(c("gs_name", "gene_symbol") %in% colnames(msig_c1))) {
  stop("msigdbr output does not contain expected columns gs_name and gene_symbol.")
}

arm_gene_map <- msig_c1 %>%
  mutate(
    gs_upper = toupper(gs_name),
    arm_raw = stringr::str_extract(gs_upper, "CHR([0-9]{1,2}|X|Y)[PQ]"),
    arm = tolower(gsub("^CHR", "chr", arm_raw))
  ) %>%
  filter(!is.na(arm)) %>%
  filter(grepl("^chr([1-9]|1[0-9]|2[0-2])[pq]$", arm)) %>%
  distinct(arm, gene_symbol)

# Force canonical order chr1p, chr1q, ..., chr22p, chr22q
canonical_arms <- as.vector(t(outer(paste0("chr", 1:22), c("p", "q"), paste0)))

arm_sets <- split(arm_gene_map$gene_symbol, arm_gene_map$arm)
arm_sets <- arm_sets[intersect(canonical_arms, names(arm_sets))]
arm_sets <- lapply(arm_sets, unique)

# Keep only arms with enough genes present in the expression matrix.
genes_in_obj <- rownames(seu)
arm_gene_counts <- data.frame(
  arm = names(arm_sets),
  n_msig_genes = vapply(arm_sets, length, integer(1)),
  n_genes_in_object = vapply(arm_sets, function(g) length(intersect(g, genes_in_obj)), integer(1))
)

write_csv(arm_gene_counts, file.path(tab_dir, "Step02A_chromosome_arm_gene_counts.csv"))

arm_sets <- arm_sets[arm_gene_counts$n_genes_in_object >= 30]
if (length(arm_sets) < 20) {
  stop(
    "Too few chromosome arms have >=30 genes in the object. Available arms: ",
    length(arm_sets), ". Check gene symbols or msigdbr."
  )
}

message("Chromosome arms retained: ", length(arm_sets))

# -----------------------------
# 4. Select epithelial cells and reference normal epithelial cells
# -----------------------------
meta0 <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    major_cell_class = as.character(major_cell_class),
    condition = as.character(condition),
    short_sample = as.character(short_sample)
  )

epithelial_cells <- meta0 %>%
  filter(major_cell_class == "Epithelial") %>%
  pull(cell)

normal_epi_cells <- meta0 %>%
  filter(condition == "Normal", major_cell_class == "Epithelial") %>%
  pull(cell)

hgsoc_epi_cells <- meta0 %>%
  filter(condition == "HGSOC", major_cell_class == "Epithelial") %>%
  pull(cell)

message("Epithelial cells total: ", length(epithelial_cells))
message("Normal epithelial reference cells: ", length(normal_epi_cells))
message("HGSOC epithelial cells: ", length(hgsoc_epi_cells))

if (length(normal_epi_cells) < 50) {
  stop(
    "Too few normal epithelial reference cells (", length(normal_epi_cells), ").\n",
    "CNV-like normalization would be unstable. Consider lowering marker threshold or using all normal epithelial/stromal reference."
  )
}
if (length(hgsoc_epi_cells) < 50) {
  stop("Too few HGSOC epithelial cells for CNV-like refinement.")
}

# -----------------------------
# 5. Compute chromosome-arm expression scores in epithelial cells
# -----------------------------
message("Computing chromosome-arm expression scores for epithelial cells...")

arm_score_mat <- matrix(NA_real_, nrow = length(epithelial_cells), ncol = length(arm_sets))
rownames(arm_score_mat) <- epithelial_cells
colnames(arm_score_mat) <- names(arm_sets)

for (arm in names(arm_sets)) {
  message("  scoring arm: ", arm)
  arm_score_mat[, arm] <- score_gene_set_for_cells_across_layers(
    obj = seu,
    genes = arm_sets[[arm]],
    layers = data_layers,
    cells = epithelial_cells,
    assay = "RNA"
  )[epithelial_cells]
}

# Remove arms with excessive missingness
arm_missing <- colMeans(is.na(arm_score_mat))
keep_arms <- names(arm_missing)[arm_missing < 0.10]
arm_score_mat <- arm_score_mat[, keep_arms, drop = FALSE]

if (ncol(arm_score_mat) < 20) {
  stop("Too few usable arms after missingness filtering: ", ncol(arm_score_mat))
}

# Replace remaining NA with arm median
for (j in seq_len(ncol(arm_score_mat))) {
  arm_score_mat[is.na(arm_score_mat[, j]), j] <- median(arm_score_mat[, j], na.rm = TRUE)
}

# Reference z-score using normal epithelial cells
ref_cells <- intersect(normal_epi_cells, rownames(arm_score_mat))
ref_mean <- apply(arm_score_mat[ref_cells, , drop = FALSE], 2, mean, na.rm = TRUE)
ref_sd   <- apply(arm_score_mat[ref_cells, , drop = FALSE], 2, sd, na.rm = TRUE)
ref_sd[is.na(ref_sd) | ref_sd < 1e-6] <- median(ref_sd[ref_sd >= 1e-6], na.rm = TRUE)

arm_z_mat <- sweep(arm_score_mat, 2, ref_mean, "-")
arm_z_mat <- sweep(arm_z_mat, 2, ref_sd, "/")

cnv_burden <- rowMeans(abs(arm_z_mat), na.rm = TRUE)
n_altered_arms <- rowSums(abs(arm_z_mat) >= 1.5, na.rm = TRUE)
max_abs_arm_z <- apply(abs(arm_z_mat), 1, max, na.rm = TRUE)

normal_burden <- cnv_burden[ref_cells]
threshold_q95 <- as.numeric(quantile(normal_burden, 0.95, na.rm = TRUE))
threshold_mad <- median(normal_burden, na.rm = TRUE) + 3 * mad(normal_burden, constant = 1.4826, na.rm = TRUE)
cnv_threshold <- max(threshold_q95, threshold_mad, na.rm = TRUE)

message("CNV-like burden threshold:")
message("  normal epithelial q95 = ", signif(threshold_q95, 4))
message("  normal epithelial median + 3*MAD = ", signif(threshold_mad, 4))
message("  final threshold = ", signif(cnv_threshold, 4))

epi_score_df <- meta0 %>%
  filter(cell %in% epithelial_cells) %>%
  select(cell, condition, short_sample, seurat_clusters, major_cell_class, GPNMB_pos, GPNMB_expr) %>%
  mutate(
    cnv_like_burden = cnv_burden[cell],
    n_altered_arms_abs_z_ge_1p5 = n_altered_arms[cell],
    max_abs_arm_z = max_abs_arm_z[cell],
    cnv_like_status = case_when(
      condition == "HGSOC" &
        cnv_like_burden >= cnv_threshold &
        n_altered_arms_abs_z_ge_1p5 >= 3 ~ "CNV-like malignant epithelial",
      condition == "HGSOC" ~ "CNV-low / normal-like epithelial",
      condition == "Normal" ~ "Normal epithelial reference",
      TRUE ~ "Other epithelial"
    )
  )

write_csv(epi_score_df, file.path(tab_dir, "Step02A_epithelial_CNVlike_scores_by_cell.csv"))
saveRDS(arm_score_mat, file.path(proc_dir, "Step02A_epithelial_arm_expression_scores.rds"))
saveRDS(arm_z_mat, file.path(proc_dir, "Step02A_epithelial_arm_z_scores.rds"))

# -----------------------------
# 6. Refine GPNMB source categories
# -----------------------------
cnv_status_map <- epi_score_df$cnv_like_status
names(cnv_status_map) <- epi_score_df$cell

meta_refined <- meta0 %>%
  mutate(
    epithelial_cnv_like_status = ifelse(cell %in% names(cnv_status_map), cnv_status_map[cell], NA_character_),
    refined_GPNMB_source = case_when(
      condition == "HGSOC" & major_cell_class == "Epithelial" & epithelial_cnv_like_status == "CNV-like malignant epithelial" ~
        "CNV-like malignant epithelial",
      condition == "HGSOC" & major_cell_class == "Epithelial" & epithelial_cnv_like_status == "CNV-low / normal-like epithelial" ~
        "CNV-low / normal-like epithelial",
      condition == "HGSOC" & major_cell_class == "Myeloid_TAM" ~ "Myeloid/TAM",
      condition == "HGSOC" & major_cell_class == "Fibroblast_Stromal" ~ "Fibroblast/stromal",
      condition == "HGSOC" & major_cell_class == "Mesothelial" ~ "Mesothelial",
      condition == "HGSOC" & major_cell_class == "Endothelial" ~ "Endothelial",
      condition == "HGSOC" & major_cell_class %in% c("T_NK", "B_Plasma", "Mast") ~ "Lymphoid/mast",
      condition == "HGSOC" ~ "Other/unassigned",
      TRUE ~ NA_character_
    )
  )

# Add to Seurat metadata and save
seu$epithelial_cnv_like_status <- meta_refined$epithelial_cnv_like_status[match(colnames(seu), meta_refined$cell)]
seu$refined_GPNMB_source <- meta_refined$refined_GPNMB_source[match(colnames(seu), meta_refined$cell)]

hgsoc_gpnmb_refined <- meta_refined %>%
  filter(condition == "HGSOC", GPNMB_pos)

source_refined <- hgsoc_gpnmb_refined %>%
  count(refined_GPNMB_source, name = "GPNMB_pos_cells") %>%
  mutate(fraction_among_HGSOC_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)) %>%
  arrange(desc(fraction_among_HGSOC_GPNMB_pos))

write_csv(source_refined, file.path(tab_dir, "Step02A_GPNMB_source_fraction_after_CNVlike_refinement_HGSOC.csv"))

source_refined_by_sample <- hgsoc_gpnmb_refined %>%
  count(short_sample, refined_GPNMB_source, name = "GPNMB_pos_cells") %>%
  group_by(short_sample) %>%
  mutate(fraction_among_sample_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)) %>%
  ungroup()

write_csv(source_refined_by_sample, file.path(tab_dir, "Step02A_GPNMB_source_fraction_after_CNVlike_refinement_by_HGSOC_sample.csv"))

# GO/NO-GO summary
overall_refined <- meta_refined %>%
  filter(condition == "HGSOC") %>%
  summarise(
    total_HGSOC_cells = n(),
    HGSOC_GPNMB_pos_total = sum(GPNMB_pos, na.rm = TRUE),

    epithelial_GPNMB_pos_upper_bound = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE),
    CNVlike_malignant_epithelial_GPNMB_pos = sum(GPNMB_pos & refined_GPNMB_source == "CNV-like malignant epithelial", na.rm = TRUE),
    CNVlow_epithelial_GPNMB_pos = sum(GPNMB_pos & refined_GPNMB_source == "CNV-low / normal-like epithelial", na.rm = TRUE),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE),
    myeloid_TAM_GPNMB_pos = sum(GPNMB_pos & refined_GPNMB_source == "Myeloid/TAM", na.rm = TRUE),
    fibroblast_stromal_GPNMB_pos = sum(GPNMB_pos & refined_GPNMB_source == "Fibroblast/stromal", na.rm = TRUE),

    epithelial_upper_bound_fraction_among_HGSOC_GPNMB_positive = epithelial_GPNMB_pos_upper_bound / HGSOC_GPNMB_pos_total,
    CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive = CNVlike_malignant_epithelial_GPNMB_pos / HGSOC_GPNMB_pos_total,
    CNVlow_epithelial_fraction_among_HGSOC_GPNMB_positive = CNVlow_epithelial_GPNMB_pos / HGSOC_GPNMB_pos_total,
    microenvironment_fraction_among_HGSOC_GPNMB_positive = microenvironment_GPNMB_pos / HGSOC_GPNMB_pos_total,
    myeloid_TAM_fraction_among_HGSOC_GPNMB_positive = myeloid_TAM_GPNMB_pos / HGSOC_GPNMB_pos_total,
    fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive = fibroblast_stromal_GPNMB_pos / HGSOC_GPNMB_pos_total
  ) %>%
  mutate(
    normal_epithelial_reference_cells = length(normal_epi_cells),
    HGSOC_epithelial_cells = length(hgsoc_epi_cells),
    chromosome_arms_used = ncol(arm_z_mat),
    CNVlike_burden_threshold = cnv_threshold,
    preliminary_classification = case_when(
      CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive < 0.25 &
        microenvironment_fraction_among_HGSOC_GPNMB_positive > 0.60 ~
        "Strong microenvironment-dominant GPNMB signal after CNV-like epithelial refinement",
      CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive >= 0.25 &
        CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive <= 0.50 ~
        "Mixed malignant-epithelial and microenvironment GPNMB signal after CNV-like refinement",
      CNVlike_malignant_epithelial_fraction_among_HGSOC_GPNMB_positive > 0.50 ~
        "CNV-like malignant-epithelial-dominant GPNMB signal",
      TRUE ~ "Unclear"
    ),
    recommendation = case_when(
      grepl("Strong microenvironment", preliminary_classification) ~
        "Proceed: this strengthens the Cell Matters Arising angle. Frame GPNMB as microenvironment-dominant rather than malignant-cell-restricted in HGSOC.",
      grepl("Mixed", preliminary_classification) ~
        "Proceed cautiously: frame as malignant-vs-microenvironment target-state stratification.",
      grepl("malignant-epithelial-dominant", preliminary_classification) ~
        "Do not prioritize this angle without external validation; this result weakens the challenge.",
      TRUE ~
        "Review CNV-like thresholds and external validation."
    ),
    note = "CNV-like malignant epithelial classification is based on chromosome-arm transcriptomic dosage deviations relative to normal epithelial reference cells. This is a fast refinement; CopyKAT/inferCNV or published malignant annotations should be added as Step02B/Step03 if proceeding to submission."
  )

write_csv(overall_refined, file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv"))

# -----------------------------
# 7. Figures
# -----------------------------
refined_levels <- c(
  "CNV-like malignant epithelial",
  "CNV-low / normal-like epithelial",
  "Myeloid/TAM",
  "Fibroblast/stromal",
  "Endothelial",
  "Mesothelial",
  "Lymphoid/mast",
  "Other/unassigned"
)

source_refined_plot <- source_refined %>%
  mutate(refined_GPNMB_source = factor(refined_GPNMB_source, levels = rev(refined_levels)))

p_refined <- ggplot(source_refined_plot, aes(x = "", y = fraction_among_HGSOC_GPNMB_pos, fill = refined_GPNMB_source)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  coord_flip() +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "GPNMB-positive cell source after CNV-like epithelial refinement",
    subtitle = "HGSOC epithelial cells refined by chromosome-arm transcriptomic dosage deviation",
    x = NULL,
    y = "Fraction among HGSOC GPNMB-positive cells",
    fill = "Refined source"
  ) +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(fig_dir, "Step02A_Fig1G_GPNMB_source_after_CNVlike_refinement_HGSOC.png"), p_refined, width = 8.3, height = 3.0, dpi = 450)
ggsave(file.path(fig_dir, "Step02A_Fig1G_GPNMB_source_after_CNVlike_refinement_HGSOC.pdf"), p_refined, width = 8.3, height = 3.0)

sample_binary <- hgsoc_gpnmb_refined %>%
  mutate(
    source_binary = ifelse(
      refined_GPNMB_source == "CNV-like malignant epithelial",
      "CNV-like malignant epithelial",
      "Other GPNMB sources"
    )
  ) %>%
  count(short_sample, source_binary, name = "GPNMB_pos_cells") %>%
  group_by(short_sample) %>%
  mutate(fraction_among_sample_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)) %>%
  ungroup()

p_sample <- ggplot(sample_binary, aes(x = short_sample, y = fraction_among_sample_GPNMB_pos, fill = source_binary)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Patient-wise malignant-cell specificity of GPNMB after CNV-like refinement",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = NULL
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(file.path(fig_dir, "Step02A_Fig1H_GPNMB_source_after_CNVlike_refinement_by_sample.png"), p_sample, width = 7.0, height = 4.1, dpi = 450)
ggsave(file.path(fig_dir, "Step02A_Fig1H_GPNMB_source_after_CNVlike_refinement_by_sample.pdf"), p_sample, width = 7.0, height = 4.1)

epi_score_df_plot <- epi_score_df %>%
  mutate(
    epithelial_group = case_when(
      condition == "Normal" ~ "Normal epithelial",
      cnv_like_status == "CNV-like malignant epithelial" ~ "HGSOC CNV-like malignant epithelial",
      cnv_like_status == "CNV-low / normal-like epithelial" ~ "HGSOC CNV-low epithelial",
      TRUE ~ "Other epithelial"
    ),
    epithelial_group = factor(
      epithelial_group,
      levels = c("Normal epithelial", "HGSOC CNV-low epithelial", "HGSOC CNV-like malignant epithelial")
    )
  ) %>%
  filter(!is.na(epithelial_group))

p_burden <- ggplot(epi_score_df_plot, aes(x = epithelial_group, y = cnv_like_burden)) +
  geom_violin(width = 0.8, linewidth = 0.25, trim = TRUE) +
  geom_boxplot(width = 0.16, outlier.size = 0.15, linewidth = 0.25) +
  geom_hline(yintercept = cnv_threshold, linetype = "dashed", linewidth = 0.35) +
  labs(
    title = "CNV-like chromosome-arm burden in epithelial cells",
    subtitle = paste0("Dashed line: normal epithelial threshold = ", signif(cnv_threshold, 3)),
    x = NULL,
    y = "Mean absolute chromosome-arm z-score"
  ) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

ggsave(file.path(fig_dir, "Step02A_Fig1I_epithelial_CNVlike_burden_distribution.png"), p_burden, width = 7.2, height = 4.5, dpi = 450)
ggsave(file.path(fig_dir, "Step02A_Fig1I_epithelial_CNVlike_burden_distribution.pdf"), p_burden, width = 7.2, height = 4.5)

# Arm-level heatmap: group-average z-score
epi_group_map <- epi_score_df_plot$epithelial_group
names(epi_group_map) <- epi_score_df_plot$cell

z_df <- as.data.frame(arm_z_mat[intersect(names(epi_group_map), rownames(arm_z_mat)), , drop = FALSE]) %>%
  tibble::rownames_to_column("cell") %>%
  mutate(epithelial_group = as.character(epi_group_map[cell])) %>%
  pivot_longer(cols = all_of(colnames(arm_z_mat)), names_to = "chromosome_arm", values_to = "arm_z") %>%
  group_by(epithelial_group, chromosome_arm) %>%
  summarise(mean_arm_z = mean(arm_z, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    epithelial_group = factor(
      epithelial_group,
      levels = c("Normal epithelial", "HGSOC CNV-low epithelial", "HGSOC CNV-like malignant epithelial")
    ),
    chromosome_arm = factor(chromosome_arm, levels = colnames(arm_z_mat))
  )

p_heat <- ggplot(z_df, aes(x = chromosome_arm, y = epithelial_group, fill = mean_arm_z)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradient2(
    low = "#2C7BB6",
    mid = "white",
    high = "#D7191C",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish,
    name = "Mean arm\nz-score"
  ) +
  labs(
    title = "Chromosome-arm transcriptomic dosage deviation",
    x = NULL,
    y = NULL
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    axis.text.y = element_text(size = 9),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Step02A_Fig1J_chromosome_arm_CNVlike_heatmap.png"), p_heat, width = 10.5, height = 3.2, dpi = 450)
ggsave(file.path(fig_dir, "Step02A_Fig1J_chromosome_arm_CNVlike_heatmap.pdf"), p_heat, width = 10.5, height = 3.2)

# -----------------------------
# 8. Save updated object and session
# -----------------------------
saveRDS(seu, file.path(proc_dir, "Step02A_GSE184880_seurat_GPNMB_CNVlike_refined.rds"))

sink(file.path(tab_dir, "Step02A_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step02A CNV-like malignant epithelial refinement completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step02A_GO_NO_GO_after_CNVlike_malignant_refinement.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step02A_Fig1G_GPNMB_source_after_CNVlike_refinement_HGSOC.png"))
message("  ", file.path(fig_dir, "Step02A_Fig1H_GPNMB_source_after_CNVlike_refinement_by_sample.png"))
message("  ", file.path(fig_dir, "Step02A_Fig1I_epithelial_CNVlike_burden_distribution.png"))
