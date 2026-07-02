# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 01E CONTINUE ONLY:
#   Seurat v5 multilayer-safe continuation from current in-memory `seu`
#
# Why Step01E:
#   Your object contains sample-specific layers:
#     counts.Normal1 ... counts.HGSOC7
#     data.Normal1 ... data.HGSOC7
#   Step01D accidentally selected only data.Normal1, giving 6105 cells.
#   This version reads ALL data.* / counts.* layers and maps values back
#   to the full 53,077-cell object by cell names.
#
# IMPORTANT:
#   Do NOT restart R before running this.
#   Run this immediately in the same R session where `seu` already exists.
#
# Fixed project directory:
#   <project root>
#
# Main outputs:
#   <project root>/99_article_tables/Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv
#   <project root>/99_article_figures/Step01E_Fig1C_GPNMB_positive_source_fraction_HGSOC.png
#   <project root>/99_article_figures/Step01E_Fig1D_GPNMB_source_by_sample_HGSOC.png
# ============================================================

options(stringsAsFactors = FALSE)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")
proc_dir <- file.path(root_dir, "02_processed_data")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("Seurat", "SeuratObject", "Matrix", "dplyr", "tidyr", "ggplot2", "patchwork", "readr", "scales")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(scales)
})

theme_set(theme_classic(base_size = 10))

if (!exists("seu")) {
  stop(
    "Object `seu` is not found in the current R session.\n",
    "Do not restart R. This Step01E script is designed to continue from the current Step01C/01D session.\n",
    "If you already restarted R, rerun Step01C until after UMAP, then run Step01E."
  )
}

DefaultAssay(seu) <- "RNA"
message("Found in-memory Seurat object: ", ncol(seu), " cells x ", nrow(seu), " genes")

assay_obj <- seu[["RNA"]]
layers_available <- SeuratObject::Layers(assay_obj)
message("Available RNA layers: ", paste(layers_available, collapse = ", "))

data_layers   <- grep("^data(\\.|$)", layers_available, value = TRUE)
counts_layers <- grep("^counts(\\.|$)", layers_available, value = TRUE)

if (length(data_layers) == 0) {
  stop("No data.* layers found. Available layers: ", paste(layers_available, collapse = ", "))
}
if (length(counts_layers) == 0) {
  stop("No counts.* layers found. Available layers: ", paste(layers_available, collapse = ", "))
}

message("Data layers to use: ", paste(data_layers, collapse = ", "))
message("Count layers to use: ", paste(counts_layers, collapse = ", "))

# -----------------------------
# Helper: read one layer robustly
# -----------------------------
get_one_layer <- function(obj, layer_name, assay = "RNA") {
  mat <- SeuratObject::LayerData(
    object = obj[[assay]],
    layer = layer_name,
    fast = FALSE
  )

  # Expected: genes/features x cells.
  # Repair if transposed.
  if (ncol(mat) == nrow(obj) && nrow(mat) != nrow(obj)) {
    mat <- Matrix::t(mat)
  }

  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Layer ", layer_name, " lacks rownames/colnames after LayerData(fast=FALSE).")
  }

  mat
}

# -----------------------------
# Helper: create full-length gene vector across all layers
# -----------------------------
get_gene_vector_across_layers <- function(obj, gene, layers, assay = "RNA") {
  out <- rep(0, ncol(obj))
  names(out) <- colnames(obj)

  for (lyr in layers) {
    mat <- get_one_layer(obj, lyr, assay = assay)

    cells <- intersect(colnames(mat), colnames(obj))
    if (length(cells) == 0) {
      warning("No overlapping cells for layer ", lyr)
      next
    }

    if (gene %in% rownames(mat)) {
      out[cells] <- as.numeric(mat[gene, cells, drop = TRUE])
    } else {
      out[cells] <- 0
    }

    rm(mat)
    gc()
  }

  out
}

# -----------------------------
# Helper: gene-set mean score across all layers
# -----------------------------
score_gene_set_across_layers <- function(obj, genes, layers, assay = "RNA") {
  out <- rep(0, ncol(obj))
  names(out) <- colnames(obj)

  for (lyr in layers) {
    mat <- get_one_layer(obj, lyr, assay = assay)

    cells <- intersect(colnames(mat), colnames(obj))
    if (length(cells) == 0) {
      warning("No overlapping cells for layer ", lyr)
      next
    }

    genes_present <- intersect(genes, rownames(mat))
    if (length(genes_present) > 0) {
      out[cells] <- as.numeric(Matrix::colMeans(mat[genes_present, cells, drop = FALSE]))
    } else {
      out[cells] <- 0
    }

    rm(mat)
    gc()
  }

  out
}

# -----------------------------
# 1. Marker-based major cell-class annotation
# -----------------------------
marker_sets <- list(
  Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "PAX8", "MUC16", "MUC1"),
  Myeloid_TAM = c("LST1", "TYROBP", "FCER1G", "C1QA", "C1QB", "C1QC", "CD68", "CD14", "FCGR3A", "APOE"),
  T_NK = c("CD3D", "CD3E", "TRAC", "TRBC1", "NKG7", "GNLY", "PRF1", "KLRD1"),
  B_Plasma = c("MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN", "IGKC", "IGHG1"),
  Fibroblast_Stromal = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "ACTA2", "TAGLN"),
  Endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "FLT1"),
  Mesothelial = c("UPK3B", "MSLN", "WT1", "CALB2", "KRT5", "KRT17"),
  Mast = c("TPSAB1", "TPSB2", "KIT", "CPA3"),
  Cycling = c("MKI67", "TOP2A", "STMN1", "UBE2C")
)

message("Scoring marker gene sets across all data layers...")
score_df <- data.frame(cell = colnames(seu), check.names = FALSE)

for (nm in names(marker_sets)) {
  message("  scoring: ", nm)
  score_df[[paste0("score_", nm)]] <- unname(
    score_gene_set_across_layers(seu, marker_sets[[nm]], data_layers, assay = "RNA")[colnames(seu)]
  )
}
rownames(score_df) <- score_df$cell

score_cols <- grep("^score_", colnames(score_df), value = TRUE)
score_mat <- as.matrix(score_df[, score_cols, drop = FALSE])

best_idx <- max.col(score_mat, ties.method = "first")
best_score <- score_mat[cbind(seq_len(nrow(score_mat)), best_idx)]
best_class <- gsub("^score_", "", score_cols[best_idx])
best_class[best_score < 0.10] <- "Unassigned_low_marker"

seu$major_cell_class <- best_class[match(colnames(seu), score_df$cell)]
seu$major_cell_class <- factor(
  seu$major_cell_class,
  levels = c(
    "Epithelial", "Myeloid_TAM", "Fibroblast_Stromal", "Mesothelial",
    "Endothelial", "T_NK", "B_Plasma", "Mast", "Cycling", "Unassigned_low_marker"
  )
)

score_out <- cbind(
  seu@meta.data %>%
    tibble::rownames_to_column("cell") %>%
    select(cell, condition, short_sample, seurat_clusters, major_cell_class),
  score_df[match(colnames(seu), score_df$cell), score_cols, drop = FALSE]
)

write_csv(score_out, file.path(tab_dir, "Step01E_marker_scores_by_cell.csv"))

cellclass_summary <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  count(condition, short_sample, major_cell_class, name = "n_cells") %>%
  group_by(condition, short_sample) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

write_csv(cellclass_summary, file.path(tab_dir, "Step01E_cell_class_composition_by_sample.csv"))

# -----------------------------
# 2. GPNMB cell-of-origin analysis
# -----------------------------
message("Extracting GPNMB counts and normalized expression across all layers...")
gpnmb_counts <- get_gene_vector_across_layers(seu, "GPNMB", counts_layers, assay = "RNA")
gpnmb_expr   <- get_gene_vector_across_layers(seu, "GPNMB", data_layers, assay = "RNA")

if (all(is.na(gpnmb_counts)) || sum(gpnmb_counts > 0, na.rm = TRUE) == 0) {
  warning("No GPNMB-positive cells detected by counts. Check gene symbols/layers.")
}

seu$GPNMB_count <- unname(gpnmb_counts[colnames(seu)])
seu$GPNMB_expr  <- unname(gpnmb_expr[colnames(seu)])
seu$GPNMB_pos   <- seu$GPNMB_count > 0

meta <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    major_cell_class = as.character(major_cell_class),
    compartment = case_when(
      major_cell_class == "Epithelial" ~ "Epithelial compartment",
      major_cell_class %in% c("Myeloid_TAM", "Fibroblast_Stromal", "Mesothelial", "Endothelial") ~ "Microenvironment structural/myeloid",
      major_cell_class %in% c("T_NK", "B_Plasma", "Mast") ~ "Immune lymphoid/mast",
      TRUE ~ "Other/unassigned"
    ),
    is_microenvironment = major_cell_class != "Epithelial"
  )

gpnmb_by_class <- meta %>%
  group_by(condition, major_cell_class) %>%
  summarise(
    n_cells = n(),
    GPNMB_pos_cells = sum(GPNMB_pos, na.rm = TRUE),
    GPNMB_pos_fraction = mean(GPNMB_pos, na.rm = TRUE),
    mean_GPNMB_expr = mean(GPNMB_expr, na.rm = TRUE),
    median_GPNMB_expr = median(GPNMB_expr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(condition, desc(GPNMB_pos_fraction))

write_csv(gpnmb_by_class, file.path(tab_dir, "Step01E_GPNMB_expression_by_condition_and_cell_class.csv"))

hgsoc_gpnmb_pos <- meta %>%
  filter(condition == "HGSOC", GPNMB_pos)

if (nrow(hgsoc_gpnmb_pos) == 0) {
  stop("No GPNMB-positive cells detected in HGSOC after QC. This is unexpected; check data.")
}

source_fraction_hgsoc <- hgsoc_gpnmb_pos %>%
  count(major_cell_class, compartment, name = "GPNMB_pos_cells") %>%
  mutate(
    fraction_among_HGSOC_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)
  ) %>%
  arrange(desc(fraction_among_HGSOC_GPNMB_pos))

write_csv(source_fraction_hgsoc, file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_HGSOC.csv"))

source_by_sample <- hgsoc_gpnmb_pos %>%
  count(short_sample, major_cell_class, compartment, name = "GPNMB_pos_cells") %>%
  group_by(short_sample) %>%
  mutate(
    fraction_among_sample_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)
  ) %>%
  ungroup()

write_csv(source_by_sample, file.path(tab_dir, "Step01E_GPNMB_positive_source_fraction_by_HGSOC_sample.csv"))

sample_specificity <- meta %>%
  filter(condition == "HGSOC") %>%
  group_by(short_sample) %>%
  summarise(
    total_cells = n(),
    GPNMB_pos_total = sum(GPNMB_pos, na.rm = TRUE),
    epithelial_cells = sum(major_cell_class == "Epithelial", na.rm = TRUE),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE),
    epithelial_compartment_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, epithelial_GPNMB_pos / GPNMB_pos_total, NA_real_),
    microenvironment_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, microenvironment_GPNMB_pos / GPNMB_pos_total, NA_real_),
    .groups = "drop"
  )

write_csv(sample_specificity, file.path(tab_dir, "Step01E_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv"))

overall_hgsoc <- meta %>%
  filter(condition == "HGSOC") %>%
  summarise(
    total_HGSOC_cells = n(),
    HGSOC_GPNMB_pos_total = sum(GPNMB_pos, na.rm = TRUE),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE),
    myeloid_TAM_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Myeloid_TAM", na.rm = TRUE),
    fibroblast_stromal_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Fibroblast_Stromal", na.rm = TRUE),
    mesothelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Mesothelial", na.rm = TRUE),
    epithelial_compartment_fraction_among_HGSOC_GPNMB_positive = epithelial_GPNMB_pos / HGSOC_GPNMB_pos_total,
    microenvironment_fraction_among_HGSOC_GPNMB_positive = microenvironment_GPNMB_pos / HGSOC_GPNMB_pos_total,
    myeloid_TAM_fraction_among_HGSOC_GPNMB_positive = myeloid_TAM_GPNMB_pos / HGSOC_GPNMB_pos_total,
    fibroblast_stromal_fraction_among_HGSOC_GPNMB_positive = fibroblast_stromal_GPNMB_pos / HGSOC_GPNMB_pos_total,
    mesothelial_fraction_among_HGSOC_GPNMB_positive = mesothelial_GPNMB_pos / HGSOC_GPNMB_pos_total
  )

classification <- dplyr::case_when(
  overall_hgsoc$epithelial_compartment_fraction_among_HGSOC_GPNMB_positive < 0.40 &
    overall_hgsoc$microenvironment_fraction_among_HGSOC_GPNMB_positive > 0.60 ~
    "Strong microenvironment-dominant GPNMB signal",
  overall_hgsoc$epithelial_compartment_fraction_among_HGSOC_GPNMB_positive >= 0.40 &
    overall_hgsoc$epithelial_compartment_fraction_among_HGSOC_GPNMB_positive <= 0.75 ~
    "Mixed epithelial and microenvironment GPNMB signal",
  overall_hgsoc$epithelial_compartment_fraction_among_HGSOC_GPNMB_positive > 0.75 ~
    "Epithelial-compartment-dominant GPNMB signal",
  TRUE ~ "Unclear"
)

recommendation <- dplyr::case_when(
  grepl("Strong microenvironment", classification) ~
    "Proceed: strong Cell Matters Arising angle. Emphasize malignant-cell specificity versus TME expression.",
  grepl("Mixed", classification) ~
    "Proceed cautiously: frame as target-state stratification, not rejection of GPNMB CAR-T.",
  grepl("Epithelial", classification) ~
    "Do not prioritize this angle without external contradictory cohorts; result may support original GPNMB CAR-T premise.",
  TRUE ~
    "Need troubleshooting or external validation."
)

go_no_go <- overall_hgsoc %>%
  mutate(
    preliminary_classification = classification,
    recommendation = recommendation,
    note = "Epithelial compartment in this first pass is marker-defined and not CNV-proven malignant; Step02 should refine epithelial malignancy using CNV or published annotations if signal is promising."
  )

write_csv(go_no_go, file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"))

# -----------------------------
# 3. GPNMB+ TAM phenotype
# -----------------------------
tam_markers <- c("APOE", "TREM2", "SPP1", "C1QA", "C1QB", "C1QC", "CD163", "MRC1", "LGALS3", "LST1", "TYROBP", "FCGR3A", "MSR1")

myeloid_cells <- meta %>%
  filter(condition == "HGSOC", major_cell_class == "Myeloid_TAM") %>%
  pull(cell)

tam_pheno <- data.frame()

if (length(myeloid_cells) > 10) {
  pheno_group <- meta %>%
    filter(cell %in% myeloid_cells) %>%
    mutate(GPNMB_group = ifelse(GPNMB_pos, "GPNMB+ TAM", "GPNMB- TAM")) %>%
    select(cell, GPNMB_group)

  tam_pheno <- lapply(tam_markers, function(g) {
    vec <- get_gene_vector_across_layers(seu, g, data_layers, assay = "RNA")
    tibble(
      gene = g,
      mean_expr_GPNMB_pos_TAM = mean(vec[pheno_group$cell[pheno_group$GPNMB_group == "GPNMB+ TAM"]], na.rm = TRUE),
      mean_expr_GPNMB_neg_TAM = mean(vec[pheno_group$cell[pheno_group$GPNMB_group == "GPNMB- TAM"]], na.rm = TRUE),
      delta_pos_minus_neg = mean_expr_GPNMB_pos_TAM - mean_expr_GPNMB_neg_TAM
    )
  }) %>%
    bind_rows() %>%
    arrange(desc(delta_pos_minus_neg))

  write_csv(tam_pheno, file.path(tab_dir, "Step01E_GPNMB_positive_TAM_phenotype_markers.csv"))
}

# -----------------------------
# 4. Figures
# -----------------------------
umap_df <- as.data.frame(Embeddings(seu, "umap"))
umap_df <- tibble::rownames_to_column(umap_df, "cell")
colnames(umap_df)[2:3] <- c("UMAP_1", "UMAP_2")

umap_df <- umap_df %>%
  left_join(meta, by = "cell")

p_umap_class <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = major_cell_class)) +
  geom_point(size = 0.08, alpha = 0.65) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = "GSE184880 HGSOC/normal ovary scRNA", color = "Marker-defined\ncell class") +
  theme(
    legend.position = "right",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

p_umap_gpnmb <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = GPNMB_expr)) +
  geom_point(size = 0.08, alpha = 0.8) +
  scale_color_viridis_c(option = "magma", direction = 1, name = "GPNMB\nlog-normalized") +
  labs(title = "GPNMB expression") +
  theme(
    legend.position = "right",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

fig1b <- p_umap_class + p_umap_gpnmb + patchwork::plot_layout(widths = c(1.15, 1))

ggsave(file.path(fig_dir, "Step01E_Fig1B_UMAP_cell_class_and_GPNMB.png"), fig1b, width = 9.5, height = 4.6, dpi = 450)
ggsave(file.path(fig_dir, "Step01E_Fig1B_UMAP_cell_class_and_GPNMB.pdf"), fig1b, width = 9.5, height = 4.6)

p_source <- source_fraction_hgsoc %>%
  mutate(major_cell_class = factor(major_cell_class, levels = rev(unique(major_cell_class)))) %>%
  ggplot(aes(x = "", y = fraction_among_HGSOC_GPNMB_pos, fill = major_cell_class)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  coord_flip() +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "Cellular source of GPNMB-positive cells in HGSOC",
    x = NULL,
    y = "Fraction among HGSOC GPNMB-positive cells",
    fill = "Cell class"
  ) +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(fig_dir, "Step01E_Fig1C_GPNMB_positive_source_fraction_HGSOC.png"), p_source, width = 7.4, height = 2.8, dpi = 450)
ggsave(file.path(fig_dir, "Step01E_Fig1C_GPNMB_positive_source_fraction_HGSOC.pdf"), p_source, width = 7.4, height = 2.8)

sample_long <- sample_specificity %>%
  select(short_sample, epithelial_compartment_fraction_among_GPNMB_pos, microenvironment_fraction_among_GPNMB_pos) %>%
  pivot_longer(
    cols = -short_sample,
    names_to = "source",
    values_to = "fraction"
  ) %>%
  mutate(
    source = recode(
      source,
      epithelial_compartment_fraction_among_GPNMB_pos = "Epithelial compartment",
      microenvironment_fraction_among_GPNMB_pos = "Microenvironment / non-epithelial"
    )
  )

p_sample <- ggplot(sample_long, aes(x = short_sample, y = fraction, fill = source)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Patient-wise GPNMB source among GPNMB-positive HGSOC cells",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = NULL
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(file.path(fig_dir, "Step01E_Fig1D_GPNMB_source_by_sample_HGSOC.png"), p_sample, width = 6.8, height = 4.0, dpi = 450)
ggsave(file.path(fig_dir, "Step01E_Fig1D_GPNMB_source_by_sample_HGSOC.pdf"), p_sample, width = 6.8, height = 4.0)

dot_df <- gpnmb_by_class %>%
  filter(condition == "HGSOC") %>%
  mutate(major_cell_class = factor(major_cell_class, levels = rev(unique(major_cell_class))))

p_dot <- ggplot(dot_df, aes(x = mean_GPNMB_expr, y = major_cell_class)) +
  geom_point(aes(size = GPNMB_pos_fraction), alpha = 0.85) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.5, 8), name = "GPNMB+ fraction") +
  labs(
    title = "GPNMB expression by HGSOC cell class",
    x = "Mean log-normalized GPNMB expression",
    y = NULL
  ) +
  theme(legend.position = "right")

ggsave(file.path(fig_dir, "Step01E_Fig1E_GPNMB_expression_dotplot_by_HGSOC_cell_class.png"), p_dot, width = 6.2, height = 3.8, dpi = 450)
ggsave(file.path(fig_dir, "Step01E_Fig1E_GPNMB_expression_dotplot_by_HGSOC_cell_class.pdf"), p_dot, width = 6.2, height = 3.8)

if (nrow(tam_pheno) > 0) {
  tam_long <- tam_pheno %>%
    select(gene, mean_expr_GPNMB_pos_TAM, mean_expr_GPNMB_neg_TAM) %>%
    pivot_longer(
      cols = starts_with("mean_expr"),
      names_to = "group",
      values_to = "mean_expr"
    ) %>%
    mutate(
      group = recode(
        group,
        mean_expr_GPNMB_pos_TAM = "GPNMB+ TAM",
        mean_expr_GPNMB_neg_TAM = "GPNMB- TAM"
      ),
      gene = factor(gene, levels = rev(tam_pheno$gene))
    )

  p_tam <- ggplot(tam_long, aes(x = group, y = gene, fill = mean_expr)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_viridis_c(option = "magma", name = "Mean\nexpression") +
    labs(
      title = "GPNMB-positive TAM phenotype markers",
      x = NULL,
      y = NULL
    ) +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1),
      legend.position = "right"
    )

  ggsave(file.path(fig_dir, "Step01E_Fig1F_GPNMB_positive_TAM_phenotype_heatmap.png"), p_tam, width = 4.8, height = 4.8, dpi = 450)
  ggsave(file.path(fig_dir, "Step01E_Fig1F_GPNMB_positive_TAM_phenotype_heatmap.pdf"), p_tam, width = 4.8, height = 4.8)
}

# -----------------------------
# 5. Save object and session
# -----------------------------
saveRDS(seu, file.path(proc_dir, "Step01E_GSE184880_seurat_GPNMB_cell_origin_annotated.rds"))

sink(file.path(tab_dir, "Step01E_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step01E multilayer-safe continuation completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step01E_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step01E_Fig1C_GPNMB_positive_source_fraction_HGSOC.png"))
message("  ", file.path(fig_dir, "Step01E_Fig1D_GPNMB_source_by_sample_HGSOC.png"))
