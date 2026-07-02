# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 01D CONTINUE ONLY:
#   Continue from current in-memory Seurat object `seu` after Step01C
#   stopped at get_assay_mat()/GetAssayData(slot=...) under Seurat v5.
#
# IMPORTANT:
#   Do NOT restart R before running this.
#   Run this immediately in the same R session where `seu` already exists.
#
# Fixed project directory:
#   <project root>
#
# Main outputs:
#   <project root>/99_article_tables/Step01D_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv
#   <project root>/99_article_figures/Step01D_Fig1C_GPNMB_positive_source_fraction_HGSOC.png
#   <project root>/99_article_figures/Step01D_Fig1D_GPNMB_source_by_sample_HGSOC.png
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
    "Do not restart R. This Step01D script is designed to continue from the Step01C session after the Seurat v5 GetAssayData error.\n",
    "If you already restarted R, rerun Step01C until it reaches the same point, then run Step01D."
  )
}

message("Found in-memory Seurat object: ", ncol(seu), " cells x ", nrow(seu), " genes")

# Ensure RNA is default assay
DefaultAssay(seu) <- "RNA"

# Join layers for Seurat v5 if needed. This modifies current object.
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- tryCatch({
    Seurat::JoinLayers(seu, assay = "RNA")
  }, error = function(e) {
    message("JoinLayers skipped: ", conditionMessage(e))
    seu
  })
}

# Robust Seurat v5-compatible layer accessor.
# NEVER uses the defunct slot argument.
get_layer_mat_v5 <- function(obj, layer = c("data", "counts"), assay = "RNA") {
  layer <- match.arg(layer)

  assay_obj <- obj[[assay]]
  layers_available <- tryCatch({
    SeuratObject::Layers(assay_obj)
  }, error = function(e) {
    character(0)
  })

  message("Available RNA layers: ", paste(layers_available, collapse = ", "))

  chosen_layer <- NA_character_

  if (layer %in% layers_available) {
    chosen_layer <- layer
  } else {
    # Fallback for rare cases where layers are named counts.1, data.1, etc.
    candidates <- grep(paste0("^", layer, "(\\.|$)"), layers_available, value = TRUE)
    if (length(candidates) >= 1) chosen_layer <- candidates[1]
  }

  if (is.na(chosen_layer)) {
    stop("Could not find layer `", layer, "` in assay `", assay, "`. Available layers: ", paste(layers_available, collapse = ", "))
  }

  message("Using RNA layer for ", layer, ": ", chosen_layer)

  mat <- SeuratObject::LayerData(
    object = assay_obj,
    layer = chosen_layer,
    fast = FALSE
  )

  # In normal Seurat output this is features x cells.
  # Repair only if the matrix is transposed.
  if (ncol(mat) != ncol(obj) && nrow(mat) == ncol(obj)) {
    message("Layer matrix appears transposed; transposing.")
    mat <- Matrix::t(mat)
  }

  # Restrict/reorder to current cells if possible.
  common_cells <- intersect(colnames(obj), colnames(mat))
  if (length(common_cells) == ncol(obj)) {
    mat <- mat[, colnames(obj), drop = FALSE]
  } else {
    warning(
      "Layer cell names do not fully match object cells. common_cells=",
      length(common_cells), "; object cells=", ncol(obj),
      ". Continuing with available matrix."
    )
  }

  mat
}

score_genes <- function(mat, genes) {
  genes_present <- intersect(genes, rownames(mat))
  if (length(genes_present) == 0) {
    return(rep(0, ncol(mat)))
  }
  Matrix::colMeans(mat[genes_present, , drop = FALSE])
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

expr_data <- get_layer_mat_v5(seu, layer = "data", assay = "RNA")

score_df <- data.frame(cell = colnames(seu), check.names = FALSE)
for (nm in names(marker_sets)) {
  score_df[[paste0("score_", nm)]] <- score_genes(expr_data, marker_sets[[nm]])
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

write_csv(score_out, file.path(tab_dir, "Step01D_marker_scores_by_cell.csv"))

cellclass_summary <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  count(condition, short_sample, major_cell_class, name = "n_cells") %>%
  group_by(condition, short_sample) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

write_csv(cellclass_summary, file.path(tab_dir, "Step01D_cell_class_composition_by_sample.csv"))

# -----------------------------
# 2. GPNMB cell-of-origin analysis
# -----------------------------
counts_mat <- get_layer_mat_v5(seu, layer = "counts", assay = "RNA")
data_mat   <- expr_data

if (!"GPNMB" %in% rownames(counts_mat)) {
  stop("GPNMB not found in expression matrix rownames. Check gene symbols in genes.tsv.gz.")
}

gpnmb_counts <- as.numeric(counts_mat["GPNMB", colnames(seu)])
gpnmb_expr   <- as.numeric(data_mat["GPNMB", colnames(seu)])

seu$GPNMB_count <- gpnmb_counts
seu$GPNMB_expr  <- gpnmb_expr
seu$GPNMB_pos   <- gpnmb_counts > 0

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
    GPNMB_pos_cells = sum(GPNMB_pos),
    GPNMB_pos_fraction = mean(GPNMB_pos),
    mean_GPNMB_expr = mean(GPNMB_expr),
    median_GPNMB_expr = median(GPNMB_expr),
    .groups = "drop"
  ) %>%
  arrange(condition, desc(GPNMB_pos_fraction))

write_csv(gpnmb_by_class, file.path(tab_dir, "Step01D_GPNMB_expression_by_condition_and_cell_class.csv"))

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

write_csv(source_fraction_hgsoc, file.path(tab_dir, "Step01D_GPNMB_positive_source_fraction_HGSOC.csv"))

source_by_sample <- hgsoc_gpnmb_pos %>%
  count(short_sample, major_cell_class, compartment, name = "GPNMB_pos_cells") %>%
  group_by(short_sample) %>%
  mutate(
    fraction_among_sample_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)
  ) %>%
  ungroup()

write_csv(source_by_sample, file.path(tab_dir, "Step01D_GPNMB_positive_source_fraction_by_HGSOC_sample.csv"))

sample_specificity <- meta %>%
  filter(condition == "HGSOC") %>%
  group_by(short_sample) %>%
  summarise(
    total_cells = n(),
    GPNMB_pos_total = sum(GPNMB_pos),
    epithelial_cells = sum(major_cell_class == "Epithelial"),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial"),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial"),
    epithelial_compartment_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, epithelial_GPNMB_pos / GPNMB_pos_total, NA_real_),
    microenvironment_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, microenvironment_GPNMB_pos / GPNMB_pos_total, NA_real_),
    .groups = "drop"
  )

write_csv(sample_specificity, file.path(tab_dir, "Step01D_GPNMB_malignant_compartment_specificity_by_HGSOC_sample.csv"))

overall_hgsoc <- meta %>%
  filter(condition == "HGSOC") %>%
  summarise(
    total_HGSOC_cells = n(),
    HGSOC_GPNMB_pos_total = sum(GPNMB_pos),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial"),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial"),
    myeloid_TAM_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Myeloid_TAM"),
    fibroblast_stromal_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Fibroblast_Stromal"),
    mesothelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Mesothelial"),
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

write_csv(go_no_go, file.path(tab_dir, "Step01D_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"))

# -----------------------------
# 3. GPNMB+ TAM phenotype
# -----------------------------
tam_markers <- c("APOE", "TREM2", "SPP1", "C1QA", "C1QB", "C1QC", "CD163", "MRC1", "LGALS3", "LST1", "TYROBP", "FCGR3A", "MSR1")
tam_markers <- intersect(tam_markers, rownames(data_mat))

myeloid_cells <- meta %>%
  filter(condition == "HGSOC", major_cell_class == "Myeloid_TAM") %>%
  pull(cell)

tam_pheno <- data.frame()

if (length(myeloid_cells) > 10 && length(tam_markers) > 0) {
  pheno_group <- meta %>%
    filter(cell %in% myeloid_cells) %>%
    mutate(GPNMB_group = ifelse(GPNMB_pos, "GPNMB+ TAM", "GPNMB- TAM")) %>%
    select(cell, GPNMB_group)

  mat_sub <- as.matrix(data_mat[tam_markers, pheno_group$cell, drop = FALSE])

  tam_pheno <- lapply(tam_markers, function(g) {
    tibble(
      gene = g,
      mean_expr_GPNMB_pos_TAM = mean(mat_sub[g, pheno_group$GPNMB_group == "GPNMB+ TAM"], na.rm = TRUE),
      mean_expr_GPNMB_neg_TAM = mean(mat_sub[g, pheno_group$GPNMB_group == "GPNMB- TAM"], na.rm = TRUE),
      delta_pos_minus_neg = mean_expr_GPNMB_pos_TAM - mean_expr_GPNMB_neg_TAM
    )
  }) %>%
    bind_rows() %>%
    arrange(desc(delta_pos_minus_neg))

  write_csv(tam_pheno, file.path(tab_dir, "Step01D_GPNMB_positive_TAM_phenotype_markers.csv"))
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

ggsave(
  file.path(fig_dir, "Step01D_Fig1B_UMAP_cell_class_and_GPNMB.png"),
  fig1b, width = 9.5, height = 4.6, dpi = 450
)
ggsave(
  file.path(fig_dir, "Step01D_Fig1B_UMAP_cell_class_and_GPNMB.pdf"),
  fig1b, width = 9.5, height = 4.6
)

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

ggsave(
  file.path(fig_dir, "Step01D_Fig1C_GPNMB_positive_source_fraction_HGSOC.png"),
  p_source, width = 7.4, height = 2.8, dpi = 450
)
ggsave(
  file.path(fig_dir, "Step01D_Fig1C_GPNMB_positive_source_fraction_HGSOC.pdf"),
  p_source, width = 7.4, height = 2.8
)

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

ggsave(
  file.path(fig_dir, "Step01D_Fig1D_GPNMB_source_by_sample_HGSOC.png"),
  p_sample, width = 6.8, height = 4.0, dpi = 450
)
ggsave(
  file.path(fig_dir, "Step01D_Fig1D_GPNMB_source_by_sample_HGSOC.pdf"),
  p_sample, width = 6.8, height = 4.0
)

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

ggsave(
  file.path(fig_dir, "Step01D_Fig1E_GPNMB_expression_dotplot_by_HGSOC_cell_class.png"),
  p_dot, width = 6.2, height = 3.8, dpi = 450
)
ggsave(
  file.path(fig_dir, "Step01D_Fig1E_GPNMB_expression_dotplot_by_HGSOC_cell_class.pdf"),
  p_dot, width = 6.2, height = 3.8
)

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

  ggsave(
    file.path(fig_dir, "Step01D_Fig1F_GPNMB_positive_TAM_phenotype_heatmap.png"),
    p_tam, width = 4.8, height = 4.8, dpi = 450
  )
  ggsave(
    file.path(fig_dir, "Step01D_Fig1F_GPNMB_positive_TAM_phenotype_heatmap.pdf"),
    p_tam, width = 4.8, height = 4.8
  )
}

# -----------------------------
# 5. Save object and session
# -----------------------------
saveRDS(seu, file.path(proc_dir, "Step01D_GSE184880_seurat_GPNMB_cell_origin_annotated.rds"))

sink(file.path(tab_dir, "Step01D_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step01D Seurat v5 continuation completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step01D_GO_NO_GO_GPNMB_Cell_Matters_Arising.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step01D_Fig1C_GPNMB_positive_source_fraction_HGSOC.png"))
message("  ", file.path(fig_dir, "Step01D_Fig1D_GPNMB_source_by_sample_HGSOC.png"))
