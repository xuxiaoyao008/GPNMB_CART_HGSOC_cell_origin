# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 03A:
#   External ovarian scRNA validation using GSE118828
#
# Fixed project directory:
#   <project root>
#
# Why this step:
#   Step01E/Step02A/Step02B in GSE184880 showed that HGSOC GPNMB
#   expression is predominantly non-epithelial / microenvironment-derived.
#   Step03A tests whether the same cell-of-origin pattern is reproduced
#   in an independent serous ovarian cancer scRNA-seq cohort.
#
# Dataset:
#   GSE118828
#   Identification of grade and origin specific cell populations in
#   serous epithelial ovarian cancer by single cell RNA-seq.
#
# Main outputs:
#   <project root>/99_article_tables/
#     Step03A_GSE118828_GO_NO_GO_external_validation.csv
#     Step03A_GSE118828_GPNMB_source_fraction_high_grade.csv
#     Step03A_GSE118828_GPNMB_expression_by_condition_and_cell_class.csv
#
#   <project root>/99_article_figures/
#     Step03A_Fig2A_GSE118828_GPNMB_source_high_grade.png/pdf
#     Step03A_Fig2B_GSE118828_patientwise_GPNMB_source_high_grade.png/pdf
#     Step03A_Fig2C_GSE118828_GPNMB_expression_by_cellclass.png/pdf
#
# Notes:
#   1) GSE118828 RAW tar contains CSV matrices and is small (~7.4 MB).
#   2) The script is deliberately robust to matrix orientation:
#      - genes x cells
#      - cells x genes
#   3) This external-validation pass is marker-based. It does not require
#      CNV calling. The purpose is reproducibility of GPNMB cell-source.
# ============================================================

options(stringsAsFactors = FALSE)
options(timeout = 3600)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
subdirs <- c("00_scripts", "01_raw_data", "02_processed_data", "03_results", "99_article_figures", "99_article_tables")
for (d in subdirs) dir.create(file.path(root_dir, d), recursive = TRUE, showWarnings = FALSE)

raw_dir <- file.path(root_dir, "01_raw_data")
fig_dir <- file.path(root_dir, "99_article_figures")
tab_dir <- file.path(root_dir, "99_article_tables")
proc_dir <- file.path(root_dir, "02_processed_data")

gse_id <- "GSE118828"
gse_dir <- file.path(raw_dir, gse_id)
extract_dir <- file.path(gse_dir, paste0(gse_id, "_RAW_extracted"))
dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c("Seurat", "Matrix", "data.table", "dplyr", "tidyr", "ggplot2", "patchwork", "readr", "scales", "stringr")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(scales)
  library(stringr)
})

theme_set(theme_classic(base_size = 10))

# -----------------------------
# 1. Sample map
# -----------------------------
sample_map <- tibble::tribble(
  ~gsm,        ~sample_label, ~grade_group,          ~site_group,    ~analysis_group,
  "GSM3348303", "PN1-P",      "Premalignant/other", "Primary",      "Other_or_benign",
  "GSM3348304", "BN1-P",      "Benign/normal",      "Primary",      "Other_or_benign",
  "GSM3348305", "HG3-M1",     "High-grade serous",  "Metastatic",   "High_grade_serous",
  "GSM3348306", "NA1-P",      "Other/unknown",      "Primary",      "Other_or_benign",
  "GSM3348307", "NM1",        "Normal",             "Normal",       "Other_or_benign",
  "GSM3348308", "LG1-P",      "Low-grade serous",   "Primary",      "Low_grade_serous",
  "GSM3348309", "HG2F-P",     "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348310", "HG2F-M",     "High-grade serous",  "Metastatic",   "High_grade_serous",
  "GSM3348311", "HG3-P",      "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348312", "HG3-M2",     "High-grade serous",  "Metastatic",   "High_grade_serous",
  "GSM3348313", "HG4-P1",     "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348314", "HG4-P2",     "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348315", "HG4-P3",     "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348316", "HG4-P4",     "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348317", "LG2-M",      "Low-grade serous",   "Metastatic",   "Low_grade_serous",
  "GSM3348318", "LG2-P",      "Low-grade serous",   "Primary",      "Low_grade_serous",
  "GSM3348319", "HG1-P",      "High-grade serous",  "Primary",      "High_grade_serous",
  "GSM3348320", "HG1-M",      "High-grade serous",  "Metastatic",   "High_grade_serous"
)
write_csv(sample_map, file.path(tab_dir, "Step03A_GSE118828_sample_map.csv"))

# -----------------------------
# 2. Download and extract GEO RAW tar
# -----------------------------
raw_tar <- file.path(gse_dir, "GSE118828_RAW.tar")
expected_min_size <- 1e6

urls <- c(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118828/suppl/GSE118828_RAW.tar",
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE118828&format=file"
)

if (!file.exists(raw_tar) || is.na(file.info(raw_tar)$size) || file.info(raw_tar)$size < expected_min_size) {
  if (file.exists(raw_tar)) unlink(raw_tar)
  ok <- FALSE
  for (u in urls) {
    message("Downloading ", gse_id, " RAW tar from: ", u)
    try({
      download.file(u, destfile = raw_tar, mode = "wb", method = "libcurl", quiet = FALSE)
    }, silent = TRUE)
    ok <- file.exists(raw_tar) && file.info(raw_tar)$size > expected_min_size
    if (ok) break
  }
  if (!ok) {
    stop(
      "Download failed. Manually download GSE118828_RAW.tar from GEO and place here:\n",
      raw_tar
    )
  }
} else {
  message("Found existing RAW tar: ", raw_tar)
}

if (length(list.files(extract_dir, recursive = TRUE)) == 0) {
  message("Extracting RAW tar to: ", extract_dir)
  utils::untar(raw_tar, exdir = extract_dir)
} else {
  message("Found extracted directory: ", extract_dir)
}

all_files <- list.files(extract_dir, recursive = TRUE, full.names = TRUE)
manifest <- data.frame(path = all_files, basename = basename(all_files))
write_csv(manifest, file.path(tab_dir, "Step03A_GSE118828_raw_file_manifest.csv"))

# -----------------------------
# 3. Robust CSV matrix reader
# -----------------------------
known_genes <- c("GPNMB", "EPCAM", "KRT8", "KRT18", "PAX8", "LST1", "TYROBP", "C1QA", "COL1A1", "VWF", "CD3D", "MS4A1")

find_file_for_sample <- function(files_all, gsm, label) {
  bn <- basename(files_all)
  # Prefer exact GSM or label match, CSV or TXT-like.
  hit <- files_all[
    (grepl(gsm, bn, ignore.case = TRUE) | grepl(label, bn, fixed = TRUE)) &
      grepl("\\.(csv|txt|tsv|csv\\.gz|txt\\.gz|tsv\\.gz)$", bn, ignore.case = TRUE)
  ]
  if (length(hit) == 0) {
    # fallback: any file containing label without dash variant
    label2 <- gsub("-", ".", label, fixed = TRUE)
    hit <- files_all[
      grepl(label2, bn, ignore.case = TRUE) &
        grepl("\\.(csv|txt|tsv|csv\\.gz|txt\\.gz|tsv\\.gz)$", bn, ignore.case = TRUE)
    ]
  }
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

read_count_csv_robust <- function(file_path, sample_id) {
  message("Reading matrix file: ", basename(file_path))

  dt <- data.table::fread(file_path, data.table = FALSE, check.names = FALSE)
  if (nrow(dt) == 0 || ncol(dt) < 2) {
    stop("File appears empty or has too few columns: ", file_path)
  }

  # Use the first column as row names if it is non-numeric / ID-like.
  first_col <- dt[[1]]
  first_col_name <- colnames(dt)[1]

  if (!is.numeric(first_col) || any(grepl("^[A-Za-z]", as.character(first_col[seq_len(min(10, length(first_col)))])))) {
    row_ids <- make.unique(as.character(first_col))
    dt <- dt[, -1, drop = FALSE]
    rownames(dt) <- row_ids
  }

  # Convert to numeric matrix.
  # Some CSVs may contain integer-like characters.
  mat <- suppressWarnings(as.matrix(sapply(dt, as.numeric)))
  rownames(mat) <- rownames(dt)
  colnames(mat) <- colnames(dt)

  mat[is.na(mat)] <- 0

  # Orientation detection:
  # If GPNMB is in rownames, genes are rows.
  # If GPNMB is in colnames, genes are columns, so transpose.
  genes_in_rows <- length(intersect(known_genes, rownames(mat)))
  genes_in_cols <- length(intersect(known_genes, colnames(mat)))

  if (genes_in_cols > genes_in_rows) {
    message("  Detected genes as columns; transposing to genes x cells.")
    mat <- t(mat)
  } else {
    message("  Detected genes as rows or row orientation more likely.")
  }

  # Final gene/cell sanity checks.
  if (!"GPNMB" %in% rownames(mat)) {
    warning("GPNMB not found in rownames for ", basename(file_path), ". Proceeding, but this sample may not contribute to GPNMB analysis.")
  }

  # Prefix cell names. If colnames look like gene symbols after bad parsing, stop.
  colnames(mat) <- paste0(sample_id, "_", make.unique(colnames(mat)))
  rownames(mat) <- make.unique(rownames(mat))

  # Convert dense to sparse.
  mat_sp <- Matrix::Matrix(mat, sparse = TRUE)
  rm(mat)
  gc()

  message("  genes x cells = ", nrow(mat_sp), " x ", ncol(mat_sp))
  mat_sp
}

# -----------------------------
# 4. Read samples into Seurat
# -----------------------------
obj_list <- list()
read_status <- list()

for (i in seq_len(nrow(sample_map))) {
  gsm <- sample_map$gsm[i]
  label <- sample_map$sample_label[i]

  fp <- find_file_for_sample(all_files, gsm, label)
  if (is.na(fp)) {
    warning("No processed CSV/TXT matrix found for ", gsm, " / ", label)
    read_status[[gsm]] <- tibble(gsm = gsm, sample_label = label, status = "missing_file", file = NA_character_, n_cells = NA_integer_)
    next
  }

  mat <- tryCatch({
    read_count_csv_robust(fp, sample_id = label)
  }, error = function(e) {
    warning("Failed to read ", gsm, " / ", label, ": ", conditionMessage(e))
    NULL
  })

  if (is.null(mat)) {
    read_status[[gsm]] <- tibble(gsm = gsm, sample_label = label, status = "read_failed", file = fp, n_cells = NA_integer_)
    next
  }

  if (ncol(mat) < 5 || nrow(mat) < 1000) {
    warning("Matrix dimensions look too small for ", gsm, " / ", label, ": ", nrow(mat), " x ", ncol(mat))
  }

  meta <- data.frame(
    gsm = rep(gsm, ncol(mat)),
    sample_label = rep(label, ncol(mat)),
    grade_group = rep(sample_map$grade_group[i], ncol(mat)),
    site_group = rep(sample_map$site_group[i], ncol(mat)),
    analysis_group = rep(sample_map$analysis_group[i], ncol(mat)),
    row.names = colnames(mat),
    check.names = FALSE
  )

  obj <- CreateSeuratObject(
    counts = mat,
    project = label,
    min.cells = 3,
    min.features = 50,
    meta.data = meta
  )

  obj_list[[gsm]] <- obj
  read_status[[gsm]] <- tibble(gsm = gsm, sample_label = label, status = "read_ok", file = fp, n_cells = ncol(obj))

  rm(mat, meta, obj)
  gc()
}

read_status_df <- bind_rows(read_status)
write_csv(read_status_df, file.path(tab_dir, "Step03A_GSE118828_read_status.csv"))

if (length(obj_list) < 2) {
  stop("Too few samples were successfully read. Check Step03A_GSE118828_raw_file_manifest.csv and read_status.")
}

message("Merging ", length(obj_list), " GSE118828 Seurat objects.")
seu <- merge(obj_list[[1]], y = obj_list[-1], merge.data = FALSE)
rm(obj_list)
gc()

# -----------------------------
# 5. QC and basic preprocessing
# -----------------------------
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

qc_before <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  group_by(analysis_group, sample_label) %>%
  summarise(
    n_cells = n(),
    median_nFeature_RNA = median(nFeature_RNA),
    median_nCount_RNA = median(nCount_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  )
write_csv(qc_before, file.path(tab_dir, "Step03A_GSE118828_QC_before_filtering.csv"))

# GSE118828 may be older single-cell data with lower UMI/features; use mild QC.
seu <- subset(seu, subset = nFeature_RNA >= 100 & nFeature_RNA <= 9000 & percent.mt <= 35)

qc_after <- seu@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  group_by(analysis_group, sample_label) %>%
  summarise(
    n_cells = n(),
    median_nFeature_RNA = median(nFeature_RNA),
    median_nCount_RNA = median(nCount_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  )
write_csv(qc_after, file.path(tab_dir, "Step03A_GSE118828_QC_after_filtering.csv"))

message("Cells after QC: ", ncol(seu))

seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = min(3000, nrow(seu)), verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.6, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:20, verbose = FALSE)

# -----------------------------
# 6. Seurat v5-safe full data/count matrix
# -----------------------------
DefaultAssay(seu) <- "RNA"
assay_obj <- seu[["RNA"]]
layers_available <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))

# Most GSE118828 objects may be unified counts/data layers, but handle sample layers too.
get_full_layer <- function(obj, layer = c("data", "counts"), assay = "RNA") {
  layer <- match.arg(layer)
  assay_obj <- obj[[assay]]
  layers <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))

  if (length(layers) == 0) {
    # Seurat v4 fallback
    return(GetAssayData(obj, assay = assay, slot = layer))
  }

  exact <- layers[layers == layer]
  pref <- grep(paste0("^", layer, "(\\.|$)"), layers, value = TRUE)

  if (length(exact) == 1) {
    mat <- SeuratObject::LayerData(assay_obj, layer = exact, fast = FALSE)
    if (ncol(mat) == ncol(obj)) return(mat[, colnames(obj), drop = FALSE])
  }

  # Combine layer-prefixed matrices into one full sparse matrix.
  if (length(pref) >= 1) {
    mats <- lapply(pref, function(lyr) {
      m <- SeuratObject::LayerData(assay_obj, layer = lyr, fast = FALSE)
      if (ncol(m) == nrow(obj) && nrow(m) != nrow(obj)) m <- Matrix::t(m)
      m
    })

    # union genes, concatenate columns
    all_genes <- Reduce(union, lapply(mats, rownames))
    all_cells <- unlist(lapply(mats, colnames), use.names = FALSE)
    out <- Matrix::Matrix(0, nrow = length(all_genes), ncol = length(all_cells), sparse = TRUE)
    rownames(out) <- all_genes
    colnames(out) <- all_cells

    offset <- 0
    for (m in mats) {
      idx_cells <- (offset + 1):(offset + ncol(m))
      idx_genes <- match(rownames(m), all_genes)
      out[idx_genes, idx_cells] <- m
      offset <- offset + ncol(m)
    }

    common <- intersect(colnames(obj), colnames(out))
    return(out[, colnames(obj), drop = FALSE])
  }

  stop("Could not retrieve layer ", layer, ". Available layers: ", paste(layers, collapse = ", "))
}

data_mat <- get_full_layer(seu, "data", "RNA")
counts_mat <- get_full_layer(seu, "counts", "RNA")

# -----------------------------
# 7. Marker scoring and annotation
# -----------------------------
score_genes <- function(mat, genes) {
  genes_present <- intersect(genes, rownames(mat))
  if (length(genes_present) == 0) {
    return(rep(0, ncol(mat)))
  }
  Matrix::colMeans(mat[genes_present, , drop = FALSE])
}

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

score_df <- data.frame(cell = colnames(seu), check.names = FALSE)
for (nm in names(marker_sets)) {
  message("Scoring ", nm)
  score_df[[paste0("score_", nm)]] <- as.numeric(score_genes(data_mat, marker_sets[[nm]]))
}
rownames(score_df) <- score_df$cell

score_cols <- grep("^score_", colnames(score_df), value = TRUE)
score_mat <- as.matrix(score_df[, score_cols, drop = FALSE])
best_idx <- max.col(score_mat, ties.method = "first")
best_score <- score_mat[cbind(seq_len(nrow(score_mat)), best_idx)]
best_class <- gsub("^score_", "", score_cols[best_idx])
best_class[best_score < 0.05] <- "Unassigned_low_marker"

seu$major_cell_class <- best_class[match(colnames(seu), score_df$cell)]
seu$major_cell_class <- factor(
  seu$major_cell_class,
  levels = c("Epithelial", "Myeloid_TAM", "Fibroblast_Stromal", "Mesothelial", "Endothelial", "T_NK", "B_Plasma", "Mast", "Cycling", "Unassigned_low_marker")
)

write_csv(
  cbind(
    seu@meta.data %>%
      tibble::rownames_to_column("cell") %>%
      select(cell, gsm, sample_label, analysis_group, grade_group, site_group, seurat_clusters, major_cell_class),
    score_df[match(colnames(seu), score_df$cell), score_cols, drop = FALSE]
  ),
  file.path(tab_dir, "Step03A_GSE118828_marker_scores_by_cell.csv")
)

# -----------------------------
# 8. GPNMB cell-of-origin analysis
# -----------------------------
if (!"GPNMB" %in% rownames(counts_mat)) {
  stop("GPNMB not found in GSE118828 expression matrix. Check rownames/orientation and raw file format.")
}

seu$GPNMB_count <- as.numeric(counts_mat["GPNMB", colnames(seu)])
seu$GPNMB_expr  <- as.numeric(data_mat["GPNMB", colnames(seu)])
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
  group_by(analysis_group, grade_group, major_cell_class) %>%
  summarise(
    n_cells = n(),
    GPNMB_pos_cells = sum(GPNMB_pos, na.rm = TRUE),
    GPNMB_pos_fraction = mean(GPNMB_pos, na.rm = TRUE),
    mean_GPNMB_expr = mean(GPNMB_expr, na.rm = TRUE),
    median_GPNMB_expr = median(GPNMB_expr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(analysis_group, desc(GPNMB_pos_fraction))

write_csv(gpnmb_by_class, file.path(tab_dir, "Step03A_GSE118828_GPNMB_expression_by_condition_and_cell_class.csv"))

high_grade_gpnmb_pos <- meta %>%
  filter(analysis_group == "High_grade_serous", GPNMB_pos)

if (nrow(high_grade_gpnmb_pos) == 0) {
  stop("No GPNMB-positive cells detected in high-grade serous samples.")
}

source_high_grade <- high_grade_gpnmb_pos %>%
  count(major_cell_class, compartment, name = "GPNMB_pos_cells") %>%
  mutate(fraction_among_high_grade_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)) %>%
  arrange(desc(fraction_among_high_grade_GPNMB_pos))

write_csv(source_high_grade, file.path(tab_dir, "Step03A_GSE118828_GPNMB_source_fraction_high_grade.csv"))

source_by_sample <- high_grade_gpnmb_pos %>%
  count(sample_label, major_cell_class, compartment, name = "GPNMB_pos_cells") %>%
  group_by(sample_label) %>%
  mutate(fraction_among_sample_GPNMB_pos = GPNMB_pos_cells / sum(GPNMB_pos_cells)) %>%
  ungroup()

write_csv(source_by_sample, file.path(tab_dir, "Step03A_GSE118828_GPNMB_source_fraction_by_high_grade_sample.csv"))

sample_specificity <- meta %>%
  filter(analysis_group == "High_grade_serous") %>%
  group_by(sample_label, site_group) %>%
  summarise(
    total_cells = n(),
    GPNMB_pos_total = sum(GPNMB_pos, na.rm = TRUE),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE),
    epithelial_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, epithelial_GPNMB_pos / GPNMB_pos_total, NA_real_),
    microenvironment_fraction_among_GPNMB_pos = ifelse(GPNMB_pos_total > 0, microenvironment_GPNMB_pos / GPNMB_pos_total, NA_real_),
    .groups = "drop"
  )

write_csv(sample_specificity, file.path(tab_dir, "Step03A_GSE118828_GPNMB_specificity_by_high_grade_sample.csv"))

overall <- meta %>%
  filter(analysis_group == "High_grade_serous") %>%
  summarise(
    total_high_grade_cells = n(),
    high_grade_GPNMB_pos_total = sum(GPNMB_pos, na.rm = TRUE),
    epithelial_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Epithelial", na.rm = TRUE),
    microenvironment_GPNMB_pos = sum(GPNMB_pos & major_cell_class != "Epithelial", na.rm = TRUE),
    myeloid_TAM_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Myeloid_TAM", na.rm = TRUE),
    fibroblast_stromal_GPNMB_pos = sum(GPNMB_pos & major_cell_class == "Fibroblast_Stromal", na.rm = TRUE),
    epithelial_fraction_among_high_grade_GPNMB_positive = epithelial_GPNMB_pos / high_grade_GPNMB_pos_total,
    microenvironment_fraction_among_high_grade_GPNMB_positive = microenvironment_GPNMB_pos / high_grade_GPNMB_pos_total,
    myeloid_TAM_fraction_among_high_grade_GPNMB_positive = myeloid_TAM_GPNMB_pos / high_grade_GPNMB_pos_total,
    fibroblast_stromal_fraction_among_high_grade_GPNMB_positive = fibroblast_stromal_GPNMB_pos / high_grade_GPNMB_pos_total
  ) %>%
  mutate(
    preliminary_classification = case_when(
      epithelial_fraction_among_high_grade_GPNMB_positive < 0.40 &
        microenvironment_fraction_among_high_grade_GPNMB_positive > 0.60 ~
        "External validation supports microenvironment-dominant GPNMB signal",
      epithelial_fraction_among_high_grade_GPNMB_positive >= 0.40 &
        epithelial_fraction_among_high_grade_GPNMB_positive <= 0.75 ~
        "External validation shows mixed epithelial and microenvironment GPNMB signal",
      epithelial_fraction_among_high_grade_GPNMB_positive > 0.75 ~
        "External validation suggests epithelial-dominant GPNMB signal",
      TRUE ~ "Unclear"
    ),
    recommendation = case_when(
      grepl("supports microenvironment", preliminary_classification) ~
        "Proceed: GSE118828 independently supports the malignant-cell specificity critique.",
      grepl("mixed", preliminary_classification) ~
        "Proceed cautiously: frame as target-state stratification across ovarian tumors.",
      grepl("epithelial-dominant", preliminary_classification) ~
        "Do not overclaim microenvironment-dominance; use GSE118828 as heterogeneity evidence.",
      TRUE ~ "Review annotations and sample-level results."
    ),
    note = "GSE118828 external validation is marker-based and uses high-grade serous sample labels from GEO. It should be interpreted as independent support for cell-of-origin heterogeneity rather than definitive CNV-proven malignant-cell classification."
  )

write_csv(overall, file.path(tab_dir, "Step03A_GSE118828_GO_NO_GO_external_validation.csv"))

# -----------------------------
# 9. Figures
# -----------------------------
source_levels <- c("Myeloid_TAM", "Fibroblast_Stromal", "Epithelial", "Endothelial", "Mesothelial", "T_NK", "B_Plasma", "Mast", "Cycling", "Unassigned_low_marker")

p_source <- source_high_grade %>%
  mutate(major_cell_class = factor(major_cell_class, levels = rev(source_levels))) %>%
  ggplot(aes(x = "", y = fraction_among_high_grade_GPNMB_pos, fill = major_cell_class)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  coord_flip() +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "External validation: GPNMB-positive cell source in GSE118828 high-grade serous samples",
    x = NULL,
    y = "Fraction among high-grade serous GPNMB-positive cells",
    fill = "Cell class"
  ) +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(fig_dir, "Step03A_Fig2A_GSE118828_GPNMB_source_high_grade.png"), p_source, width = 8.0, height = 3.1, dpi = 450)
ggsave(file.path(fig_dir, "Step03A_Fig2A_GSE118828_GPNMB_source_high_grade.pdf"), p_source, width = 8.0, height = 3.1)

sample_long <- sample_specificity %>%
  select(sample_label, epithelial_fraction_among_GPNMB_pos, microenvironment_fraction_among_GPNMB_pos) %>%
  pivot_longer(cols = -sample_label, names_to = "source", values_to = "fraction") %>%
  mutate(
    source = recode(
      source,
      epithelial_fraction_among_GPNMB_pos = "Epithelial compartment",
      microenvironment_fraction_among_GPNMB_pos = "Microenvironment / non-epithelial"
    )
  )

p_sample <- ggplot(sample_long, aes(x = sample_label, y = fraction, fill = source)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "External validation: sample-wise GPNMB source in high-grade serous samples",
    x = NULL,
    y = "Fraction among GPNMB-positive cells",
    fill = NULL
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(file.path(fig_dir, "Step03A_Fig2B_GSE118828_patientwise_GPNMB_source_high_grade.png"), p_sample, width = 8.0, height = 4.2, dpi = 450)
ggsave(file.path(fig_dir, "Step03A_Fig2B_GSE118828_patientwise_GPNMB_source_high_grade.pdf"), p_sample, width = 8.0, height = 4.2)

dot_df <- gpnmb_by_class %>%
  filter(analysis_group == "High_grade_serous") %>%
  mutate(major_cell_class = factor(major_cell_class, levels = rev(source_levels)))

p_dot <- ggplot(dot_df, aes(x = mean_GPNMB_expr, y = major_cell_class)) +
  geom_point(aes(size = GPNMB_pos_fraction), alpha = 0.85) +
  scale_size_continuous(labels = percent_format(accuracy = 1), range = c(1.5, 8), name = "GPNMB+ fraction") +
  labs(
    title = "External validation: GPNMB expression by cell class",
    x = "Mean log-normalized GPNMB expression",
    y = NULL
  ) +
  theme(legend.position = "right")

ggsave(file.path(fig_dir, "Step03A_Fig2C_GSE118828_GPNMB_expression_by_cellclass.png"), p_dot, width = 6.6, height = 4.0, dpi = 450)
ggsave(file.path(fig_dir, "Step03A_Fig2C_GSE118828_GPNMB_expression_by_cellclass.pdf"), p_dot, width = 6.6, height = 4.0)

umap_df <- as.data.frame(Embeddings(seu, "umap")) %>%
  tibble::rownames_to_column("cell")
colnames(umap_df)[2:3] <- c("UMAP_1", "UMAP_2")
umap_df <- umap_df %>%
  left_join(meta, by = "cell")

p_umap <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = major_cell_class)) +
  geom_point(size = 0.18, alpha = 0.75) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = "GSE118828 marker-defined cell classes", color = "Cell class") +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "Step03A_FigS_GSE118828_UMAP_cellclass.png"), p_umap, width = 7.5, height = 5.2, dpi = 450)
ggsave(file.path(fig_dir, "Step03A_FigS_GSE118828_UMAP_cellclass.pdf"), p_umap, width = 7.5, height = 5.2)

saveRDS(seu, file.path(proc_dir, "Step03A_GSE118828_seurat_GPNMB_external_validation.rds"))

sink(file.path(tab_dir, "Step03A_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step03A GSE118828 external validation completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step03A_GSE118828_GO_NO_GO_external_validation.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step03A_Fig2A_GSE118828_GPNMB_source_high_grade.png"))
message("  ", file.path(fig_dir, "Step03A_Fig2B_GSE118828_patientwise_GPNMB_source_high_grade.png"))
