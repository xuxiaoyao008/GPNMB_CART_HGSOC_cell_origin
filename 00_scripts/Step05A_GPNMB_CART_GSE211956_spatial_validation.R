# ============================================================
# Cell GPNMB CAR-T Matters Arising project
# Step 05A:
#   Spatial validation in HGSOC using GSE211956 Visium
#
# Fixed project directory:
#   <project root>
#
# Purpose:
#   Add the missing "spatial evidence" layer for a Cell/Letter-level
#   Matters Arising:
#
#   Does GPNMB spatial signal co-localize more with myeloid/TAM and stromal
#   programs than with epithelial/tumor-nest programs in HGSOC Visium data?
#
# Dataset:
#   GSE211956
#   Spatial transcriptomics reveals ovarian cancer subclones with different
#   microenvironments
#   8 Visium HGSOC samples + 5 scRNA samples
#
# Main outputs:
#   <project root>/99_article_tables/
#     Step05A_GSE211956_spatial_read_status.csv
#     Step05A_GSE211956_spatial_GPNMB_spot_program_summary.csv
#     Step05A_GSE211956_GO_NO_GO_spatial_validation.csv
#
#   <project root>/99_article_figures/
#     Step05A_Fig2D_GSE211956_GPNMB_spatial_program_association.png/pdf
#     Step05A_Fig2E_GSE211956_GPNMB_high_spot_source_fraction.png/pdf
#     Step05A_Fig2F_GSE211956_samplewise_GPNMB_high_source_fraction.png/pdf
#
# Notes:
#   1) This is a spatial-transcriptomic program analysis, not single-cell
#      deconvolution. It is intended as an orthogonal spatial layer.
#   2) A strong result is:
#        GPNMB-high spots are enriched for myeloid/TAM and/or stromal programs,
#        and not primarily epithelial-program dominant.
#   3) If the file structure differs from expected 10x Visium layout, the
#      script will still export a full manifest and read-status table.
# ============================================================

options(stringsAsFactors = FALSE)
options(timeout = 3600)
set.seed(20260630)

root_dir <- normalizePath(Sys.getenv("GPNMB_CART_ROOT", unset = getwd()), mustWork = FALSE)
subdirs <- c("00_scripts", "01_raw_data", "02_processed_data", "03_results", "99_article_figures", "99_article_tables")
for (d in subdirs) dir.create(file.path(root_dir, d), recursive = TRUE, showWarnings = FALSE)

raw_dir  <- file.path(root_dir, "01_raw_data")
proc_dir <- file.path(root_dir, "02_processed_data")
fig_dir  <- file.path(root_dir, "99_article_figures")
tab_dir  <- file.path(root_dir, "99_article_tables")

gse_id <- "GSE211956"
gse_dir <- file.path(raw_dir, gse_id)
extract_dir <- file.path(gse_dir, paste0(gse_id, "_RAW_extracted"))
dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

required_pkgs <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "dplyr", "tidyr",
  "ggplot2", "readr", "scales", "stringr", "patchwork"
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
  library(data.table)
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
# 1. Visium sample map from GEO
# -----------------------------
visium_map <- tibble::tribble(
  ~gsm,        ~sample_label,        ~response_group,
  "GSM6506110", "poor_response_P1",   "poor_response",
  "GSM6506111", "good_response_P2",   "good_response",
  "GSM6506112", "good_response_P3",   "good_response",
  "GSM6506113", "partial_response_P4","partial_response",
  "GSM6506114", "good_response_P5",   "good_response",
  "GSM6506115", "partial_response_P6","partial_response",
  "GSM6506116", "poor_response_P7",   "poor_response",
  "GSM6506117", "poor_response_P8",   "poor_response"
)
write_csv(visium_map, file.path(tab_dir, "Step05A_GSE211956_visium_sample_map.csv"))

# -----------------------------
# 2. Download and extract GSE211956 RAW tar
# -----------------------------
raw_tar <- file.path(gse_dir, "GSE211956_RAW.tar")
expected_size_min <- 200e6  # GEO says 284.4 Mb

urls <- c(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211956/suppl/GSE211956_RAW.tar",
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE211956&format=file"
)

if (!file.exists(raw_tar) || is.na(file.info(raw_tar)$size) || file.info(raw_tar)$size < expected_size_min) {
  if (file.exists(raw_tar)) unlink(raw_tar)
  ok <- FALSE

  if (!requireNamespace("curl", quietly = TRUE)) {
    install.packages("curl", repos = "https://cloud.r-project.org")
  }

  for (u in urls) {
    message("Downloading ", gse_id, " RAW tar from: ", u)
    try({
      curl::curl_download(
        url = u,
        destfile = raw_tar,
        mode = "wb",
        quiet = FALSE,
        handle = curl::new_handle(
          connecttimeout = 120,
          timeout = 3600,
          low_speed_time = 300,
          low_speed_limit = 1
        )
      )
    }, silent = TRUE)

    ok <- file.exists(raw_tar) && file.info(raw_tar)$size > expected_size_min
    if (ok) break

    if (file.exists(raw_tar)) unlink(raw_tar)

    try({
      download.file(u, destfile = raw_tar, mode = "wb", method = "libcurl", quiet = FALSE)
    }, silent = TRUE)

    ok <- file.exists(raw_tar) && file.info(raw_tar)$size > expected_size_min
    if (ok) break
    if (file.exists(raw_tar)) unlink(raw_tar)
  }

  if (!ok) {
    stop(
      "Download failed. Manual fallback:\n",
      "Download GSE211956_RAW.tar from GEO and place it here:\n",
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
manifest <- data.frame(path = all_files, basename = basename(all_files), dirname = dirname(all_files))
write_csv(manifest, file.path(tab_dir, "Step05A_GSE211956_raw_file_manifest.csv"))

# -----------------------------
# 3. Robust Visium matrix reader
# -----------------------------
find_sample_files <- function(files_all, gsm, label) {
  bn <- basename(files_all)
  dn <- dirname(files_all)

  sample_hit <- grepl(gsm, bn, ignore.case = TRUE) |
    grepl(gsm, dn, ignore.case = TRUE) |
    grepl(label, bn, fixed = TRUE) |
    grepl(label, dn, fixed = TRUE)

  files_sample <- files_all[sample_hit]

  # If sample files are in a compressed zip/tar inside the GEO tar, extract them.
  compressed <- files_sample[grepl("\\.(zip|tar|tar\\.gz|tgz)$", basename(files_sample), ignore.case = TRUE)]
  for (cf in compressed) {
    outd <- file.path(dirname(cf), paste0(tools::file_path_sans_ext(basename(cf)), "_extracted"))
    dir.create(outd, recursive = TRUE, showWarnings = FALSE)
    if (length(list.files(outd, recursive = TRUE)) == 0) {
      message("Extracting nested archive: ", basename(cf))
      if (grepl("\\.zip$", cf, ignore.case = TRUE)) {
        try(utils::unzip(cf, exdir = outd), silent = TRUE)
      } else {
        try(utils::untar(cf, exdir = outd), silent = TRUE)
      }
    }
  }

  # Refresh after nested extraction.
  files_all2 <- list.files(extract_dir, recursive = TRUE, full.names = TRUE)
  bn2 <- basename(files_all2)
  dn2 <- dirname(files_all2)
  sample_hit2 <- grepl(gsm, bn2, ignore.case = TRUE) |
    grepl(gsm, dn2, ignore.case = TRUE) |
    grepl(label, bn2, fixed = TRUE) |
    grepl(label, dn2, fixed = TRUE)

  files_all2[sample_hit2]
}

read_mtx_set <- function(sample_files, gsm, label) {
  bn <- basename(sample_files)

  mtx <- sample_files[grepl("matrix\\.mtx(\\.gz)?$", bn, ignore.case = TRUE)]
  bar <- sample_files[grepl("barcodes.*tsv(\\.gz)?$", bn, ignore.case = TRUE)]
  feat <- sample_files[grepl("(features|genes).*tsv(\\.gz)?$", bn, ignore.case = TRUE)]

  if (length(mtx) == 0 || length(bar) == 0 || length(feat) == 0) {
    return(NULL)
  }

  # Prefer matching directory.
  best <- NULL
  for (m in mtx) {
    dd <- dirname(m)
    b2 <- bar[dirname(bar) == dd]
    f2 <- feat[dirname(feat) == dd]
    if (length(b2) > 0 && length(f2) > 0) {
      best <- list(mtx = m, barcodes = b2[1], features = f2[1])
      break
    }
  }

  if (is.null(best)) {
    best <- list(mtx = mtx[1], barcodes = bar[1], features = feat[1])
  }

  message("  reading MTX matrix: ", basename(best$mtx))
  mat <- ReadMtx(
    mtx = best$mtx,
    cells = best$barcodes,
    features = best$features,
    feature.column = 2,
    unique.features = TRUE
  )

  colnames(mat) <- paste0(label, "_", colnames(mat))
  mat
}

read_h5_set <- function(sample_files, gsm, label) {
  h5 <- sample_files[grepl("\\.h5$", basename(sample_files), ignore.case = TRUE)]
  if (length(h5) == 0) return(NULL)

  for (hf in h5) {
    message("  trying h5 matrix: ", basename(hf))
    mat <- tryCatch({
      Read10X_h5(hf)
    }, error = function(e) NULL)

    if (!is.null(mat)) {
      if (is.list(mat)) {
        # Use Gene Expression matrix if available.
        if ("Gene Expression" %in% names(mat)) mat <- mat[["Gene Expression"]] else mat <- mat[[1]]
      }
      colnames(mat) <- paste0(label, "_", colnames(mat))
      return(mat)
    }
  }

  NULL
}

read_csv_set <- function(sample_files, gsm, label) {
  tab <- sample_files[grepl("\\.(csv|tsv|txt|csv\\.gz|tsv\\.gz|txt\\.gz)$", basename(sample_files), ignore.case = TRUE)]
  tab <- tab[!grepl("tissue_positions|scalefactors|metrics|features|genes|barcodes", basename(tab), ignore.case = TRUE)]

  if (length(tab) == 0) return(NULL)

  known_genes <- c("GPNMB", "EPCAM", "KRT8", "KRT18", "PAX8", "LST1", "TYROBP", "C1QA", "COL1A1", "VWF", "CD3D", "MS4A1")

  for (tf in tab) {
    message("  trying table matrix: ", basename(tf))
    dt <- tryCatch({
      data.table::fread(tf, data.table = FALSE, check.names = FALSE)
    }, error = function(e) NULL)

    if (is.null(dt) || nrow(dt) < 100 || ncol(dt) < 10) next

    first <- dt[[1]]
    if (!is.numeric(first) || any(grepl("^[A-Za-z]", as.character(first[seq_len(min(10, length(first)))])))) {
      row_ids <- make.unique(as.character(first))
      dt <- dt[, -1, drop = FALSE]
      rownames(dt) <- row_ids
    }

    mat <- suppressWarnings(as.matrix(sapply(dt, as.numeric)))
    rownames(mat) <- rownames(dt)
    colnames(mat) <- colnames(dt)
    mat[is.na(mat)] <- 0

    genes_rows <- length(intersect(known_genes, rownames(mat)))
    genes_cols <- length(intersect(known_genes, colnames(mat)))
    if (genes_cols > genes_rows) mat <- t(mat)

    if (nrow(mat) < 1000 || ncol(mat) < 20) next

    colnames(mat) <- paste0(label, "_", make.unique(colnames(mat)))
    rownames(mat) <- make.unique(rownames(mat))
    return(Matrix::Matrix(mat, sparse = TRUE))
  }

  NULL
}

read_one_visium_sample <- function(gsm, label, response_group, files_all) {
  message("\nReading sample ", gsm, " / ", label)
  sf <- find_sample_files(files_all, gsm, label)

  if (length(sf) == 0) {
    return(list(status = "missing_sample_files", object = NULL, n_files = 0))
  }

  mat <- read_h5_set(sf, gsm, label)
  if (is.null(mat)) mat <- read_mtx_set(sf, gsm, label)
  if (is.null(mat)) mat <- read_csv_set(sf, gsm, label)

  if (is.null(mat)) {
    return(list(status = "matrix_not_read", object = NULL, n_files = length(sf)))
  }

  meta <- data.frame(
    gsm = rep(gsm, ncol(mat)),
    sample_label = rep(label, ncol(mat)),
    response_group = rep(response_group, ncol(mat)),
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

  # Try to attach spatial coordinates if available.
  # This is not required for the program association analysis.
  coord_files <- sf[grepl("tissue_positions|positions", basename(sf), ignore.case = TRUE) &
                      grepl("\\.(csv|tsv|txt|csv\\.gz|tsv\\.gz|txt\\.gz)$", basename(sf), ignore.case = TRUE)]
  if (length(coord_files) > 0) {
    coord <- tryCatch({
      data.table::fread(coord_files[1], data.table = FALSE, header = FALSE)
    }, error = function(e) NULL)

    if (!is.null(coord) && ncol(coord) >= 5) {
      colnames(coord)[1:min(6, ncol(coord))] <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col")[1:min(6, ncol(coord))]
      coord$cell <- paste0(label, "_", coord$barcode)
      coord <- coord[coord$cell %in% colnames(obj), , drop = FALSE]
      if (nrow(coord) > 0) {
        obj$spatial_array_row <- NA_real_
        obj$spatial_array_col <- NA_real_
        obj$spatial_pxl_row <- NA_real_
        obj$spatial_pxl_col <- NA_real_
        obj$spatial_in_tissue <- NA_real_

        idx <- match(coord$cell, colnames(obj))
        obj$spatial_array_row[idx] <- suppressWarnings(as.numeric(coord$array_row))
        obj$spatial_array_col[idx] <- suppressWarnings(as.numeric(coord$array_col))
        obj$spatial_pxl_row[idx] <- suppressWarnings(as.numeric(coord$pxl_row))
        obj$spatial_pxl_col[idx] <- suppressWarnings(as.numeric(coord$pxl_col))
        obj$spatial_in_tissue[idx] <- suppressWarnings(as.numeric(coord$in_tissue))
      }
    }
  }

  list(status = "read_ok", object = obj, n_files = length(sf))
}

# -----------------------------
# 4. Read all Visium samples
# -----------------------------
objects <- list()
status_list <- list()

for (i in seq_len(nrow(visium_map))) {
  res <- read_one_visium_sample(
    gsm = visium_map$gsm[i],
    label = visium_map$sample_label[i],
    response_group = visium_map$response_group[i],
    files_all = all_files
  )

  status_list[[visium_map$gsm[i]]] <- tibble(
    gsm = visium_map$gsm[i],
    sample_label = visium_map$sample_label[i],
    response_group = visium_map$response_group[i],
    status = res$status,
    n_sample_related_files = res$n_files,
    n_spots = ifelse(is.null(res$object), NA_integer_, ncol(res$object)),
    n_genes = ifelse(is.null(res$object), NA_integer_, nrow(res$object))
  )

  if (!is.null(res$object)) objects[[visium_map$gsm[i]]] <- res$object
}

read_status <- bind_rows(status_list)
write_csv(read_status, file.path(tab_dir, "Step05A_GSE211956_spatial_read_status.csv"))

if (length(objects) < 2) {
  stop(
    "Too few Visium samples were read successfully. See:\n",
    file.path(tab_dir, "Step05A_GSE211956_spatial_read_status.csv"), "\n",
    file.path(tab_dir, "Step05A_GSE211956_raw_file_manifest.csv")
  )
}

message("Merging ", length(objects), " Visium samples.")
vis <- merge(objects[[1]], y = objects[-1], merge.data = FALSE)
rm(objects)
gc()

# -----------------------------
# 5. Basic normalization
# -----------------------------
DefaultAssay(vis) <- "RNA"
vis[["percent.mt"]] <- PercentageFeatureSet(vis, pattern = "^MT-")

qc <- vis@meta.data %>%
  tibble::rownames_to_column("spot") %>%
  group_by(sample_label, response_group) %>%
  summarise(
    n_spots = n(),
    median_nFeature_RNA = median(nFeature_RNA),
    median_nCount_RNA = median(nCount_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  )
write_csv(qc, file.path(tab_dir, "Step05A_GSE211956_spatial_QC_by_sample.csv"))

# mild QC
vis <- subset(vis, subset = nFeature_RNA >= 100 & percent.mt <= 40)
message("Spots after QC: ", ncol(vis))

vis <- NormalizeData(vis, verbose = FALSE)

# -----------------------------
# 6. Get normalized and count matrices, Seurat v5-safe
# -----------------------------
get_full_layer <- function(obj, layer = c("data", "counts"), assay = "RNA") {
  layer <- match.arg(layer)
  assay_obj <- obj[[assay]]
  layers <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))

  if (length(layers) == 0) {
    return(GetAssayData(obj, assay = assay, slot = layer))
  }

  exact <- layers[layers == layer]
  pref <- grep(paste0("^", layer, "(\\.|$)"), layers, value = TRUE)

  if (length(exact) == 1) {
    mat <- SeuratObject::LayerData(assay_obj, layer = exact, fast = FALSE)
    if (ncol(mat) == nrow(obj) && nrow(mat) != nrow(obj)) mat <- Matrix::t(mat)
    if (ncol(mat) == ncol(obj)) return(mat[, colnames(obj), drop = FALSE])
  }

  if (length(pref) >= 1) {
    mats <- lapply(pref, function(lyr) {
      m <- SeuratObject::LayerData(assay_obj, layer = lyr, fast = FALSE)
      if (ncol(m) == nrow(obj) && nrow(m) != nrow(obj)) m <- Matrix::t(m)
      m
    })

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

    return(out[, colnames(obj), drop = FALSE])
  }

  stop("Could not retrieve layer ", layer)
}

data_mat <- get_full_layer(vis, "data", "RNA")
counts_mat <- get_full_layer(vis, "counts", "RNA")

# -----------------------------
# 7. Spatial program scores
# -----------------------------
score_genes <- function(mat, genes) {
  gp <- intersect(genes, rownames(mat))
  if (length(gp) == 0) return(rep(0, ncol(mat)))
  Matrix::colMeans(mat[gp, , drop = FALSE])
}

program_sets <- list(
  Epithelial_tumor = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "PAX8", "MUC16", "MUC1", "CLDN4"),
  Myeloid_TAM = c("LST1", "TYROBP", "FCER1G", "C1QA", "C1QB", "C1QC", "CD68", "CD14", "FCGR3A", "APOE", "SPP1", "TREM2", "CD163", "MRC1"),
  Fibroblast_stromal = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "ACTA2", "TAGLN", "FAP"),
  Endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "CLDN5", "FLT1"),
  Lymphoid = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "MS4A1", "CD79A")
)

program_score <- data.frame(spot = colnames(vis), check.names = FALSE)
for (nm in names(program_sets)) {
  message("Scoring spatial program: ", nm)
  program_score[[paste0("score_", nm)]] <- as.numeric(score_genes(data_mat, program_sets[[nm]]))
}
rownames(program_score) <- program_score$spot

if (!"GPNMB" %in% rownames(data_mat)) {
  stop("GPNMB not detected in GSE211956 Visium expression matrix.")
}
vis$GPNMB_expr <- as.numeric(data_mat["GPNMB", colnames(vis)])
vis$GPNMB_count <- if ("GPNMB" %in% rownames(counts_mat)) as.numeric(counts_mat["GPNMB", colnames(vis)]) else NA_real_
vis$GPNMB_pos <- vis$GPNMB_count > 0

score_cols <- grep("^score_", colnames(program_score), value = TRUE)
prog_mat <- as.matrix(program_score[, score_cols, drop = FALSE])
best_idx <- max.col(prog_mat, ties.method = "first")
best_score <- prog_mat[cbind(seq_len(nrow(prog_mat)), best_idx)]
best_program <- gsub("^score_", "", score_cols[best_idx])
best_program[best_score <= 0] <- "Unassigned"

vis$dominant_spatial_program <- best_program[match(colnames(vis), program_score$spot)]
for (cc in score_cols) {
  vis[[cc]] <- program_score[[cc]][match(colnames(vis), program_score$spot)]
}

meta <- vis@meta.data %>%
  tibble::rownames_to_column("spot") %>%
  mutate(
    dominant_spatial_program = as.character(dominant_spatial_program),
    GPNMB_high_samplewise = FALSE
  )

# Define GPNMB-high spots sample-wise: top quartile among spots with GPNMB > 0,
# or top 15% among all spots if too few positive spots.
meta <- meta %>%
  group_by(sample_label) %>%
  mutate(
    GPNMB_high_threshold = ifelse(
      sum(GPNMB_expr > 0, na.rm = TRUE) >= 20,
      quantile(GPNMB_expr[GPNMB_expr > 0], 0.75, na.rm = TRUE),
      quantile(GPNMB_expr, 0.85, na.rm = TRUE)
    ),
    GPNMB_high_samplewise = GPNMB_expr >= GPNMB_high_threshold & GPNMB_expr > 0
  ) %>%
  ungroup()

vis$GPNMB_high_samplewise <- meta$GPNMB_high_samplewise[match(colnames(vis), meta$spot)]

# -----------------------------
# 8. Association analyses
# -----------------------------
# Spearman correlations by sample
cor_by_sample <- lapply(unique(meta$sample_label), function(s) {
  df <- meta %>% filter(sample_label == s)
  bind_rows(lapply(names(program_sets), function(pn) {
    score_col <- paste0("score_", pn)
    tibble(
      sample_label = s,
      response_group = unique(df$response_group)[1],
      program = pn,
      n_spots = nrow(df),
      spearman_rho = suppressWarnings(cor(df$GPNMB_expr, df[[score_col]], method = "spearman", use = "pairwise.complete.obs")),
      median_program_score_GPNMB_high = median(df[[score_col]][df$GPNMB_high_samplewise], na.rm = TRUE),
      median_program_score_GPNMB_low = median(df[[score_col]][!df$GPNMB_high_samplewise], na.rm = TRUE),
      delta_high_minus_low = median_program_score_GPNMB_high - median_program_score_GPNMB_low
    )
  }))
}) %>% bind_rows()

write_csv(cor_by_sample, file.path(tab_dir, "Step05A_GSE211956_spatial_GPNMB_program_association_by_sample.csv"))

cor_overall <- cor_by_sample %>%
  group_by(program) %>%
  summarise(
    n_samples = n(),
    median_spearman_rho = median(spearman_rho, na.rm = TRUE),
    mean_spearman_rho = mean(spearman_rho, na.rm = TRUE),
    median_delta_high_minus_low = median(delta_high_minus_low, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_spearman_rho))

write_csv(cor_overall, file.path(tab_dir, "Step05A_GSE211956_spatial_GPNMB_spot_program_summary.csv"))

# Dominant source of GPNMB-high spots
gpnmb_high_sources <- meta %>%
  filter(GPNMB_high_samplewise) %>%
  count(dominant_spatial_program, name = "GPNMB_high_spots") %>%
  mutate(fraction_among_GPNMB_high_spots = GPNMB_high_spots / sum(GPNMB_high_spots)) %>%
  arrange(desc(fraction_among_GPNMB_high_spots))

write_csv(gpnmb_high_sources, file.path(tab_dir, "Step05A_GSE211956_GPNMB_high_spot_dominant_program_fraction.csv"))

gpnmb_high_sources_by_sample <- meta %>%
  filter(GPNMB_high_samplewise) %>%
  count(sample_label, response_group, dominant_spatial_program, name = "GPNMB_high_spots") %>%
  group_by(sample_label) %>%
  mutate(fraction_among_sample_GPNMB_high_spots = GPNMB_high_spots / sum(GPNMB_high_spots)) %>%
  ungroup()

write_csv(gpnmb_high_sources_by_sample, file.path(tab_dir, "Step05A_GSE211956_GPNMB_high_spot_dominant_program_fraction_by_sample.csv"))

# Epithelial versus microenvironment dominant among GPNMB-high spots
go_no_go <- meta %>%
  filter(GPNMB_high_samplewise) %>%
  summarise(
    total_spots_after_QC = nrow(meta),
    GPNMB_high_spots = n(),
    epithelial_program_GPNMB_high_spots = sum(dominant_spatial_program == "Epithelial_tumor", na.rm = TRUE),
    myeloid_TAM_program_GPNMB_high_spots = sum(dominant_spatial_program == "Myeloid_TAM", na.rm = TRUE),
    fibroblast_stromal_program_GPNMB_high_spots = sum(dominant_spatial_program == "Fibroblast_stromal", na.rm = TRUE),
    microenvironment_program_GPNMB_high_spots = sum(dominant_spatial_program %in% c("Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid"), na.rm = TRUE),
    epithelial_program_fraction_among_GPNMB_high_spots = epithelial_program_GPNMB_high_spots / GPNMB_high_spots,
    myeloid_TAM_program_fraction_among_GPNMB_high_spots = myeloid_TAM_program_GPNMB_high_spots / GPNMB_high_spots,
    fibroblast_stromal_program_fraction_among_GPNMB_high_spots = fibroblast_stromal_program_GPNMB_high_spots / GPNMB_high_spots,
    microenvironment_program_fraction_among_GPNMB_high_spots = microenvironment_program_GPNMB_high_spots / GPNMB_high_spots
  ) %>%
  mutate(
    top_GPNMB_correlated_program = cor_overall$program[1],
    top_GPNMB_correlated_program_median_rho = cor_overall$median_spearman_rho[1],
    preliminary_classification = case_when(
      microenvironment_program_fraction_among_GPNMB_high_spots > 0.60 &
        epithelial_program_fraction_among_GPNMB_high_spots < 0.40 ~
        "Spatial validation supports microenvironment-associated GPNMB signal",
      epithelial_program_fraction_among_GPNMB_high_spots >= 0.40 &
        epithelial_program_fraction_among_GPNMB_high_spots <= 0.75 ~
        "Spatial validation suggests mixed epithelial and microenvironment GPNMB niches",
      epithelial_program_fraction_among_GPNMB_high_spots > 0.75 ~
        "Spatial validation suggests epithelial-program-dominant GPNMB signal",
      TRUE ~ "Unclear"
    ),
    recommendation = case_when(
      grepl("supports microenvironment", preliminary_classification) ~
        "Strong: include as spatial evidence that GPNMB-high HGSOC niches are not primarily epithelial-program dominant.",
      grepl("mixed", preliminary_classification) ~
        "Useful: frame as spatial niche heterogeneity and target-state stratification.",
      grepl("epithelial-program-dominant", preliminary_classification) ~
        "Weak for the current critique; use as evidence that GPNMB source is context-dependent.",
      TRUE ~ "Review sample-level spatial outputs."
    ),
    note = "Visium spots are multicellular. This analysis tests spatial program association of GPNMB-high spots rather than assigning individual cell-level source."
  )

write_csv(go_no_go, file.path(tab_dir, "Step05A_GSE211956_GO_NO_GO_spatial_validation.csv"))

# -----------------------------
# 9. Figures
# -----------------------------
program_levels <- c("Epithelial_tumor", "Myeloid_TAM", "Fibroblast_stromal", "Endothelial", "Lymphoid", "Unassigned")
pal <- c(
  "Epithelial_tumor" = "#F4A261",
  "Myeloid_TAM" = "#2A9D8F",
  "Fibroblast_stromal" = "#457B9D",
  "Endothelial" = "#90BE6D",
  "Lymphoid" = "#7B2CBF",
  "Unassigned" = "#A8A8A8"
)

p_assoc <- cor_overall %>%
  mutate(program = factor(program, levels = rev(program))) %>%
  ggplot(aes(x = median_spearman_rho, y = program)) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  geom_col(width = 0.72, fill = "#2A9D8F") +
  labs(
    title = "Spatial association between GPNMB and HGSOC niche programs",
    subtitle = "Median Spearman correlation across GSE211956 Visium samples",
    x = "Median Spearman rho with GPNMB expression",
    y = NULL
  )

ggsave(file.path(fig_dir, "Step05A_Fig2D_GSE211956_GPNMB_spatial_program_association.png"), p_assoc, width = 6.2, height = 3.6, dpi = 450)
ggsave(file.path(fig_dir, "Step05A_Fig2D_GSE211956_GPNMB_spatial_program_association.pdf"), p_assoc, width = 6.2, height = 3.6)

p_high <- gpnmb_high_sources %>%
  mutate(dominant_spatial_program = factor(dominant_spatial_program, levels = rev(program_levels))) %>%
  ggplot(aes(x = "", y = fraction_among_GPNMB_high_spots, fill = dominant_spatial_program)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = pal, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "Dominant niche programs among GPNMB-high Visium spots",
    x = NULL,
    y = "Fraction among GPNMB-high spots",
    fill = "Dominant program"
  ) +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(file.path(fig_dir, "Step05A_Fig2E_GSE211956_GPNMB_high_spot_source_fraction.png"), p_high, width = 7.8, height = 3.0, dpi = 450)
ggsave(file.path(fig_dir, "Step05A_Fig2E_GSE211956_GPNMB_high_spot_source_fraction.pdf"), p_high, width = 7.8, height = 3.0)

p_sample <- gpnmb_high_sources_by_sample %>%
  mutate(
    dominant_spatial_program = factor(dominant_spatial_program, levels = program_levels),
    sample_label = factor(sample_label, levels = visium_map$sample_label)
  ) %>%
  ggplot(aes(x = sample_label, y = fraction_among_sample_GPNMB_high_spots, fill = dominant_spatial_program)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = pal, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Sample-wise dominant programs among GPNMB-high spots",
    x = NULL,
    y = "Fraction among GPNMB-high spots",
    fill = "Dominant program"
  ) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(file.path(fig_dir, "Step05A_Fig2F_GSE211956_samplewise_GPNMB_high_source_fraction.png"), p_sample, width = 8.5, height = 4.2, dpi = 450)
ggsave(file.path(fig_dir, "Step05A_Fig2F_GSE211956_samplewise_GPNMB_high_source_fraction.pdf"), p_sample, width = 8.5, height = 4.2)

# Spatial coordinate plots if coordinates were captured
coord_meta <- meta %>%
  filter(!is.na(spatial_array_row), !is.na(spatial_array_col))

if (nrow(coord_meta) > 0) {
  p_coord <- coord_meta %>%
    mutate(sample_label = factor(sample_label, levels = visium_map$sample_label)) %>%
    ggplot(aes(x = spatial_array_col, y = -spatial_array_row, color = GPNMB_expr)) +
    geom_point(size = 0.55, alpha = 0.9) +
    facet_wrap(~sample_label, scales = "free", ncol = 4) +
    scale_color_viridis_c(option = "magma", name = "GPNMB") +
    labs(
      title = "Spatial distribution of GPNMB expression in GSE211956 Visium samples",
      x = NULL,
      y = NULL
    ) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      strip.background = element_blank()
    )

  ggsave(file.path(fig_dir, "Step05A_FigS_GSE211956_spatial_GPNMB_coordinate_plot.png"), p_coord, width = 9.5, height = 6.5, dpi = 450)
  ggsave(file.path(fig_dir, "Step05A_FigS_GSE211956_spatial_GPNMB_coordinate_plot.pdf"), p_coord, width = 9.5, height = 6.5)
}

saveRDS(vis, file.path(proc_dir, "Step05A_GSE211956_Visium_GPNMB_spatial_validation.rds"))

sink(file.path(tab_dir, "Step05A_sessionInfo.txt"))
print(sessionInfo())
sink()

message("\nDONE: Step05A GSE211956 spatial validation completed.")
message("Most important table:")
message("  ", file.path(tab_dir, "Step05A_GSE211956_GO_NO_GO_spatial_validation.csv"))
message("Most important figures:")
message("  ", file.path(fig_dir, "Step05A_Fig2D_GSE211956_GPNMB_spatial_program_association.png"))
message("  ", file.path(fig_dir, "Step05A_Fig2E_GSE211956_GPNMB_high_spot_source_fraction.png"))
message("  ", file.path(fig_dir, "Step05A_Fig2F_GSE211956_samplewise_GPNMB_high_source_fraction.png"))
