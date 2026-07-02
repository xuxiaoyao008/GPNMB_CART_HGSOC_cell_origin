# GPNMB CAR T HGSOC Cell-of-Origin Reanalysis

This repository accompanies the manuscript-associated analysis:

**Cell-of-origin resolution refines GPNMB CAR T target prioritization in high-grade serous ovarian cancer**

The code reanalyses public ovarian cancer single-cell and spatial transcriptomic datasets to evaluate whether GPNMB signal in high-grade serous ovarian cancer (HGSOC) is primarily malignant epithelial-cell restricted or frequently contributed by tumor-microenvironment compartments.

## Project Status

This is an open, manuscript-associated research-code repository. It contains the original R scripts, documentation, and output folders needed to regenerate summary tables and publication-oriented figures after the public source datasets are downloaded from GEO.

Raw human genomics data are not redistributed in this repository. The analysis is designed around public accession numbers and local user-provided downloads.

## Public Datasets

No new raw data were generated. The analysis uses publicly available datasets:

- `GSE184880`: HGSOC single-cell RNA-seq discovery cohort.
- `GSE118828`: independent ovarian cancer single-cell RNA-seq validation cohort.
- `GSE211956`: HGSOC spatial transcriptomics validation cohort.

Please download the raw/public files from GEO according to the accession numbers above and place them under a local raw-data directory before running the scripts.

## Repository Structure

```text
00_scripts/          R scripts for dataset reanalysis and figure generation
99_article_tables/   generated summary tables; raw data are not tracked here
99_article_figures/  generated article figures; raw image outputs are not tracked here
docs/                static project overview page
.github/             issue templates, pull request template, and CI workflow
```

## Requirements

The scripts were written for R-based analysis workflows and use common packages including:

- `Seurat`
- `SeuratObject`
- `Matrix`
- `dplyr`
- `tidyr`
- `ggplot2`
- `readr`
- `patchwork`
- `scales`
- `stringr`
- `forcats`

A plain package list is provided in `requirements-r.txt`. Individual scripts also check for missing packages and install from CRAN where appropriate.

## Reproduction Quick Start

1. Clone this repository.
2. Download the required public GEO datasets.
3. Start R from the repository root, or set `GPNMB_CART_ROOT` to the repository path.
4. Create local data folders such as `01_raw_data/` and `02_processed_data/` as needed.
5. Run scripts sequentially by step number.

Example:

```r
Sys.setenv(GPNMB_CART_ROOT = getwd())
source("00_scripts/Step01E_CONTINUE_Seurat5_multilayer_safe_GPNMB_cell_origin.R")
source("00_scripts/Step02A_GPNMB_CART_GSE184880_CNVlike_malignant_epithelial_refinement.R")
source("00_scripts/Step02B_GPNMB_CART_CNVlike_threshold_sensitivity_analysis.R")
source("00_scripts/Step03A_GPNMB_CART_GSE118828_external_validation.R")
source("00_scripts/Step05A_GPNMB_CART_GSE211956_spatial_validation.R")
source("00_scripts/Step06E_GPNMB_CART_Figure1_compact_no_ytitle_v3.R")
```

Some early scripts are continuation scripts and expect an in-memory Seurat object produced by the preceding workflow. See each script header before running.

## Workflow

| Step | Script | Purpose |
| --- | --- | --- |
| 01E | `Step01E_CONTINUE_Seurat5_multilayer_safe_GPNMB_cell_origin.R` | GSE184880 single-cell GPNMB cell-source analysis. |
| 02A | `Step02A_GPNMB_CART_GSE184880_CNVlike_malignant_epithelial_refinement.R` | CNV-like epithelial refinement. |
| 02B | `Step02B_GPNMB_CART_CNVlike_threshold_sensitivity_analysis.R` | Threshold sensitivity and worst-case analysis. |
| 03A | `Step03A_GPNMB_CART_GSE118828_external_validation.R` | Independent GSE118828 validation. |
| 05A | `Step05A_GPNMB_CART_GSE211956_spatial_validation.R` | Spatial transcriptomic validation. |
| 06E | `Step06E_GPNMB_CART_Figure1_compact_no_ytitle_v3.R` | Final compact Figure 1 generation. |

## Maintenance

Issues and pull requests are welcome for:

- reproducibility problems;
- package-version compatibility;
- clearer documentation;
- safer path handling;
- improved validation scripts;
- additional public dataset checks.

Please do not upload controlled-access, private, or patient-identifiable data in issues or pull requests.

## Data Availability

All datasets reanalysed in this study are publicly available from GEO. No new human samples, clinical specimens, or animal experiments were generated for this code repository.

## Code Availability

All original R analysis code underlying this manuscript-associated workflow is provided in `00_scripts/`. Reviewers and users can access and download the code without login, password, or personal information.

## Citation

If you use or review this repository, please cite the repository using the metadata in `CITATION.cff` and cite the original GEO datasets according to their source publications.

## License

Code in this repository is released under the MIT License. See `LICENSE`.
