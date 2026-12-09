# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 5: experimental validation of individual TCR-pMHC assignments.
# Run from the repository directory in RStudio:
#   source("Figure5.R")
# Alternatively set ITRAP2_PROJECT_ROOT to the repository directory.
# Reads saved ones plus the combined staining and structural-confidence CSV.
# Prints b/c/d; a is an external schematic. Exports CSV source data and the final
# full-cohort validation summary into the shared supplementary_tables directory.

## Setup ##
if (!interactive() && grDevices::dev.cur() == 1L) {
  stop("Source Figure5.R in RStudio, or open a graphics device first (pdf(NULL) ",
       "is sufficient for CSV-only batch generation).")
}
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".")
required_packages <- c("Seurat", "SeuratObject", "ITRAP2", "readr", "dplyr",
  "tidyr", "tibble", "stringr", "purrr", "ggplot2", "ggrepel", "patchwork",
  "ComplexHeatmap", "circlize", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})
source(file.path(project_root, "Figure5_helper.R"), local = TRUE)

# Edit this path if the Zenodo table is saved elsewhere.
# Download: https://doi.org/10.5281/zenodo.24969090
fig5_validation_path <- file.path(project_root, "input_data", "experimental", "ITRAP2_TCR-PMHC_validation.csv")
fig5_input_files <- c(
  ones = file.path(project_root, "input_data/saved_objects", "ones.Rds"),
  validation = fig5_validation_path)
if (!all(file.exists(fig5_input_files))) stop("Missing Figure 5 input: ",
  paste(fig5_input_files[!file.exists(fig5_input_files)], collapse = ", "))
fig5_input_md5 <- tools::md5sum(fig5_input_files)
fig5_package_versions <- vapply(required_packages, function(p)
  as.character(utils::packageVersion(p)), character(1))
fig5_session_info <- utils::sessionInfo()
ones <- readRDS(fig5_input_files[["ones"]])
stopifnot(inherits(ones, "Seurat"), "pMHC" %in% names(ones@assays))

## Prepare the plotted cohort and full validation summary ##
fig5_data <- fig5_prepare_data(ones, fig5_input_files[["validation"]])
fig5_knock_in <- fig5_data$knock_in
fig5_valid <- fig5_data$valid
fig5_validation_summary <- fig5_data$staining_summary
message("Full staining summary: ", nrow(fig5_validation_summary), " TCR-pMHC pairs from ",
        dplyr::n_distinct(fig5_validation_summary$TCR_name), " TCRs.")
message("Main figure cohort: ", dplyr::n_distinct(fig5_knock_in$TCR_pMHC),
        " assigned/tested pairs; excluded pairs remain in the full summary and cohort table.")

## a: TCR knock-in and tetramer-staining workflow ##
# The experimental workflow schematic is prepared outside R.
message("Figure 5a is the separately prepared experimental-validation schematic.")

## b: Raw pMHC signals and staining outcomes in tested clones ##
fig5_b_result <- fig5_make_panel_b(ones, fig5_knock_in, fig5_valid)
fig5_b <- fig5_b_result$heatmap
fig5_b_draw <- fig5_b_result$draw
fig5_b_draw()

## c: Classification performance across metric thresholds ##
# Descriptive F2 optimization requires at least 20% of tested pairs to be retained.
# All six source metrics are calculated; five are displayed in main Figure 5.
fig5_cd_result <- fig5_make_panels_cd(fig5_knock_in, fig5_valid,
  struct_variable = "af_confidence", recall_weight = 2,
  min_retained_fraction = .20)
fig5_c <- fig5_cd_result$c
print(fig5_c)
print(fig5_cd_result$cutoffs[, c("metric", "cutoff", "F2", "precision", "sensitivity",
                               "n_selected", "unresolved_retained")])

## d: pMHC delta and structural confidence by staining outcome ##
fig5_d <- fig5_cd_result$d
print(fig5_d)

## Reusable outputs and CSV supplementary tables ##
figure5_panels <- list(a = NULL, b = fig5_b_draw, c = fig5_c, d = fig5_d)
fig5_calibration_columns <- c("TCR_pMHC", "TCR_name", "BC", "clone_id", "HLA",
  "peptide", "pMHC_classification", "Status", "n_staining_records", "clone_size",
  "pMHC_deltas", "pMHC_scaled_umis", "pMHC_wclone_pvalues", "pMHC_pvalues",
  "pMHC_confidence", "af_confidence", "hla_match", "status_yes", "status_no", "status_unresolved")
fig5_calibration_export <- as.data.frame(dplyr::select(fig5_cd_result$calibration_dat,
  dplyr::all_of(fig5_calibration_columns)))
fig5_d_export <- as.data.frame(dplyr::select(fig5_cd_result$d_plot_data,
  dplyr::all_of(c(fig5_calibration_columns, "pmhc_clone_index", "pair_label", "status_label"))))
fig5_settings_export <- data.frame(setting = names(fig5_cd_result$settings),
  value = vapply(fig5_cd_result$settings, function(x) paste(x, collapse = "; "), character(1)))
fig5_source_tables <- c(list(
  Figure5_validation_summary = as.data.frame(fig5_validation_summary),
  Figure5_staining_records = as.data.frame(fig5_data$raw_staining),
  Figure5_pair_cohort = as.data.frame(fig5_data$cohort_audit)),
  fig5_b_result$tables, list(
  Figure5c_calibration_pairs = fig5_calibration_export,
  Figure5c_threshold_profiles = as.data.frame(fig5_cd_result$profiles),
  Figure5c_selected_thresholds = as.data.frame(fig5_cd_result$cutoffs),
  Figure5c_plotted_values = as.data.frame(fig5_cd_result$c_plot_data),
  Figure5d_pairs = fig5_d_export,
  Figure5d_threshold_lines = fig5_cd_result$d_threshold_lines,
  Figure5_analysis_settings = fig5_settings_export,
  Figure5_inputs = data.frame(input = names(fig5_input_files), path = unname(fig5_input_files),
    md5 = unname(fig5_input_md5)),
  Figure5_package_versions = data.frame(package = names(fig5_package_versions),
    version = unname(fig5_package_versions))))
fig5_descriptions <- c(
  Figure5_validation_summary = "Full final 20-column staining summary: every labelled tested pair, both structural scores, sequences/CDRs and available ITRAP2 metrics; includes pairs outside the main plotted cohort.",
  Figure5_staining_records = "Current staining records in source order, including supplied restaining labels and cytometry measurements; CD3 counts are distinct from tetramer-positive event counts.",
  Figure5_pair_cohort = "All stained pairs, conservative collapsed labels, replicate counts, plotting eligibility and missing-assignment exclusions.",
  fig5_b_result$descriptions,
  Figure5c_calibration_pairs = "One row per assigned/tested pair, all source confidence metrics and resolved label indicators; unresolved pairs retained explicitly.",
  Figure5c_threshold_profiles = "All six source metrics at every observed finite cutoff; counts, F2/precision/sensitivity, unresolved retention and 20% eligibility flag.",
  Figure5c_selected_thresholds = "Original first-maximum F2 rule among eligible cutoffs, one per metric; exact cutoff and displayed label retained.",
  Figure5c_plotted_values = "Long-form values for the five main-figure threshold panels, including transformed p-value x coordinates and point sizes via n_selected.",
  Figure5d_pairs = "Exact donor-faceted delta/AF points, statuses and disambiguated pMHC labels; no delta zoom or y-axis clipping.",
  Figure5d_threshold_lines = "F2-selected delta and AF cutoffs drawn in all four donor facets.",
  Figure5_analysis_settings = "Optimization, replicate-label, missing-score, threshold-tie and display conventions.",
  Figure5_inputs = "Primary input paths and MD5 checksums.",
  Figure5_package_versions = "Versions of packages required by this reproduction script.")
fig5_export_panels <- c(Figure5_validation_summary = "all", Figure5_staining_records = "all",
  Figure5_pair_cohort = "all", fig5_b_result$panels,
  Figure5c_calibration_pairs = "c,d", Figure5c_threshold_profiles = "c",
  Figure5c_selected_thresholds = "c,d", Figure5c_plotted_values = "c",
  Figure5d_pairs = "d", Figure5d_threshold_lines = "d", Figure5_analysis_settings = "all",
  Figure5_inputs = "all", Figure5_package_versions = "all")
fig5_notes <- c(
  "Figure5a is an external schematic and has no numerical source-data table.",
  "The final validation summary covers the full labelled staining cohort; the figure follows the original intersection with stored eligible ITRAP2 assignments. Missing pair metrics are not imputed.",
  "Summary structural scores are retained as supplied decimal text to preserve precision. Both af_confidence and ipsae_d0dom are included; the main figure uses AF confidence.",
  "ITRAP2_TCR-PMHC_validation.csv supplies the original staining records and structural scores; source record-order columns preserve replicates and unmatched score records.",
  "The 2026-12-09 restaining update replaces one measurement record per restained pair. CD3 frequency/count are separate optional fields; unsupplied tetramer-positive event counts are missing, not inferred.",
  "Only yes/no labels contribute TP/FP/FN and performance denominators. Unresolved pairs still contribute observed cutoff candidates and the original minimum 20% retained-pair rule.",
  "The same tested cohort selects and describes thresholds. These are exploratory in-sample operating points, not independently validated predictive performance.",
  "P-values pass at <= cutoff; other metrics pass at >= cutoff. Tied maximum F2 values use the first cutoff in ascending order, as in the source script.",
  "The source F2 definition returns NA when precision/recall are undefined or both zero; this behavior is preserved in the threshold table.",
  "Clone size remains in the six-metric numerical analysis but is not one of the five displayed main-figure curves.",
  fig5_b_result$notes)
figure5_source_data <- fig5_source_tables
figure5_provenance <- list(input_md5 = fig5_input_md5, package_versions = fig5_package_versions,
  settings = fig5_cd_result$settings, notes = fig5_notes, session_info = fig5_session_info)
stopifnot(identical(unname(tools::md5sum(fig5_input_files)), unname(fig5_input_md5)))
source(file.path(project_root, "export_figure_source_data.R"))
figure5_csv_index <- write_figure_source_tables(5L, fig5_source_tables,
  fig5_descriptions, fig5_export_panels, project_root = project_root, notes = fig5_notes)
message("Figure 5 panels b/c/d and the full validation summary are ready. ",
        "CSV index: supplementary_tables/Figure5_source_data_index.csv; ",
        "final table: supplementary_tables/Figure5_validation_summary.csv.")
