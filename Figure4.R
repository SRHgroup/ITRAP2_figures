# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 4: agreement with bulk screening and assignment/filtering comparisons.
# Run from the repository directory in RStudio:
#   source("Figure4.R")
# Alternatively set ITRAP2_PROJECT_ROOT to the repository directory.
# Reads the saved in-house Seurat object and the combined bulk-screen CSV.
# Prints panels a-e.
# All plot and source-data objects remain in the session.
# Batch use: open a graphics device before sourcing.
# Tested with R 4.3.1, Seurat 4.4.0, SeuratObject 5.0.1 and ITRAP2 0.1.0
# (installed commit 08843af); exact versions are retained in provenance below.

## Setup ##
if (!interactive() && grDevices::dev.cur() == 1L) {
  stop("Source Figure4.R in RStudio, or open a graphics device before sourcing ",
       "it in a batch run. No default Rplots.pdf will be overwritten.")
}
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
required_packages <- c("Seurat", "SeuratObject", "ITRAP2", "dplyr", "tidyr",
                       "tibble", "readr", "ggplot2", "patchwork", "eulerr",
                       "Matrix", "EnvStats", "extRemes")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})
source(file.path(project_root, "Figure4_helper.R"), local = TRUE)

ones_file <- file.path(project_root, "input_data/saved_objects", "ones.Rds")
# Edit this path if the Zenodo table is saved elsewhere.
# Download: https://doi.org/10.5281/zenodo.24969090
fig4_bulk_path <- file.path(project_root, "input_data", "experimental", "ITRAP2_bulk_validation.csv")
fig4_input_files <- c(ones = ones_file, bulk_validation = fig4_bulk_path)
if (!all(file.exists(fig4_input_files))) {
  stop("Missing Figure 4 inputs: ",
       paste(fig4_input_files[!file.exists(fig4_input_files)], collapse = ", "))
}
ones <- readRDS(ones_file)
stopifnot(inherits(ones, "Seurat"), "pMHC" %in% names(ones@assays),
  all(c("clone_id", "clone_size", "BC", "pMHC_classification", "pMHC_confidence",
        "pMHC_pvalues", "pMHC_wclone_pvalues", "productive_alpha", "productive_beta",
        "junction_alpha", "junction_beta") %in% names(ones@meta.data)),
  all(c("Barcode", "pmhc") %in% names(ones@misc$pmhc)),
  !anyDuplicated(ones@misc$pmhc$Barcode),
  !anyDuplicated(ones@misc$pmhc$pmhc))
for (layer in c("counts", "data", "scale.data")) {
  m <- SeuratObject::GetAssayData(ones, assay = "pMHC", layer = layer)
  stopifnot(identical(colnames(m), rownames(ones@meta.data)),
            all(rownames(m) %in% ones@misc$pmhc$Barcode))
}
rm(m, layer)
fig4_input_md5 <- tools::md5sum(fig4_input_files)
fig4_session_info <- utils::sessionInfo()
fig4_itrap2_description <- utils::packageDescription("ITRAP2")
fig4_package_versions <- vapply(required_packages, function(p)
  as.character(utils::packageVersion(p)), character(1))
message("Figure 4: loaded ", ncol(ones), " in-house GEMs.")

## Bulk-screen reference ##
# Download this table from Zenodo: https://doi.org/10.5281/zenodo.24969090
fig4_bulk_raw <- readr::read_csv(fig4_bulk_path, col_types = readr::cols(
  barcode = readr::col_character(), Virus_short = readr::col_character(),
  HLA = readr::col_character(), Sequence = readr::col_character(),
  BC = readr::col_character(), bulk_frequency = readr::col_double(),
  bulk_estimated_cells = readr::col_double()))
fig4_bulk_raw <- fig4_bulk_raw %>%
  mutate(pMHC_classification = paste(HLA, Sequence, sep = "_"))
stopifnot(!anyDuplicated(fig4_bulk_raw[c("BC", "pMHC_classification")]))
fig4_bulk_assayed_pmhcs <- intersect(ones@misc$pmhc$pmhc, fig4_bulk_raw$pMHC_classification)
expected_r <- fig4_bulk_raw %>%
  filter(pMHC_classification %in% ones@misc$pmhc$pmhc) %>%
  transmute(pMHC_classification, BC, value = bulk_estimated_cells) %>%
  filter(!is.na(value), value > .01)
# QC and threshold curves evaluate the 42 positive bulk-screen pMHCs.
pmhc_overlap <- intersect(ones@misc$pmhc$pmhc, unique(expected_r$pMHC_classification))
# The CSV covers BC310/311/347/355/356/358/359/360. BC388/390/392 are
# absent from this bulk reference and are not classified as negative.
stopifnot(!anyDuplicated(expected_r[c("BC", "pMHC_classification")]))

## a: Bulk and single-cell counts of pMHC-specific cells ##
fig4_ab_pairs <- ITRAP2::extract_pairs(ones, custom_columns = "BC") %>%
  mutate(pMHC_pvalues = as.numeric(pMHC_pvalues)) %>%
  filter(pMHC_pvalues < .05)
# Include every saved assignment passing permutation p < 0.05 for productive paired TCRs.
fig4_ab_observed <- fig4_ab_pairs %>%
  mutate(donor_pmhc = paste(BC, pMHC_classification, sep = ":")) %>%
  select(donor_pmhc, clone_size, clone_id) %>%
  distinct() %>%
  group_by(donor_pmhc) %>%
  summarise(n_positive_gems = sum(clone_size), .groups = "drop")
fig4_ab_source_data <- expected_r %>%
  mutate(HLA = sub("_.+", "", pMHC_classification),
         donor_pmhc = paste(BC, pMHC_classification, sep = ":"),
         single_cell = donor_pmhc %in%
           paste(fig4_ab_pairs$BC, fig4_ab_pairs$pMHC_classification, sep = ":")) %>%
  rename(bulk_estimated_cells = value) %>%
  left_join(fig4_ab_observed, by = "donor_pmhc") %>%
  mutate(n_positive_gems = tidyr::replace_na(n_positive_gems, 0))
fig4_a_source_data <- fig4_ab_source_data %>%
  mutate(x_plot = bulk_estimated_cells + 1, y_plot = n_positive_gems + 1,
         used_for_pearson = bulk_estimated_cells > 2 &
           !BC %in% c("BC388", "BC390", "BC392"))
# Pearson correlation uses untransformed counts with bulk count > 2.
# All points use +1 on log axes; the dashed regression is fitted in log display space.
fig4_a_pearson_data <- filter(fig4_a_source_data, used_for_pearson)
fig4_a_pearson <- cor(fig4_a_pearson_data$bulk_estimated_cells,
                      fig4_a_pearson_data$n_positive_gems, method = "pearson")
fig4_a_limits <- range(c(fig4_a_source_data$x_plot, fig4_a_source_data$y_plot))
fig4_a_limits[1] <- max(fig4_a_limits[1], 1)
fig4_donor_palette <- c(BC360 = "#0072B2", BC356 = "#E69F00", BC310 = "#009E73",
  BC359 = "#D55E00", BC358 = "#CC79A7", BC311 = "#56B4E9", BC355 = "#F0E442", BC347 = "#999999")
fig4_a <- ggplot(fig4_a_source_data, aes(x_plot, y_plot, colour = BC)) +
  geom_point(alpha = .6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", colour = "blue") +
  scale_x_log10(limits = fig4_a_limits, breaks = c(1, 3, 10, 32, 100)) +
  scale_y_log10(limits = fig4_a_limits, breaks = c(1, 3, 10, 32, 100)) +
  coord_fixed(ratio = 1) + theme_bw() + theme(panel.grid = element_blank()) +
  labs(x = "bulk estimated # pMHC specific cells (+1)",
       y = "single-cell # pMHC specific cells (+1)") +
  annotate("text", x = fig4_a_limits[2], y = fig4_a_limits[2],
           label = sprintf("Pearson r: %.2f", fig4_a_pearson),
           hjust = 1.05, vjust = 1.2, size = 5, colour = "red") +
  scale_colour_manual(values = fig4_donor_palette, breaks = names(fig4_donor_palette),
                      guide = guide_legend(override.aes = list(size = 3)))
print(fig4_a)

## b: Bulk-screen frequencies by single-cell detection ##
# Frequencies retain their original units and missing values.
fig4_bulk_frequency <- fig4_bulk_raw %>%
  select(BC, pMHC_classification, bulk_frequency)
stopifnot(!anyDuplicated(fig4_bulk_frequency[c("BC", "pMHC_classification")]))
fig4_b_source_data <- fig4_ab_source_data %>%
  left_join(fig4_bulk_frequency, by = c("BC", "pMHC_classification"))
stopifnot(all(is.finite(fig4_b_source_data$bulk_frequency)),
          all(fig4_b_source_data$bulk_frequency > 0))
# Fixed x-only jitter makes this redraw reproducible without altering y values.
fig4_b <- ggplot(fig4_b_source_data, aes(single_cell, bulk_frequency, colour = single_cell)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = .35, height = 0, seed = 1)) +
  scale_y_log10() +
  scale_colour_manual(values = c("FALSE" = "#F8766D", "TRUE" = "#00BFC4")) +
  theme_minimal() + theme(panel.grid = element_blank(), legend.position = "none") +
  labs(x = "Single cell", y = "bulk estimated frequency")
print(fig4_b)

## c: Bulk-screen agreement across processing steps ##
fig4_pb <- lapply(c('counts', 'data', 'scale.data'), function(layer) fig4_pseudobulk(ones, layer))
names(fig4_pb) <- c('counts', 'data', 'scale.data')
fig4_c_assignments <- lapply(fig4_pb, function(pb) fig4_assign_pairs(ones, pb,
  method = 'rosner', min_size = 4L, remove_for_params = 2L, rosner_pval_dist = 't', adjust_within = FALSE))
# Compare Rosner and extreme-distribution assignments from clones with at least four GEMs.
fig4_rones_assignments <- fig4_assign_pairs(ones, fig4_pb$scale.data, method = 'rosner',
  min_size = 4L, remove_for_params = 3L, rosner_pval_dist = 'normal')
fig4_eones_assignments <- fig4_assign_pairs(ones, fig4_pb$scale.data, method = 'extreme',
  min_size = 4L, extreme_alpha = .01, double_loc_scale = TRUE)
fig4_assignment_settings <- data.frame(
  panel = c('c', 'd', 'd'), method = c('Rosner', 'Rosner', 'Extreme'),
  min_clone_size = 4L, aggregation = 'first GEM for sparse counts; mean for dense layers',
  alpha = c(.001, .001, .01), remove_for_params = c(2L, 3L, NA_integer_),
  pvalue_distribution = c('t', 'normal', 'Gumbel'),
  within_clone_BH = c(FALSE, TRUE, TRUE), permutation_seed = 100L,
  n_permutations = 1000L, permutation_threshold = .05, stability_reference = 'all_gems')
fig4_permutation_candidates <- dplyr::bind_rows(fig4_c_assignments$scale.data,
  fig4_rones_assignments, fig4_eones_assignments) |>
  dplyr::distinct(clone_id, Barcode, .keep_all = TRUE)
fig4_fresh_permutations <- fig4_permutation_pairs(ones, fig4_permutation_candidates,
  seed = 100L, n_permutations = 1000L, stability_reference = 'all_gems')
stopifnot(nrow(fig4_fresh_permutations) == nrow(fig4_permutation_candidates),
  all(is.finite(fig4_fresh_permutations$pMHC_pvalues)),
  all(fig4_fresh_permutations$pMHC_pvalues >= 0 & fig4_fresh_permutations$pMHC_pvalues <= 1))
fig4_c_assignments[['smoothed + permutation']] <- add_permutation(fig4_c_assignments$scale.data) |>
  dplyr::filter(pMHC_pvalues < .05)
fig4_rones_assignments <- add_permutation(fig4_rones_assignments)
fig4_eones_assignments <- add_permutation(fig4_eones_assignments)
fig4_c_metrics <- dplyr::bind_rows(lapply(names(fig4_c_assignments), function(state) {
  cbind(State = state, fig4_pair_qc(fig4_c_assignments[[state]]))
}))
fig4_c_data <- fig4_c_metrics |>
  tidyr::pivot_longer(c(F1, Precision, Sensitivity), names_to = 'Metric', values_to = 'Value') |>
  dplyr::mutate(State = factor(State, levels = names(fig4_c_assignments)),
    Metric = factor(Metric, levels = c('F1', 'Precision', 'Sensitivity')))
fig4_c <- ggplot2::ggplot(fig4_c_data, ggplot2::aes(State, Value, fill = State)) +
  ggplot2::geom_col(width = .9) + ggplot2::facet_wrap(~Metric, ncol = 1) +
  ggplot2::scale_x_discrete(labels = c(counts = 'raw', data = 'scaled',
    scale.data = 'smoothed', 'smoothed + permutation' = 'smoothed\n+permutation')) +
  ggplot2::scale_fill_manual(values = c('#F8766D', '#000080', '#00BFC4', '#C77CFF')) +
  ggplot2::scale_y_continuous(limits = c(0, .6), expand = ggplot2::expansion(mult = c(0, .02))) +
  ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = 'none', strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = 'bold'),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
print(fig4_c)

## d: Overlap of permutation-filtered assignment methods ##
fig4_d_sets <- list(
  'Rosner+Permutation' = fig4_tcr_peptide_set(dplyr::filter(fig4_rones_assignments, pMHC_pvalues < .05)),
  'Extreme+Permutation' = fig4_tcr_peptide_set(dplyr::filter(fig4_eones_assignments, pMHC_pvalues < .05)))
fig4_d_membership <- data.frame(key = unique(unlist(fig4_d_sets)))
for (name in names(fig4_d_sets)) fig4_d_membership[[name]] <- fig4_d_membership$key %in% fig4_d_sets[[name]]
fig4_d_shared <- length(intersect(fig4_d_sets[[1]], fig4_d_sets[[2]]))
fig4_d_summary <- data.frame(
  rosner_plus_permutation = length(fig4_d_sets[[1]]),
  extreme_plus_permutation = length(fig4_d_sets[[2]]),
  shared = fig4_d_shared,
  rosner_only = length(setdiff(fig4_d_sets[[1]], fig4_d_sets[[2]])),
  extreme_only = length(setdiff(fig4_d_sets[[2]], fig4_d_sets[[1]])),
  union = nrow(fig4_d_membership),
  jaccard = fig4_d_shared / nrow(fig4_d_membership))
set.seed(100)
fig4_d_fit <- eulerr::euler(fig4_d_sets, shape = 'circle')
fig4_d_region_counts <- fig4_d_fit$original.values
# Counts only: all three regions refer to the union of the two filtered sets.
# Totals in the set labels make the denominator explicit.
fig4_d_quantity_labels <- as.character(fig4_d_region_counts)
fig4_d_diagram <- plot(fig4_d_fit,
  fills = list(fill = c('#e78ac3', '#8da0cb'), alpha = .6),
  edges = list(col = 'black', lwd = 4/3),
  labels = FALSE,
  legend = list(labels = sprintf(c('Rosner + permutation\n(n = %d)',
                                   'Extreme + permutation\n(n = %d)'), lengths(fig4_d_sets)),
    side = 'top', nrow = 1, ncol = 2, pch = 22,
    col = 'black', alpha = 1, font = 1, fontsize = 7, fontfamily = 'Arial'),
  quantities = list(labels = fig4_d_quantity_labels, fontsize = 7, fontfamily = 'Arial'),
  label_dist = .4)
figure4_d <- grid::grobTree(fig4_d_diagram, vp = grid::viewport(
  width = grid::unit(1, 'npc') - grid::unit(4, 'mm'),
  height = grid::unit(1, 'npc') - grid::unit(6, 'mm')))
fig4_d <- figure4_d
grid::grid.newpage()
grid::grid.draw(figure4_d)

# Panel e: threshold profiles against bulk-screen donor responses.
# Inputs must be full assignment objects, not extract_pairs() output: the latter
# omits clones without both productive chains.

## e: Bulk-screen agreement across metric thresholds ##
# Evaluate the 42 pMHCs in 118 positive bulk responses across eight donors.
# Rosner uses panel-d assignments; permutation and confidence use saved ones metrics.
fig4_e_result <- figure4_panel_e(
  rosner_object=fig4_rones_assignments,
  permutation_object=ones, confidence_object=ones,
  expected_r=expected_r, pmhc_overlap=pmhc_overlap,
  confidence_direction='>',
  donor_clone_map=dplyr::distinct(ones@meta.data,clone_id,BC))
fig4_e <- fig4_e_result$plot
fig4_e_provenance <- data.frame(
  metric=c('Rosner','Permutation','Confidence'),
  input=c('Panel d Rosner assignments','Saved ones.Rds assignments',
          'Saved ones.Rds assignments'),
  comparison=c('within-clone p < cutoff','permutation p < cutoff','confidence > cutoff'),
  secondary_filter='none',
  unit='Distinct donor-pMHC response')
print(fig4_e)

## Reusable outputs ##
fig4_reproduction_notes <- data.frame(
  panel = c("a", "b", "c", "d", "e"),
  detail = c(
    "118 observations; Pearson annotation uses responses with bulk estimated count > 2.",
    "Bulk frequencies grouped by detection in the saved single-cell assignments.",
    "Raw sparse counts use the first GEM; dense transformed layers use clone means.",
    "Overlap between Rosner+Permutation and Extreme+Permutation assignments.",
    "Rosner uses panel-d assignments; permutation and confidence use the saved ones metrics."))
figure4_panels <- list(a = fig4_a, b = fig4_b, c = fig4_c, d = figure4_d, e = fig4_e)
figure4_source_data <- list(
  a = fig4_a_source_data,
  a_pearson_subset = fig4_a_pearson_data,
  b = fig4_b_source_data,
  c = fig4_c_metrics,
  d = fig4_d_membership,
  d_summary = fig4_d_summary,
  e = fig4_e_result$source_data)
figure4_provenance <- list(
  input_md5 = fig4_input_md5,
  package_versions = fig4_package_versions,
  itrap2_description = fig4_itrap2_description,
  assignment_settings = fig4_assignment_settings,
  threshold_curve_inputs = fig4_e_provenance,
  bulk_expected = expected_r,
  evaluated_pmhcs = pmhc_overlap,
  all_bulk_assayed_pmhcs = fig4_bulk_assayed_pmhcs,
  reproduction_notes = fig4_reproduction_notes,
  pearson = c(r = fig4_a_pearson, n = nrow(fig4_a_pearson_data)),
  session_info = fig4_session_info)
message("Figure 4 panels a-e and their source-data tables are available in ",
        "figure4_panels, figure4_source_data and figure4_provenance.")

## CSV source data for supplementary tables ##
fig4_export_c_pairs <- dplyr::bind_rows(fig4_c_assignments, .id = "state")
fig4_export_d_pairs <- dplyr::bind_rows(
  Rosner = fig4_rones_assignments, Extreme = fig4_eones_assignments, .id = "method")
fig4_export_d_regions <- data.frame(
  region = names(fig4_d_region_counts), count = unname(fig4_d_region_counts),
  fraction_of_union = unname(fig4_d_region_counts) / sum(fig4_d_region_counts),
  displayed_label = unname(fig4_d_quantity_labels), stringsAsFactors = FALSE)
fig4_export_e_metrics <- dplyr::bind_rows(fig4_e_result$source_data, .id = "threshold_metric") |>
  dplyr::mutate(x_plot = ifelse(threshold_metric == "Confidence", threshold, -log10(threshold)),
    log_n_responses = ifelse(n_pairs > 0, log(n_pairs), NA_real_))
fig4_export_e_inputs <- dplyr::bind_rows(lapply(c("pMHC_pvalues", "pMHC_confidence"), function(metric) {
  pairs <- ones@meta.data |>
    dplyr::select(dplyr::all_of(c("clone_id", "pMHC_classification", metric))) |>
    dplyr::filter(!is.na(pMHC_classification), pMHC_classification != "Negative") |>
    dplyr::distinct() |>
    tidyr::separate_rows(dplyr::all_of(c("pMHC_classification", metric)), sep = ":")
  value <- suppressWarnings(as.numeric(pairs[[metric]]))
  comparison_value <- value
  if (metric == "pMHC_confidence") comparison_value[is.na(value) | value <= 0] <- -Inf
  else comparison_value[is.na(value)] <- Inf
  data.frame(clone_id = pairs$clone_id, pmhc = pairs$pMHC_classification,
    metric = metric, saved_value = value, comparison_value = comparison_value)
}))
fig4_export_a_build <- ggplot2::ggplot_build(fig4_a)
fig4_export_b_build <- ggplot2::ggplot_build(fig4_b)
fig4_export_b_box <- fig4_export_b_build$data[[1]][,
  c("x", "ymin", "lower", "middle", "upper", "ymax"), drop = FALSE]
fig4_export_b_box$single_cell <- c(FALSE, TRUE)[match(fig4_export_b_box$x, c(1, 2))]
fig4_export_b_box <- as.data.frame(lapply(fig4_export_b_box, function(x)
  if (inherits(x, "mapped_discrete")) as.numeric(x) else x))
fig4_export_tables <- list(
  Figure4a_in_house_scatter = fig4_a_source_data,
  Figure4a_pearson_annotation = data.frame(r = fig4_a_pearson,
    n_responses = nrow(fig4_a_pearson_data), inclusion_rule = "bulk_estimated_cells > 2; eight reference donors"),
  Figure4a_log10_trend = fig4_export_a_build$data[[2]][, c("x", "y"), drop = FALSE],
  Figure4b_in_house_frequencies = fig4_b_source_data,
  Figure4b_log10_box_summary = fig4_export_b_box,
  Figure4c_metrics = fig4_c_metrics,
  Figure4c_assignment_inputs = as.data.frame(fig4_export_c_pairs),
  Figure4d_pair_membership = fig4_d_membership,
  Figure4d_region_counts = fig4_export_d_regions,
  Figure4d_overlap_summary = fig4_d_summary,
  Figure4d_assignment_inputs = as.data.frame(fig4_export_d_pairs),
  Figure4cd_fresh_permutation_values = as.data.frame(fig4_fresh_permutations),
  Figure4cd_assignment_settings = fig4_assignment_settings,
  Figure4cde_bulk_reference = as.data.frame(expected_r),
  Figure4cde_evaluated_pmhcs = data.frame(pmhc = pmhc_overlap),
  Figure4cde_clone_donor_mapping = as.data.frame(dplyr::distinct(ones@meta.data, clone_id, BC)),
  Figure4e_threshold_metrics = as.data.frame(fig4_export_e_metrics),
  Figure4e_saved_metric_inputs = as.data.frame(fig4_export_e_inputs),
  Figure4e_input_definitions = fig4_e_provenance,
  Figure4_inputs = data.frame(input = names(fig4_input_files), path = unname(fig4_input_files),
    md5 = unname(fig4_input_md5)),
  Figure4_package_versions = data.frame(package = names(fig4_package_versions),
    version = unname(fig4_package_versions)),
  Figure4_reproduction_notes = fig4_reproduction_notes)
fig4_export_descriptions <- c(
  "118 donor-pMHC observations; original values, +1 display values and Pearson inclusion flag.",
  "Pearson annotation computed on the 54 flagged observations, before log transformation.",
  "Dashed lm curve from the actual plotted layer; both x and y are log10 display coordinates.",
  "Original bulk-frequency measurements and current saved single-cell detection status; frequency units retained from the combined input.",
  "Actual boxplot summary after log10 transformation; x=1 is undetected and x=2 is detected. Individual observations are in the preceding table.",
  "Plotted processing-stage metrics and their TP/FP/FN counts.",
  "Full assignment inputs for each processing state used to calculate donor-response metrics.",
  "One row per productive paired-junction-DNA/peptide key in either permutation-filtered set; two logical membership columns.",
  "Three observed regions for the two filtered sets; fractions use their combined union; displayed labels contain counts only.",
  "Filtered method totals, shared and method-specific counts, union size and Jaccard overlap.",
  "Rosner and Extreme clone-pMHC assignments with within-clone and fresh permutation p-values.",
  "Fixed-seed fresh permutation values shared across c/d methods for each clone-pMHC pair.",
  "Actual c/d assignment and permutation settings, including the layer-specific aggregation.",
  "118 positive donor-pMHC responses in the bulk-screen reference; value is the bulk estimated cell number.",
  "42 pMHCs defining the QC/threshold evaluation universe; this is not every bulk-assayed pMHC.",
  "Clone-to-donor mapping used to collapse assignments to donor-pMHC responses.",
  "All 47 threshold rows with counts, precision, sensitivity, display x and natural log of retained donor responses.",
  "Saved permutation/confidence inputs before threshold filtering; comparison values retain the explicit missing/nonpositive handling. Rosner uses panel d assignment inputs.",
  "Input source and strict inequality for each threshold profile.",
  "Input-file identities and MD5 checksums for this run.",
  "Package versions used by the reproduction script.",
  "Panel-specific input and calculation notes.")
names(fig4_export_descriptions) <- names(fig4_export_tables)
fig4_export_panels <- setNames(c("a", "a", "a", "b", "b", "c", "c", "d", "d", "d", "d",
  "c,d", "c,d", "c,d,e", "c,d,e", "c,d,e", "e", "e", "e", "all", "all", "all"),
  names(fig4_export_tables))
stopifnot(nrow(fig4_export_tables$Figure4a_in_house_scatter) == 118L,
  nrow(fig4_export_tables$Figure4b_in_house_frequencies) == 118L,
  nrow(fig4_export_tables$Figure4e_threshold_metrics) == 47L,
  sum(fig4_export_d_regions$count) == nrow(fig4_d_membership),
  identical(unname(tools::md5sum(fig4_input_files)), unname(fig4_input_md5)))
source(file.path(project_root, "export_figure_source_data.R"))

figure4_csv_index <- write_figure_source_tables(figure = 4L,
  tables = fig4_export_tables, descriptions = fig4_export_descriptions,
  panels = fig4_export_panels, project_root = project_root,
  notes = c("All panels a-e are computational. There is no schematic panel in Figure 4.",
    "Panel d shows the two permutation-filtered sets, with count labels and set totals.",
    "TCR-peptide keys in panel d use productive paired junction DNA plus peptide; donor, HLA and V genes are not part of this key.",
    "The bulk evaluation counts donor-pMHC responses, not experimentally validated individual TCR-pMHC pairs."))


# Optional four-set diagram: figure4_d_old <- plot_figure4_d_old(); print(figure4_d_old)
