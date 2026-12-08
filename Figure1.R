# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 1: raw pMHC signals and assignment before denoising.
# Run from the repository directory in RStudio:
#   source("Figure1.R")
# The script prints each computational panel in RStudio. 
# For a batch run, open an explicit graphics device before sourcing this script.
# Figure1d_reference.rds supplies the representative GEMs and 50 pMHC features
# used in panel d. One retained representative is plotted per clone.
# ITRAP2_FIGURE1_TENX optionally selects another saved tenx input.
# Verified environment: R 4.3.1; ITRAP2 0.1.0; Seurat 4.4.0;
# SeuratObject 5.0.1; ComplexHeatmap 2.18.0; ggplot2 3.5.1.

## Setup ##
if (!interactive() && grDevices::dev.cur() == 1L) {
  stop("Source Figure1.R in RStudio, or open a graphics device before sourcing ",
       "it in a batch run. No default Rplots.pdf will be overwritten.")
}
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".") # Repository directory.
required_packages <- c("Seurat", "ITRAP2", "tidyverse", "ggplot2", "ComplexHeatmap",
                       "circlize", "cowplot", "patchwork", "ggsignif")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required packages first: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(tidyverse)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
  library(patchwork)
})
source(file.path(project_root, "Figure1_helper.R"), local = TRUE)

set.seed(100)
ones_file <- file.path(project_root, "input_data/saved_objects", "ones.Rds")
tenx_file <- Sys.getenv("ITRAP2_FIGURE1_TENX", unset = file.path(
  project_root, "input_data/saved_objects", "10x_Dataset_NOGEX_.Rds"))
if (!all(file.exists(c(ones_file, tenx_file)))) {
  stop("Input files not found. Run from the repository directory ",
       "or set project_root above.")
}
ones <- readRDS(ones_file)
tenx <- readRDS(tenx_file)

check_figure1_input(ones, "In-house")
check_figure1_input(tenx, "10x")

## a: Experimental workflow schematic ##
# Experimental schematic prepared in BioRender; no data calculation.
message("Panel a: use the existing BioRender experimental schematic.")

## b: Raw pMHC signals in selected in-house clones ##
# BC390, clonotypes with more than five cells, ordered by stored clone size.
fig1_b_cells <- rownames(ones@meta.data)[which(ones$BC == "BC390")]
fig1_b_object <- subset(ones, cells = fig1_b_cells)
fig1_clone_table <- fig1_b_object@meta.data |>
  dplyr::select(clone_id, clone_size, pMHC_classification) |>
  dplyr::filter(clone_size > 5) |>
  dplyr::arrange(dplyr::desc(clone_size)) |>
  dplyr::distinct()
fig1_clones <- unique(fig1_clone_table$clone_id)
stopifnot(length(fig1_clones) > 0L)

fig1_annotation <- ones@misc$pmhc
fig1_pmhc_order <- sort(fig1_annotation$pmhc)
fig1_barcode_order <- fig1_annotation$Barcode[
  match(fig1_pmhc_order, fig1_annotation$pmhc)]
stopifnot(!anyNA(fig1_barcode_order), !anyDuplicated(fig1_annotation$pmhc))

# Use the entropy scores stored in the input object.
stopifnot(is.data.frame(ones@misc$noise_score),
          "entropy" %in% names(ones@misc$noise_score),
          all(fig1_barcode_order %in% rownames(ones@misc$noise_score)))
fig1_b_entropy <- ComplexHeatmap::rowAnnotation(
  entropy = ComplexHeatmap::anno_barplot(
    ones@misc$noise_score[fig1_barcode_order, "entropy"],
    width = grid::unit(1, "cm"), gp = grid::gpar(fill = "blue"),
    axis_param = list(direction = "reverse")))
fig1_b_heatmap <- ITRAP2::pmhc_heatmap(
  object = fig1_b_object, slot = "counts", hm_breaks = c(0, 5, 10),
  hm_palette = c("blue", "white", "red"), rowm.fonts = 4,
  pmhc_order = fig1_pmhc_order, highlight_pmhc.tcr = FALSE,
  show_legend_ann = FALSE, clones_order = fig1_clones, clones = fig1_clones,
  column_split_var = NULL, show_row_names = TRUE, clean_mat = FALSE)
fig1_b <- fig1_b_entropy + fig1_b_heatmap
ComplexHeatmap::draw(fig1_b)

## c: pMHC entropy by HLA allele ##
# Entropy by HLA: use the values already saved in the two input objects.

fig1c_tenx_data <- hla_entropy_data(tenx, "10x dataset")
fig1c_ones_data <- hla_entropy_data(ones, "in-house dataset")

fig1c <- patchwork::wrap_plots(
  hla_entropy_plot(fig1c_ones_data, jitter_seed = 100),
  hla_entropy_plot(fig1c_tenx_data, jitter_seed = 101),
  ncol = 1
)
print(fig1c)

## d: Representative-cell entropy by clone size ##
# Calculate raw-count entropy for the representative GEMs listed in the reference.
# Each value describes one cell across 50 pMHC features, not a clone mean.
# Retain the earliest listed representative for each nonmissing clone ID and
# attach the clone size stored in tenx.
# expected_entropy is checked only as a reference, not used as the plotted data.

figure1d_reference <- readRDS(file.path(
  project_root, "Figure1d_reference.rds"
))
fig1d_clone_ids <- as.character(figure1d_reference$clone_ids)
fig1d_feature_ids <- as.character(figure1d_reference$feature_ids)
fig1d_expected <- figure1d_reference$expected_entropy

stopifnot(length(fig1d_clone_ids) == 10618L,
          length(fig1d_feature_ids) == 50L,
          !anyNA(fig1d_clone_ids), !anyNA(fig1d_feature_ids),
          !anyDuplicated(fig1d_clone_ids), !anyDuplicated(fig1d_feature_ids),
          is.numeric(fig1d_expected),
          length(fig1d_expected) == length(fig1d_clone_ids))
if (!is.null(names(fig1d_expected))) {
  stopifnot(!anyDuplicated(names(fig1d_expected)),
            setequal(names(fig1d_expected), fig1d_clone_ids))
  fig1d_expected <- fig1d_expected[fig1d_clone_ids]
}
stopifnot(all(is.finite(fig1d_expected)))

fig1d_raw <- SeuratObject::GetAssayData(tenx, assay = "pMHC", layer = "counts")
stopifnot(identical(colnames(fig1d_raw), rownames(tenx@meta.data)),
          setequal(rownames(fig1d_raw), fig1d_feature_ids))
fig1d_uses_corrected_clones <- all(c("clone_id_old", "clone_size_old") %in%
                                    names(tenx@meta.data))
fig1d_reference_cell_ids <- if (fig1d_uses_corrected_clones) {
  as.character(tenx$clone_id_old)
} else {
  as.character(tenx$clone_id)
}
fig1d_first_cell <- match(fig1d_clone_ids, fig1d_reference_cell_ids)
stopifnot(!anyNA(fig1d_first_cell))

# Extract the selected sparse columns once; only this small matrix is densified.
fig1d_counts <- as.matrix(fig1d_raw[
  fig1d_feature_ids, fig1d_first_cell, drop = FALSE
])
colnames(fig1d_counts) <- fig1d_clone_ids
stopifnot(identical(dim(fig1d_counts), c(50L, 10618L)))

# Quantiles are calculated from all nonzero raw-cell values for each pMHC.
# Use type-7 quantiles and replace the first boundary with zero.
fig1d_quantiles <- vapply(fig1d_feature_ids, function(feature) {
  x <- as.numeric(fig1d_raw[feature, ])
  boundaries <- stats::quantile(
    x[x != 0], probs = c(0.2, 0.4, 0.6, 0.8),
    type = 7, na.rm = TRUE, names = FALSE
  )
  boundaries[1] <- 0
  boundaries
}, numeric(4))
stopifnot(all(is.finite(fig1d_quantiles)))

fig1d_bins <- fig1d_counts
for (feature in fig1d_feature_ids) {
  fig1d_bins[feature, ] <- findInterval(
    fig1d_counts[feature, ], fig1d_quantiles[, feature],
    rightmost.closed = TRUE
  )
}
entropies_cl <- apply(fig1d_bins, 2, function(column) {
  p <- table(column) / length(column)
  -sum(p * log2(p))
})

fig1d_max_abs_error <- max(abs(unname(entropies_cl) - unname(fig1d_expected)))
if (!is.finite(fig1d_max_abs_error) || fig1d_max_abs_error > 1e-12) {
  stop("Panel d does not reproduce the reference entropy vector; maximum ",
       "absolute difference = ", format(fig1d_max_abs_error, digits = 16))
}
message("Figure 1d: recomputed ", length(entropies_cl),
        " clone entropies; maximum reference difference = ",
        format(fig1d_max_abs_error, digits = 3))

fig1d_reference_cell_sizes <- if (fig1d_uses_corrected_clones) {
  tenx$clone_size_old
} else {
  tenx$clone_size
}
stopifnot(isTRUE(all.equal(
  as.numeric(fig1d_reference_cell_sizes[fig1d_first_cell]),
  as.numeric(figure1d_reference$expected_clone_size[fig1d_clone_ids]))))
fig1d_reference_mapping <- data.frame(
  original_clone_id = fig1d_clone_ids,
  representative_GEM = colnames(fig1d_raw)[fig1d_first_cell],
  original_GEM_row = fig1d_first_cell,
  original_clone_size = as.numeric(fig1d_reference_cell_sizes[fig1d_first_cell]),
  clone_id = as.character(tenx$clone_id[fig1d_first_cell]),
  clone_size = as.numeric(tenx$clone_size[fig1d_first_cell]),
  clone_entropy = unname(entropies_cl), stringsAsFactors = FALSE)
stopifnot(identical(is.na(fig1d_reference_mapping$clone_id),
                    is.na(fig1d_reference_mapping$clone_size)))
fig1d_data <- fig1d_reference_mapping[
  !is.na(fig1d_reference_mapping$clone_id), , drop = FALSE]
fig1d_data <- fig1d_data[order(fig1d_data$original_GEM_row), , drop = FALSE]
fig1d_n_assigned_representatives <- nrow(fig1d_data)
fig1d_data <- fig1d_data[!duplicated(fig1d_data$clone_id), , drop = FALSE]
stopifnot(nrow(fig1d_data) > 0L, !anyDuplicated(fig1d_data$clone_id))
fig1d_reference_mapping$retained_in_panel <-
  fig1d_reference_mapping$representative_GEM %in% fig1d_data$representative_GEM
fig1d_retention <- c(
  original_representatives = nrow(fig1d_reference_mapping),
  now_unassigned = nrow(fig1d_reference_mapping) - fig1d_n_assigned_representatives,
  duplicate_corrected_representatives = fig1d_n_assigned_representatives - nrow(fig1d_data),
  displayed_distinct_clones = nrow(fig1d_data))
message("Figure 1d representative retention: ", paste(
  names(fig1d_retention), fig1d_retention, sep = "=", collapse = "; "))

# Group clone sizes using the specified bin boundaries.
fig1d_data$clone_size_bin <- dplyr::case_when(
  fig1d_data$clone_size >= 0 & fig1d_data$clone_size <= 1 ~ "1",
  fig1d_data$clone_size > 1 & fig1d_data$clone_size <= 10 ~ "2-10",
  fig1d_data$clone_size > 10 & fig1d_data$clone_size <= 30 ~ "10-30",
  fig1d_data$clone_size > 30 & fig1d_data$clone_size <= 50 ~ "30-50",
  fig1d_data$clone_size > 50 ~ ">50"
)
fig1d_data$clone_size_bin <- factor(
  fig1d_data$clone_size_bin,
  levels = c("1", "2-10", "10-30", "30-50", ">50")
)
fig1d_data$clone_entropy <- ifelse(
  fig1d_data$clone_entropy < 0, 0.01, fig1d_data$clone_entropy
)
if (any(fig1d_data$clone_entropy > 2.2)) {
  warning("Panel d retains the original ylim(0, 2.2): observations above ",
          "2.2 are excluded before the boxplots and Wilcoxon tests.")
}

fig1d <- ggplot2::ggplot(
  fig1d_data, ggplot2::aes(x = clone_size_bin, y = clone_entropy)
) +
  ggplot2::geom_boxplot() +
  ggplot2::geom_jitter(
    alpha = 0.1, position = ggplot2::position_jitter(seed = 100)
  ) +
  ggsignif::geom_signif(
    comparisons = list(c("1", "2-10"), c("2-10", "10-30"),
                       c("10-30", "30-50"), c("30-50", ">50")),
    test = "wilcox.test", map_signif_level = TRUE
  ) +
  ggplot2::labs(x = "Clone Size Bin", y = "Representative-GEM entropy") +
  ggplot2::theme_classic() +
  ggplot2::theme(axis.title = ggplot2::element_text(size = 13),
                 axis.text = ggplot2::element_text(size = 13)) +
  ggplot2::ylim(0, 2.2)
print(fig1d)

## e: Raw pMHC distribution in one clone ##
fig1_example_clone <- "3487_2473"
fig1_example_n <- sum(ones$clone_id == fig1_example_clone, na.rm = TRUE)
stopifnot(fig1_example_n == 38L)
set.seed(100) # Reproducible display jitter; does not change counts.
# npos counts cells with raw UMI > 2.
# Rows are retained when their summed raw UMI count across this clone is > 10.
fig1_e_body <- ITRAP2::pmhc_dist_per_clone(
  object = ones, clone = fig1_example_clone, slot = "counts",
  aggr_threshold = 10, z_score_c = 1.2, exclude_top_pmhc = TRUE,
  fraction_c = 0.5, dot_fontsize = 9, hm_fontsize = 9,
  return_pmhcs = FALSE, rel_height1 = 0.05)
# Add the clone title to the returned distribution plot.
fig1_e_title <- cowplot::ggdraw() + cowplot::draw_label(
  sprintf("clonotype = %s; #gems=%d, raw UMI counts",
          fig1_example_clone, fig1_example_n), fontface = "bold")
fig1_e <- cowplot::plot_grid(fig1_e_title, fig1_e_body, ncol = 1,
                            rel_heights = c(0.05, 0.95))
print(fig1_e)

## f: TCR-pMHC assignments from raw counts ##
# Fixed pMHC row order for the raw-assignment heatmap.
fig1_f_rows <- c(
  "A0101_VTEHDTLLY", "A0101_FTDALGIDEY", "A0101_CTELKLSDY",
  "A0101_YSEHPTFTSQY", "A0101_SALPTNADLY", "A0101_TSDACMMTMY",
  "A0101_ATSRTLSYY", "A0101_CTDDNALAYY", "A0101_PTDNYITTY",
  "A0101_TIEVNSFSGY", "A0101_TTDPSFLGRYM", "A0101_VDDPCPIHFY",
  "A0301_RLRAEAQVK", "A0301_KLGGALQAK", "A0301_RVRAYTYSK",
  "B0702_TPRVTGGGAM", "B0702_TPSVSSSISSL", "B0702_PAWSRRTLL",
  "B0801_ELKRKMMYM", "B0801_ELRRKMMYM", "B0801_FLRGRAYGL",
  "B0801_ELKRKMIYM", "C0702_FRCPRRFCF", "C0702_CRVLCCYVL")
stopifnot(all(fig1_f_rows %in% fig1_annotation$pmhc))

# Calculate raw-count Rosner assignments for the heatmap frames.
# ClonePseudobulk is called unchanged. With the supplied dgCMatrix raw assay,
# its current implementation uses each clone's first cell (not the median).
fig1_f_bulk <- ITRAP2::ClonePseudobulk(
  object = subset(fig1_b_object,
                  cells = rownames(fig1_b_object@meta.data)[
                    which(fig1_b_object$clone_id %in% fig1_clones)]),
  assay = "pMHC", slot = "counts", clone_col = "clone_id",
  filter_by_zscore = FALSE)
# Supply the formatting function required by this installed Rosner version.
fig1_rosner_test <- ITRAP2::rosnerTest2
environment(fig1_rosner_test) <- list2env(
  list(space = function(n) strrep(" ", n)),
  parent = environment(fig1_rosner_test))
fig1_f_pvalues <- lapply(fig1_clones, function(cl) {
  fig1_raw_rosner(fig1_f_bulk[, cl])
})
names(fig1_f_pvalues) <- fig1_clones
fig1_bc_to_pmhc <- setNames(fig1_annotation$pmhc, fig1_annotation$Barcode)
fig1_f_labels <- vapply(fig1_f_pvalues, function(p) {
  if (!length(p)) return("Negative")
  paste(unname(fig1_bc_to_pmhc[names(p)]), collapse = ":")
}, character(1))
fig1_f_object <- fig1_b_object
fig1_f_object$pMHC_classification <- unname(
  fig1_f_labels[as.character(fig1_f_object$clone_id)])
fig1_f_object$pmhc <- gsub(":", "\n", fig1_f_object$pMHC_classification)
fig1_f_pmhc_levels <- unique(stats::na.omit(fig1_f_object$pmhc))
# Use a fixed categorical palette for pMHC labels.
fig1_f_pmhc_palette <- setNames(
  grDevices::hcl.colors(length(fig1_f_pmhc_levels), palette = "Dark 3"),
  fig1_f_pmhc_levels)

fig1_f()

## Export panel values and annotations ##
# Export panel values and annotations. CSV row/column indices are one-based;
# heatmap rows are counted from top to bottom.
fig1_source_tables <- list()
fig1_source_descriptions <- character()
fig1_source_panels <- character()

# b: plotted heatmap values in row and GEM display order.
fig1_b_source_matrix <- fig1_b_heatmap@matrix
fig1_b_source_barcodes <- fig1_annotation$Barcode[
  match(rownames(fig1_b_source_matrix), fig1_annotation$pmhc)]
stopifnot(identical(rownames(fig1_b_source_matrix), fig1_pmhc_order))
fig1_b_source_gems <- data.frame(
  column_order = seq_len(ncol(fig1_b_source_matrix)),
  GEM = colnames(fig1_b_source_matrix),
  fig1_b_object@meta.data[colnames(fig1_b_source_matrix),
                         c("BC", "clone_id", "clone_size"), drop = FALSE],
  row.names = NULL, check.names = FALSE)
fig1_b_source_rows <- data.frame(
  row_order = seq_len(nrow(fig1_b_source_matrix)),
  Barcode = fig1_b_source_barcodes,
  pmhc = rownames(fig1_b_source_matrix),
  HLA = fig1_annotation$HLA[match(fig1_b_source_barcodes, fig1_annotation$Barcode)],
  saved_entropy = ones@misc$noise_score[fig1_b_source_barcodes, "entropy"],
  stringsAsFactors = FALSE)
fig1_add_source("Figure1b_in_house_heatmap_values", "b",
  "Raw UMI values in the plotted BC390 heatmap; all zeros retained.",
  fig1_matrix_long(fig1_b_source_matrix, fig1_b_source_barcodes))
fig1_add_source("Figure1b_heatmap_GEM_order", "b",
  "Exact heatmap column order and stored clonotype/size annotations.",
  fig1_b_source_gems)
fig1_add_source("Figure1b_heatmap_rows_and_entropy", "b",
  "Heatmap row order, pMHC/HLA identifiers and saved entropy bar annotations.",
  fig1_b_source_rows)

# c: unjittered biological observations and the boxplot statistics calculated
# by ggplot2. The plotted point jitter uses the seeds in the settings table.
fig1_add_source("Figure1c_HLA_entropy_points", "c",
  "Every finite saved pMHC entropy observation used by the two HLA plots.",
  rbind(fig1c_ones_data, fig1c_tenx_data))
fig1_add_source("Figure1c_HLA_entropy_boxplots", "c",
  "Exact ggplot2 hinges, medians and whiskers; source points also retain outliers.",
  rbind(fig1_c_box_table(fig1c_ones_data, 100),
        fig1_c_box_table(fig1c_tenx_data, 101)))

# d: preserve the full frozen reference population, including excluded rows.
# Frequencies of the five discretized bins reconstruct the plotted entropy
# for each representative GEM.
fig1_d_source_mapping <- fig1d_reference_mapping
fig1_d_source_mapping$reference_order <- seq_len(nrow(fig1_d_source_mapping))
fig1_d_source_mapping$reference_entropy <- as.numeric(fig1d_expected)
for (bin in 0:4) {
  fig1_d_source_mapping[[paste0("entropy_bin_", bin, "_features")]] <-
    as.integer(colSums(fig1d_bins == bin))
}
fig1_d_source_mapping$exclusion_reason <- ifelse(
  fig1_d_source_mapping$retained_in_panel, "retained",
  ifelse(is.na(fig1_d_source_mapping$clone_id), "now_unassigned",
         "duplicate_corrected_clone_later_representative"))
stopifnot(all(rowSums(fig1_d_source_mapping[
  paste0("entropy_bin_", 0:4, "_features")]) == length(fig1d_feature_ids)))
fig1_add_source("Figure1d_reference_GEM_mapping_and_entropy_bins", "d",
  "All frozen representatives, old/current clones and sizes, retention and bin counts used for entropy.",
  fig1_d_source_mapping)
fig1_d_source_points <- fig1d_data
fig1_d_source_points$clone_size_bin <- as.character(fig1_d_source_points$clone_size_bin)
fig1_d_source_points$within_plot_y_limits <- with(
  fig1_d_source_points, is.finite(clone_entropy) & clone_entropy >= 0 & clone_entropy <= 2.2)
fig1_add_source("Figure1d_clone_size_entropy_points", "d",
  "Unjittered final representative-GEM entropy observations and current clone-size bins.",
  fig1_d_source_points)
fig1_d_source_quantiles <- data.frame(
  Barcode = rep(fig1d_feature_ids, each = 4),
  boundary_order = rep(seq_len(4), times = length(fig1d_feature_ids)),
  quantile_probability = rep(c(0.2, 0.4, 0.6, 0.8), times = length(fig1d_feature_ids)),
  boundary_used = as.numeric(fig1d_quantiles),
  replaced_with_zero = rep(c(TRUE, FALSE, FALSE, FALSE), times = length(fig1d_feature_ids)),
  stringsAsFactors = FALSE)
fig1_add_source("Figure1d_entropy_quantile_boundaries", "d",
  "Type-7 nonzero-UMI boundaries across all 10x GEMs; first boundary replaced by zero before findInterval.",
  fig1_d_source_quantiles)
fig1_d_build <- ggplot2::ggplot_build(fig1d)
fig1_d_boxes <- fig1_d_build$data[[1]]
fig1_add_source("Figure1d_entropy_boxplots", "d",
  "Exact plotted ggplot2 boxplot statistics after applying the y-axis limits.",
  data.frame(
    clone_size_bin = levels(fig1d_data$clone_size_bin)[as.integer(fig1_d_boxes$x)],
    n = vapply(levels(fig1d_data$clone_size_bin)[as.integer(fig1_d_boxes$x)],
      function(g) sum(fig1_d_source_points$clone_size_bin == g &
                       fig1_d_source_points$within_plot_y_limits), integer(1)),
    lower_whisker = fig1_d_boxes$ymin, lower_hinge = fig1_d_boxes$lower,
    median = fig1_d_boxes$middle, upper_hinge = fig1_d_boxes$upper,
    upper_whisker = fig1_d_boxes$ymax, stringsAsFactors = FALSE))
fig1_d_significance <- unique(fig1_d_build$data[[3]][, c("group", "annotation")])
fig1_d_comparisons <- list(c("1", "2-10"), c("2-10", "10-30"),
                          c("10-30", "30-50"), c("30-50", ">50"))
fig1_d_tests <- lapply(seq_along(fig1_d_comparisons), function(i) {
  pair <- fig1_d_comparisons[[i]]
  x <- fig1_d_source_points$clone_entropy[
    fig1_d_source_points$clone_size_bin == pair[1] & fig1_d_source_points$within_plot_y_limits]
  y <- fig1_d_source_points$clone_entropy[
    fig1_d_source_points$clone_size_bin == pair[2] & fig1_d_source_points$within_plot_y_limits]
  test <- suppressWarnings(stats::wilcox.test(x, y))
  label <- fig1_d_significance$annotation[
    match(paste(c(pair, i), collapse = "-"), fig1_d_significance$group)]
  stopifnot(length(label) == 1L, !is.na(label))
  data.frame(group_1 = pair[1], group_2 = pair[2], n_1 = length(x), n_2 = length(y),
    statistic_W = unname(test$statistic), p_value = test$p.value,
    displayed_annotation = as.character(label), method = test$method,
    alternative = test$alternative, p_adjustment = "none", stringsAsFactors = FALSE)
})
fig1_add_source("Figure1d_Wilcoxon_annotations", "d",
  "Two-sided default wilcox.test comparisons used by ggsignif, with exact p-values and displayed labels.",
  do.call(rbind, fig1_d_tests))

# e: one table supplies both the raw-count strip plot and its small heatmap.
# The displayed npos counts values >2. Concordance retains the helper's
# sequential removal of dominant pMHCs and its explicit 1.2 / 0.5 thresholds.
fig1_e_source_object <- subset(ones, cells = rownames(ones@meta.data)[
  which(ones$clone_id == fig1_example_clone)])
fig1_e_source_raw <- as.matrix(SeuratObject::GetAssayData(
  fig1_e_source_object, assay = "pMHC", layer = "counts"))
fig1_e_source_totals <- rowSums(fig1_e_source_raw)
fig1_e_source_barcodes <- names(fig1_e_source_totals)[fig1_e_source_totals > 10]
fig1_e_source_matrix <- fig1_e_source_raw[fig1_e_source_barcodes, , drop = FALSE]
rownames(fig1_e_source_matrix) <- unname(fig1_bc_to_pmhc[fig1_e_source_barcodes])
fig1_e_source_concordance <- ITRAP2::calculate_pmhc_concordance(
  clone_obj = fig1_e_source_object, slot = "counts", exclude_top_pmhc = TRUE,
  z_score_c = 1.2, fraction_c = 0.5,
  preserve_pmhc = names(fig1_bc_to_pmhc)[fig1_bc_to_pmhc %in% rownames(fig1_e_source_matrix)])
fig1_add_source("Figure1e_example_clone_raw_values", "e",
  "Exact raw UMI values for the 38-GEM example: common input for the heatmap and unjittered strip points.",
  fig1_matrix_long(fig1_e_source_matrix, fig1_e_source_barcodes))
fig1_add_source("Figure1e_feature_annotations", "e",
  "Top-to-bottom feature order, summed UMI, displayed npos (>2) and plotted concordance.",
  data.frame(row_order = seq_along(fig1_e_source_barcodes),
    Barcode = fig1_e_source_barcodes, pmhc = rownames(fig1_e_source_matrix),
    raw_UMI_sum = as.numeric(fig1_e_source_totals[fig1_e_source_barcodes]),
    npos_raw_UMI_gt_2 = as.integer(rowSums(fig1_e_source_matrix > 2)),
    concordance = as.numeric(fig1_e_source_concordance[fig1_e_source_barcodes]),
    clone_id = fig1_example_clone, n_GEMs = fig1_example_n,
    stringsAsFactors = FALSE))
fig1_add_source("Figure1e_example_clone_GEM_order", "e",
  "Exact GEM order of the small heatmap; all GEMs belong to the named example clonotype.",
  data.frame(column_order = seq_len(ncol(fig1_e_source_matrix)),
    GEM = colnames(fig1_e_source_matrix), clone_id = fig1_example_clone,
    stringsAsFactors = FALSE))

# f: this uses the same GEMs as b. The custom pMHC annotation is constant
# within every clone, so the helper's additional sort cannot change GEM order.
fig1_f_source_annotation <- fig1_f_object@meta.data |>
  dplyr::select(clone_id, pMHC_classification, pmhc) |>
  dplyr::filter(clone_id %in% fig1_clones) |>
  dplyr::arrange(clone_id, pmhc) |>
  dplyr::mutate(clone_order_factor = factor(clone_id, levels = fig1_clones)) |>
  dplyr::arrange(clone_order_factor)
stopifnot(identical(rownames(fig1_f_source_annotation), colnames(fig1_b_source_matrix)),
          all(fig1_f_rows %in% rownames(fig1_b_source_matrix)))
fig1_f_source_matrix <- fig1_b_source_matrix[fig1_f_rows, , drop = FALSE]
fig1_f_source_barcodes <- fig1_annotation$Barcode[match(fig1_f_rows, fig1_annotation$pmhc)]
fig1_add_source("Figure1f_raw_assignment_heatmap_values", "f",
  "Raw UMI values in the fixed 24-row assignment heatmap, including all zeros.",
  fig1_matrix_long(fig1_f_source_matrix, fig1_f_source_barcodes))
fig1_f_source_gems <- fig1_b_source_gems
fig1_f_source_gems$assigned_pmhcs <- fig1_f_source_annotation$pMHC_classification
fig1_f_source_gems$annotation_display_text <- fig1_f_source_annotation$pmhc
fig1_add_source("Figure1f_heatmap_GEM_annotations", "f",
  "Heatmap GEM order, clones and raw-count assignment annotations shown above the matrix.",
  fig1_f_source_gems)
fig1_f_source_assignments <- lapply(fig1_clones, function(cl) {
  p <- fig1_f_pvalues[[cl]]
  if (!length(p)) return(NULL)
  pmhc <- unname(fig1_bc_to_pmhc[names(p)])
  columns <- which(as.character(fig1_f_source_gems$clone_id) == cl)
  data.frame(clone_id = cl, Barcode = names(p), pmhc = pmhc,
    raw_first_GEM_score = as.numeric(fig1_f_bulk[names(p), cl]),
    adjusted_Rosner_p_value = as.numeric(p),
    displayed_frame = pmhc %in% fig1_f_rows,
    row_order = match(pmhc, fig1_f_rows),
    first_column = min(columns), last_column = max(columns),
    frame_color = "green", stringsAsFactors = FALSE)
})
fig1_add_source("Figure1f_assignments_and_highlight_frames", "f",
  "Selected adjusted Rosner p-values (<0.01), score and frame positions; out-of-display assignments flagged.",
  do.call(rbind, fig1_f_source_assignments))
fig1_f_source_scores <- as.matrix(fig1_f_bulk[, fig1_clones, drop = FALSE])
fig1_f_source_representatives <- rownames(fig1_b_object@meta.data)[
  match(fig1_clones, as.character(fig1_b_object$clone_id))]
stopifnot(isTRUE(all.equal(unname(fig1_f_source_scores), unname(as.matrix(
  SeuratObject::GetAssayData(fig1_b_object, assay = "pMHC", layer = "counts")[
    rownames(fig1_f_source_scores), fig1_f_source_representatives, drop = FALSE])))))
fig1_f_source_score_table <- data.frame(
  clone_id = rep(colnames(fig1_f_source_scores), each = nrow(fig1_f_source_scores)),
  representative_GEM = rep(fig1_f_source_representatives, each = nrow(fig1_f_source_scores)),
  Barcode = rep(rownames(fig1_f_source_scores), times = ncol(fig1_f_source_scores)),
  raw_first_GEM_score = as.numeric(fig1_f_source_scores), stringsAsFactors = FALSE)
fig1_add_source("Figure1f_Rosner_score_inputs", "f",
  "All raw first-GEM scores supplied to Rosner preprocessing, including features not displayed in f.",
  fig1_f_source_score_table)

fig1_source_input_paths <- c(ones_file, tenx_file, file.path(
  project_root, "Figure1d_reference.rds"))
fig1_add_source("Figure1b_c_d_e_f_input_provenance", "b,c,d,e,f",
  "Input files used by this execution, with checksums; the manifest checks d but does not supply plotted entropy.",
  data.frame(input = c("in_house_Seurat", "tenx_Seurat", "Figure1d_reference"),
    path = normalizePath(fig1_source_input_paths, mustWork = TRUE),
    md5 = unname(tools::md5sum(fig1_source_input_paths)), stringsAsFactors = FALSE))
fig1_add_source("Figure1b_c_d_e_f_settings", "b,c,d,e,f",
  "Explicit numerical/display settings and reference-retention counts for these source tables.",
  data.frame(
    panel = c("b,f", "b,f", "b,f", "c", "c", "d", "d", "d", "d", "d",
              "e", "e", "e", "e", "e", "f", "f", "f", "f", "f", "f", "f", "f",
              rep("d", length(fig1d_retention))),
    parameter = c("donor", "clone_size_filter", "heatmap_color_breaks", "in_house_jitter_seed",
      "tenx_jitter_seed", "entropy_features", "entropy_log_base", "findInterval_rightmost_closed",
      "plot_y_limits", "jitter_seed", "example_clone", "raw_sum_filter", "npos_filter",
      "concordance_z_score_c", "concordance_fraction_c", "pval_dist", "rosner_alpha",
      "k", "params", "remove_for_params", "p_value_round_digits", "p_adjust_method",
      "adjusted_p_filter", names(fig1d_retention)),
    value = c("BC390", ">5", "0;5;10", "100", "101", "50", "2", "TRUE", "0;2.2", "100",
      fig1_example_clone, ">10", ">2", "1.2", "0.5", "t", "0.001", "10", "remove_topx", "2",
      "3", "BH", "<0.01", as.character(fig1d_retention)), stringsAsFactors = FALSE))

source(file.path(project_root, "export_figure_source_data.R"))
figure1_source_exports <- write_figure_source_tables(
  figure = 1L, tables = fig1_source_tables,
  descriptions = fig1_source_descriptions, panels = fig1_source_panels,
  project_root = project_root,
  notes = c(
    "Panel a is the external BioRender schematic and has no computational source table.",
    "Panels b/c use the entropy values stored in the input objects.",
    "Panel d entropy describes the frozen first representative GEM, not all cells of a clone. Saved clone sizes are used; unassigned and duplicate representatives are excluded.",
    "Panel d boxplots/tests apply y limits 0 to 2.2, use two-sided default Wilcoxon tests, and do not adjust the four comparisons.",
    "Panel e is computational, not a schematic. Its raw values are shared by the heatmap and strip plot; displayed jitter is not a measurement.",
    "Panel f uses the first GEM per clone as the sparse Rosner input and retains score/p-value pairing. Exported p-values are selected BH-adjusted values, not the full set of candidate tests.",
    "All heatmap zeros are included. Matrix row_order is top-to-bottom and column_order is left-to-right; unjittered source observations are exported."
  ))
