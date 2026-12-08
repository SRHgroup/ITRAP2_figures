# Helper functions for Figure1.R.
# Loaded by Figure1.R into the same environment as its panel data.

## Input checks ##
check_figure1_input <- function(object, dataset) {
  if (!inherits(object, "Seurat") || !"pMHC" %in% names(object@assays)) {
    stop(dataset, " must be a Seurat object with a pMHC assay.")
  }
  stopifnot(all(c("clone_id", "clone_size") %in% names(object@meta.data)),
            all(c("Barcode", "pmhc", "HLA") %in% names(object@misc$pmhc)),
            "entropy" %in% names(object@misc$noise_score))
  counts <- SeuratObject::GetAssayData(object, assay = "pMHC", layer = "counts")
  stopifnot(identical(colnames(counts), rownames(object@meta.data)),
            !anyDuplicated(object@misc$pmhc$Barcode),
            all(rownames(counts) %in% object@misc$pmhc$Barcode))
  message(dataset, ": ", nrow(counts), " pMHCs; ", ncol(counts), " cells.")
}

## Panel c: Entropy by HLA allele ##
hla_entropy_data <- function(object, dataset_name) {
  annotation <- as.data.frame(object@misc$pmhc)
  scores <- as.data.frame(object@misc$noise_score)

  stopifnot(all(c("Barcode", "HLA") %in% names(annotation)),
            "entropy" %in% names(scores), is.numeric(scores$entropy))
  if (anyDuplicated(annotation$Barcode) || anyDuplicated(rownames(scores))) {
    stop("Panel c requires one annotation and one saved entropy per Barcode.")
  }

  saved_entropy <- data.frame(
    Barcode = rownames(scores), entropy = scores$entropy,
    stringsAsFactors = FALSE
  )
  result <- dplyr::left_join(
    annotation[, c("Barcode", "HLA"), drop = FALSE],
    saved_entropy, by = "Barcode"
  )
  missing_entropy <- !is.finite(result$entropy)
  if (any(missing_entropy)) {
    warning(dataset_name, ": omitting ", sum(missing_entropy),
            " pMHC annotations without a finite saved entropy.")
  }
  result <- result[!missing_entropy, , drop = FALSE]
  result$HLA_gene <- gsub("[0-9]", "", result$HLA)
  result$dataset <- dataset_name
  result
}

hla_entropy_plot <- function(data, jitter_seed) {
  ggplot2::ggplot(data, ggplot2::aes(x = HLA, y = entropy, fill = HLA_gene)) +
    ggplot2::geom_boxplot() +
    ggplot2::geom_jitter(position = ggplot2::position_jitter(seed = jitter_seed)) +
    ggplot2::scale_fill_manual(values = c(A = "red", B = "green", C = "blue")) +
    ggplot2::labs(x = NULL, y = "Entropy", title = unique(data$dataset)) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, size = 13),
      axis.text.y = ggplot2::element_text(size = 13),
      axis.title.y = ggplot2::element_text(size = 13),
      legend.position = "none"
    )
}

## Panel f: Raw-count assignments ##
fig1_raw_rosner <- function(scores) {
  scores <- sort(scores, decreasing = FALSE)
  scores[scores < 0] <- 0
  # Preserve the current assign_pmhc() preprocessing, including 27 retained
  # scores when fewer than 25 features are nonzero in a larger panel.
  if (sum(scores != 0) < 25 && length(scores) > 25) {
    scores <- scores[order(scores)[(length(scores) - 26):length(scores)]]
  } else if (length(scores) > 25) {
    scores <- scores[scores != 0]
  }
  fit <- fig1_rosner_test(
    scores, k = 10, alpha = 0.001, pval_dist = "t",
    params = "remove_topx", remove_for_params = 2)
  candidates <- fit$all.stats[fit$all.stats$Outlier, , drop = FALSE]
  if (!nrow(candidates)) return(setNames(numeric(), character()))
  raw_outliers <- scores[scores >= min(candidates$Value)]
  p <- rev(round(candidates$P.Values, digits = 3))
  # The source pairs reversed p-values to ascending outlier scores. Stop
  # rather than inventing a pairing if a cutoff tie makes lengths unequal.
  if (length(raw_outliers) != length(p)) {
    stop("Rosner cutoff tie: outlier names and p-values differ in length.")
  }
  adjusted <- stats::p.adjust(p, method = "BH")
  names(adjusted) <- names(raw_outliers)
  adjusted[adjusted < 0.01]
}

# Draw the raw-count heatmap with green assignment frames.
fig1_f <- function() {
  ITRAP2::pmhc_heatmap(
    object = fig1_f_object, slot = "counts", hm_breaks = c(0, 5, 10),
    hm_palette = c("blue", "white", "red"), highlight_pmhc.tcr = TRUE,
    pmhc_order = fig1_f_rows, custom_annotations = "pmhc",
    custom_ann_palette = list(pmhc = fig1_f_pmhc_palette),
    show_legend_ann = FALSE, show_heatmap_legend = TRUE,
    clones_order = fig1_clones, clones = fig1_clones,
    column_split_var = NULL, show_row_names = TRUE, clean_mat = FALSE)
  invisible(NULL)
}

## Source-data tables ##
fig1_add_source <- function(stem, panel, description, table) {
  stopifnot(is.data.frame(table), !anyDuplicated(names(table)),
            !stem %in% names(fig1_source_tables))
  fig1_source_tables[[stem]] <<- table
  fig1_source_descriptions[stem] <<- description
  fig1_source_panels[stem] <<- panel
  invisible(NULL)
}

fig1_matrix_long <- function(mat, barcodes) {
  stopifnot(is.matrix(mat), length(barcodes) == nrow(mat),
            !anyNA(barcodes), !is.null(rownames(mat)),
            !is.null(colnames(mat)))
  data.frame(
    row_order = rep(seq_len(nrow(mat)), times = ncol(mat)),
    column_order = rep(seq_len(ncol(mat)), each = nrow(mat)),
    Barcode = rep(as.character(barcodes), times = ncol(mat)),
    pmhc = rep(rownames(mat), times = ncol(mat)),
    GEM = rep(colnames(mat), each = nrow(mat)),
    raw_UMI = as.numeric(mat), stringsAsFactors = FALSE)
}

fig1_c_box_table <- function(data, seed) {
  boxes <- ggplot2::ggplot_build(hla_entropy_plot(data, seed))$data[[1]]
  hla_levels <- sort(unique(as.character(data$HLA)))
  boxes$HLA <- hla_levels[as.integer(boxes$x)]
  data.frame(
    dataset = unique(data$dataset), HLA = boxes$HLA,
    n = vapply(boxes$HLA, function(h) sum(data$HLA == h), integer(1)),
    lower_whisker = boxes$ymin, lower_hinge = boxes$lower,
    median = boxes$middle, upper_hinge = boxes$upper,
    upper_whisker = boxes$ymax, stringsAsFactors = FALSE)
}
