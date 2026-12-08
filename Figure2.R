# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 2: scaling and smoothing of pMHC signals.
# From the repository directory in RStudio:
#   source("Figure2.R")
# Loads the saved in-house Seurat object and prints panels a-c (c in parts).
# Batch use: open an explicit graphics device before sourcing this script.
# Tested with R4.3.1, Seurat4.4.0, SeuratObject5.0.1 and ITRAP2 0.1.0
# (installed commit 08843af). Session information is retained below.
# Panel-a Rosner calculations determine the green assignment frames.

## Setup ##
if (!interactive() && grDevices::dev.cur() == 1L) {
  stop("Source Figure2.R in RStudio, or open a graphics device before sourcing ",
       "it in a batch run. No default Rplots.pdf will be overwritten.")
}
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".")
required_packages <- c("Seurat", "ITRAP2", "dplyr", "tidyr", "tibble",
                       "ggplot2", "ComplexHeatmap", "circlize", "cowplot",
                       "patchwork")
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
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
  library(patchwork)
})
source(file.path(project_root, "Figure2_helper.R"), local = TRUE)

set.seed(100)
ones_file <- file.path(project_root, "input_data/saved_objects", "ones.Rds")
stopifnot(file.exists(ones_file))
ones <- readRDS(ones_file)
fig2_slots <- c("counts", "data", "scale.data")
fig2_state_labels <- c(counts = "Raw", data = "Scaled", scale.data = "Smoothed")
fig2_input_md5 <- tools::md5sum(ones_file)
fig2_session_info <- utils::sessionInfo()

check_figure2_input(ones, "In-house")

## a: pMHC heatmaps across denoising stages ##
# Three layers for the same 23 BC390 clonotypes (stored clone_size > 5).
# All 100 pMHCs enter the Rosner calculation; only the fixed 24 display rows
# are shown. Values are read from the saved layers, not rescaled/resmoothed.
fig2_a_cells <- rownames(ones@meta.data)[which(ones$BC == "BC390")]
fig2_a_object <- subset(ones, cells = fig2_a_cells)
fig2_clone_table <- fig2_a_object@meta.data |>
  dplyr::select(clone_id, clone_size) |>
  dplyr::filter(!is.na(clone_id), clone_size > 5) |>
  dplyr::distinct() |>
  dplyr::arrange(dplyr::desc(clone_size))
fig2_clones <- fig2_clone_table$clone_id
stopifnot(!anyDuplicated(fig2_clones), length(fig2_clones) == 23L)
fig2_a_rows <- c(
  "A0101_VTEHDTLLY", "A0101_FTDALGIDEY", "A0101_CTELKLSDY",
  "A0101_YSEHPTFTSQY", "A0101_SALPTNADLY", "A0101_TSDACMMTMY",
  "A0101_ATSRTLSYY", "A0101_CTDDNALAYY", "A0101_PTDNYITTY",
  "A0101_TIEVNSFSGY", "A0101_TTDPSFLGRYM", "A0101_VDDPCPIHFY",
  "A0301_RLRAEAQVK", "A0301_KLGGALQAK", "A0301_RVRAYTYSK",
  "B0702_TPRVTGGGAM", "B0702_TPSVSSSISSL", "B0702_PAWSRRTLL",
  "B0801_ELKRKMMYM", "B0801_ELRRKMMYM", "B0801_FLRGRAYGL",
  "B0801_ELKRKMIYM", "C0702_FRCPRRFCF", "C0702_CRVLCCYVL")
fig2_bc_to_pmhc <- setNames(ones@misc$pmhc$pmhc, ones@misc$pmhc$Barcode)
stopifnot(all(fig2_a_rows %in% unname(fig2_bc_to_pmhc)))
fig2_a_bulk_object <- subset(fig2_a_object, cells = rownames(fig2_a_object@meta.data)[
  which(fig2_a_object$clone_id %in% fig2_clones)])

# Supply the installed helper's missing formatting-only space() locally.
fig2_rosner_test <- ITRAP2::rosnerTest2
environment(fig2_rosner_test) <- list2env(
  list(space = function(n) strrep(" ", n)), parent = environment(fig2_rosner_test))

fig2_a_pseudobulk <- fig2_a_frame_pvalues <- fig2_a_labels <- list()
for (slot in fig2_slots) {
  # Sparse counts use the first GEM; dense transformed layers use the row mean.
  # FUN is explicit because the helper defaults to median for dense layers.
  bulk <- ITRAP2::ClonePseudobulk(fig2_a_bulk_object, assay = "pMHC", slot = slot,
                                 clone_col = "clone_id", filter_by_zscore = FALSE, FUN = mean)
  values <- setNames(lapply(fig2_clones, function(cl)
    fig2_rosner_frame_pvalues(bulk[, cl])), fig2_clones)
  labels <- vapply(values, function(p) {
    if (!length(p)) return("Negative")
    paste(unname(fig2_bc_to_pmhc[names(p)]), collapse = ":")
  }, character(1))
  fig2_a_pseudobulk[[slot]] <- bulk
  fig2_a_frame_pvalues[[slot]] <- values
  fig2_a_labels[[slot]] <- labels
}

fig2_a_parts <- setNames(lapply(fig2_slots, function(slot) {
  g <- grid::grid.grabExpr(fig2_a_draw(slot), width = if (slot == "scale.data") 5.3 else 4,
                           height = 5.6)
  body <- cowplot::ggdraw() + cowplot::draw_grob(g)
  # Shared transformed-value legend, with the same breaks/colors as the matrix.
  # Give legends meaningful titles instead of the helper's internal heatmap name.
  if (slot != "data") {
    breaks <- if (slot == "counts") c(0, 5, 10) else c(-5, 0, 10)
    lg <- grid::grid.grabExpr(ComplexHeatmap::draw(ComplexHeatmap::Legend(
      title = if (slot == "counts") "Raw UMI" else "Scaled",
      at = breaks, col_fun = circlize::colorRamp2(breaks, c("blue", "white", "red")),
      title_gp = grid::gpar(fontsize = 9), labels_gp = grid::gpar(fontsize = 9))),
      width = .8, height = 5.6)
    body <- cowplot::plot_grid(body, cowplot::ggdraw() + cowplot::draw_grob(lg),
                               nrow = 1, rel_widths = c(1, .16))
  }
  title <- cowplot::ggdraw() + cowplot::draw_label(fig2_state_labels[[slot]], fontface = "bold")
  cowplot::plot_grid(title, body, ncol = 1, rel_heights = c(.05, .95))
}), fig2_slots)
fig2_a <- cowplot::plot_grid(plotlist = fig2_a_parts, nrow = 1,
                            rel_widths = c(4, 4, 5.3))
print(fig2_a)

## b: Cell-level changes after scaling and smoothing ##
# Each line follows the same GEM across saved raw/scaled/smoothed values.
# Point area represents the number of overlapping GEMs, matching plot_smoothing.
fig2_b_examples <- data.frame(
  clone_id = c("3487_2473", "3487_2473", "17_2720", "17_2720"),
  pmhc = c("B0801_ELKRKMMYM", "A0101_CTDDNALAYY", "A0101_VTEHDTLLY", "A0301_KLGGALQAK"))
fig2_b_data <- vector("list", nrow(fig2_b_examples))
fig2_b_parts <- lapply(seq_len(nrow(fig2_b_examples)), function(i) {
  clone <- fig2_b_examples$clone_id[i]
  pmhc <- fig2_b_examples$pmhc[i]
  cells <- which(ones$clone_id == clone)
  barcode <- ones@misc$pmhc$Barcode[match(pmhc, ones@misc$pmhc$pmhc)]
  stopifnot(length(cells) > 0, length(barcode) == 1L, !is.na(barcode))
  data <- do.call(rbind, lapply(fig2_slots, function(slot) data.frame(
    state = fig2_state_labels[[slot]],
    value = as.numeric(SeuratObject::GetAssayData(ones, assay = "pMHC", layer = slot)[barcode, cells]),
    ids = seq_along(cells), GEM = colnames(ones)[cells])))
  data$state <- factor(data$state, levels = unname(fig2_state_labels))
  points <- data |> dplyr::group_by(state, value) |>
    dplyr::mutate(count = dplyr::n()) |> dplyr::ungroup()
  fig2_b_data[[i]] <<- data
  ggplot2::ggplot(data, ggplot2::aes(x = state, y = value, group = ids, color = factor(ids))) +
    ggplot2::geom_line(show.legend = FALSE) +
    ggplot2::geom_point(data = points, ggplot2::aes(size = count), show.legend = FALSE) +
    ggplot2::labs(x = NULL, y = "Value", title = paste0("clone ", clone, "\n", pmhc)) +
    ggplot2::theme_classic() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5, size = 11),
      axis.text.x = ggplot2::element_text(size = 12), axis.text.y = ggplot2::element_text(size = 10),
      axis.title.y = ggplot2::element_text(size = 13))
})
fig2_b <- patchwork::wrap_plots(fig2_b_parts, nrow = 1)
print(fig2_b)

## c: Within-clone signal distributions and concordance ##
# One 38-GEM clonotype, retaining rows with summed RAW UMI >10 in every layer.
# The helper's npos label counts values >2 in the plotted layer. Concordance
# uses the source z_score_c=1.2, fraction_c=.5 and exclude_top_pmhc=TRUE.
fig2_c_clone <- "3487_2473"
fig2_c_n <- sum(ones$clone_id == fig2_c_clone, na.rm = TRUE)
stopifnot(fig2_c_n == 38L)
fig2_c_results <- setNames(lapply(seq_along(fig2_slots), function(i) {
  slot <- fig2_slots[i]
  set.seed(100 + i)
  ITRAP2::pmhc_dist_per_clone(object = ones, clone = fig2_c_clone, slot = slot,
    aggr_threshold = 10, z_score_c = 1.2, fraction_c = .5, exclude_top_pmhc = TRUE,
    dot_fontsize = 9, hm_fontsize = 9, conc_fontsize = 8,
    return_pmhcs = TRUE, display_pvalues = FALSE)
}), fig2_slots)
fig2_c_parts <- setNames(lapply(fig2_slots, function(slot) {
  title <- cowplot::ggdraw() + cowplot::draw_label(fig2_state_labels[[slot]], fontface = "bold")
  cowplot::plot_grid(title, fig2_c_results[[slot]]$plot, ncol = 1, rel_heights = c(.06, .94))
}), fig2_slots)
fig2_c_title <- cowplot::ggdraw() + cowplot::draw_label(
  paste0("clonotype = ", fig2_c_clone, "; #gems=", fig2_c_n), fontface = "bold")
fig2_c <- cowplot::plot_grid(fig2_c_title,
  cowplot::plot_grid(plotlist = fig2_c_parts, ncol = 1), ncol = 1, rel_heights = c(.025, .975))
# Print each full-width view for readable feature labels in RStudio; fig2_c
# retains a stacked layout for export (approximately 9 x 12 inches).
for (part in fig2_c_parts) print(part)

# Retain plots and their numerical source data in the R session.
figure2_panels <- list(a = fig2_a, b = fig2_b, c = fig2_c)
figure2_source_data <- list(a_frames = fig2_a_frame_pvalues, b = fig2_b_data,
                           c = lapply(fig2_c_results, `[[`, "pmhc_vec"))
message("Figure 2 panels a-c generated from the saved in-house object.")

## Export panel values and annotations ##
# Tables retain unrounded values, including negatives and values outside the
# colour scale. Heatmap row 1 is the top row; column 1 is the leftmost GEM.
fig2_export_tables <- fig2_export_descriptions <- fig2_export_panels <- list()
fig2_annotation <- as.data.frame(ones@misc$pmhc, stringsAsFactors = FALSE)
fig2_pmhc_to_bc <- setNames(fig2_annotation$Barcode, fig2_annotation$pmhc)

# Extract panel-a matrices in display order, preserving the random-number
# state around the annotation-colour calculation.
fig2_export_rng <- .Random.seed
fig2_a_export_heatmaps <- setNames(lapply(fig2_slots, function(slot) {
  object <- fig2_a_object
  object$pMHC_classification <- unname(fig2_a_labels[[slot]][as.character(object$clone_id)])
  ITRAP2::pmhc_heatmap(object = object, slot = slot,
    hm_breaks = if (slot == "counts") c(0, 5, 10) else c(-5, 0, 10),
    hm_palette = c("blue", "white", "red"), highlight_pmhc.tcr = FALSE,
    pmhc_order = fig2_a_rows, show_legend_ann = FALSE,
    show_heatmap_legend = FALSE, clones_order = fig2_clones, clones = fig2_clones,
    column_split_var = NULL, show_row_names = slot == "scale.data",
    rowm.fonts = 8, clean_mat = FALSE, verbose = FALSE)
}), fig2_slots)
.Random.seed <- fig2_export_rng
fig2_a_export_matrices <- lapply(fig2_a_export_heatmaps, function(h) h@matrix)
fig2_a_export_gems <- colnames(fig2_a_export_matrices[[1]])
stopifnot(all(vapply(fig2_a_export_matrices, function(m)
  identical(rownames(m), fig2_a_rows) && identical(colnames(m), fig2_a_export_gems), logical(1))))
fig2_a_export_cell_md <- ones@meta.data[fig2_a_export_gems, , drop = FALSE]
fig2_a_export_cell_order <- data.frame(
  column_order = seq_along(fig2_a_export_gems), GEM = fig2_a_export_gems,
  input_column_order = match(fig2_a_export_gems, colnames(ones)),
  clone_id = as.character(fig2_a_export_cell_md$clone_id),
  clone_order = match(fig2_a_export_cell_md$clone_id, fig2_clones),
  donor = as.character(fig2_a_export_cell_md$BC),
  stored_clone_size = fig2_a_export_cell_md$clone_size,
  displayed_clone_size = as.integer(table(fig2_a_export_cell_md$clone_id)[
    as.character(fig2_a_export_cell_md$clone_id)]), stringsAsFactors = FALSE)
fig2_a_export_values <- do.call(rbind, lapply(fig2_slots, function(slot) {
  m <- fig2_a_export_matrices[[slot]]
  # Direct equality to the saved layer in the helper's actual row/GEM order.
  saved <- as.matrix(SeuratObject::GetAssayData(ones, assay = "pMHC", layer = slot)[
    unname(fig2_pmhc_to_bc[rownames(m)]), colnames(m), drop = FALSE])
  stopifnot(identical(as.vector(m), as.vector(saved)))
  tab <- fig2_matrix_long(m, slot)
  tab$Barcode <- unname(fig2_pmhc_to_bc[tab$pmhc])
  tab$clone_id <- fig2_a_export_cell_order$clone_id[tab$column_order]
  tab
}))
fig2_add_table("Figure2a_heatmap_values", "a",
  "Exact saved-layer values in the installed heatmap helper's display order; no clipping or rounding.", fig2_a_export_values)
fig2_add_table("Figure2a_GEM_order", "a",
  "Left-to-right GEM/clone order, original object position and stored versus displayed clone sizes.", fig2_a_export_cell_order)
fig2_add_table("Figure2a_row_order", "a", "Top-to-bottom displayed pMHC order.",
  data.frame(row_order = seq_along(fig2_a_rows), pmhc = fig2_a_rows,
    Barcode = unname(fig2_pmhc_to_bc[fig2_a_rows]), stringsAsFactors = FALSE))

# All 100 features enter the existing pseudobulk/frame calculation, including
# rows omitted from the 24-row heatmap. Export them without rerunning Rosner.
fig2_a_export_bulk <- do.call(rbind, lapply(fig2_slots, function(slot) {
  m <- fig2_a_pseudobulk[[slot]][, fig2_clones, drop = FALSE]
  data.frame(layer = slot, state = fig2_state_labels[[slot]],
    clone_id = rep(colnames(m), each = nrow(m)),
    clone_order = rep(seq_len(ncol(m)), each = nrow(m)),
    assay_row_order = rep(seq_len(nrow(m)), times = ncol(m)),
    Barcode = rep(rownames(m), times = ncol(m)),
    pmhc = rep(unname(fig2_bc_to_pmhc[rownames(m)]), times = ncol(m)),
    value = as.vector(as.matrix(m)),
    aggregation = if (slot == "counts") "first_GEM_sparse_helper" else "mean",
    stringsAsFactors = FALSE)
}))
fig2_add_table("Figure2a_frame_pseudobulk_input", "a",
  "All 100-feature pseudobulk inputs to the existing green-frame Rosner calculation; sparse counts use the helper's first-GEM behaviour.", fig2_a_export_bulk)
fig2_a_export_frames <- do.call(rbind, lapply(fig2_slots, function(slot) {
  do.call(rbind, lapply(fig2_clones, function(clone) {
    p <- fig2_a_frame_pvalues[[slot]][[clone]]
    if (!length(p)) return(NULL)
    cols <- which(fig2_a_export_cell_order$clone_id == clone)
    pmhc <- unname(fig2_bc_to_pmhc[names(p)])
    row <- match(pmhc, fig2_a_rows)
    data.frame(layer = slot, state = fig2_state_labels[[slot]], clone_id = clone,
      clone_order = match(clone, fig2_clones), Barcode = names(p), pmhc = pmhc,
      adjusted_pvalue = as.numeric(p), displayed_frame = !is.na(row), row_order = row,
      first_column = min(cols), last_column = max(cols),
      x_center_npc = ((min(cols) + max(cols)) / 2 - .5) / length(fig2_a_export_gems),
      y_center_npc = 1 - (row - .5) / length(fig2_a_rows),
      width_npc = (max(cols) - min(cols) + 1) / length(fig2_a_export_gems),
      height_npc = 1 / length(fig2_a_rows), stringsAsFactors = FALSE)
  }))
}))
fig2_add_table("Figure2a_green_frame_assignments", "a",
  "Existing Rosner/BH-selected labels and exact green-frame geometry; displayed_frame distinguishes labels outside the 24 shown rows.", fig2_a_export_frames)
fig2_a_export_labels <- do.call(rbind, lapply(fig2_slots, function(slot)
  data.frame(layer = slot, state = fig2_state_labels[[slot]], clone_order = seq_along(fig2_clones),
    clone_id = fig2_clones, classification = unname(fig2_a_labels[[slot]][fig2_clones]),
    stringsAsFactors = FALSE)))
fig2_add_table("Figure2a_clone_display_labels", "a",
  "Display-only clone classifications, including Negative clones; saved object assignments are unchanged.", fig2_a_export_labels)
fig2_a_export_ends <- cumsum(fig2_clone_table$clone_size)
fig2_a_export_starts <- c(0, head(fig2_a_export_ends, -1))
fig2_a_export_outlines <- do.call(rbind, lapply(fig2_slots, function(slot) {
  i <- match(c("17_2720", "3487_2473"), fig2_clones)
  data.frame(layer = slot, state = fig2_state_labels[[slot]], clone_id = fig2_clones[i],
    clone_order = i, stored_clone_size = fig2_clone_table$clone_size[i],
    x_center_npc = (fig2_a_export_starts[i] + fig2_a_export_ends[i]) /
      (2 * sum(fig2_clone_table$clone_size)),
    width_npc = fig2_clone_table$clone_size[i] / sum(fig2_clone_table$clone_size),
    y_center_npc = .5, height_npc = 1,
    drawn_in = "heatmap_body_and_clone_id_annotation", stringsAsFactors = FALSE)
}))
fig2_add_table("Figure2a_example_outline_geometry", "a",
  "Dashed black example outlines, using the script's stored-clone-size geometry in both the heatmap and top annotation.", fig2_a_export_outlines)
fig2_add_table("Figure2a_colour_breaks", "a", "Heatmap colour interpolation anchors; source values remain unclipped.",
  do.call(rbind, lapply(fig2_slots, function(slot) data.frame(layer = slot,
    state = fig2_state_labels[[slot]], anchor_order = 1:3,
    value = if (slot == "counts") c(0, 5, 10) else c(-5, 0, 10),
    colour = c("blue", "white", "red"), stringsAsFactors = FALSE))))

# b: export per-GEM trajectories and the overlap counts used for point sizes.
fig2_b_export_observations <- fig2_b_export_points <- fig2_b_export_counts <- list()
for (i in seq_len(nrow(fig2_b_examples))) {
  base <- fig2_b_data[[i]]
  points <- as.data.frame(fig2_b_parts[[i]]$layers[[2]]$data)
  built <- ggplot2::ggplot_build(fig2_b_parts[[i]])$data[[2]]
  stopifnot(identical(as.character(points$state), as.character(base$state)),
    identical(points$GEM, base$GEM), identical(points$value, base$value),
    identical(as.numeric(built$y), as.numeric(points$value)))
  key <- data.frame(example = i, clone_id = fig2_b_examples$clone_id[i],
    pmhc = fig2_b_examples$pmhc[i], Barcode = unname(fig2_pmhc_to_bc[fig2_b_examples$pmhc[i]]))
  base$state_order <- as.integer(base$state)
  base$layer <- fig2_slots[base$state_order]
  base$input_row_order <- seq_len(nrow(base))
  fig2_b_export_observations[[i]] <- cbind(key[rep(1L, nrow(base)), ], base)
  points$state_order <- as.integer(points$state)
  points$layer <- fig2_slots[points$state_order]
  points$point_layer_row <- seq_len(nrow(points))
  points$plotted_x <- as.numeric(built$x)
  points$plotted_y <- as.numeric(built$y)
  points$mapped_point_size <- as.numeric(built$size)
  fig2_b_export_points[[i]] <- cbind(key[rep(1L, nrow(points)), ], points)
  counts <- points |> dplyr::select(state, state_order, layer, value, count) |> dplyr::distinct()
  stopifnot(sum(counts$count) == nrow(points))
  fig2_b_export_counts[[i]] <- cbind(key[rep(1L, nrow(counts)), ], counts)
}
fig2_add_table("Figure2b_GEM_trajectories", "b",
  "Every observed GEM value across the three saved layers, with example identity and trajectory index.", do.call(rbind, fig2_b_export_observations))
fig2_add_table("Figure2b_point_layer", "b",
  "Actual geom_point input and built x/y/size; overlapping GEM points are repeated as in the plot.", do.call(rbind, fig2_b_export_points))
fig2_add_table("Figure2b_overlap_counts", "b",
  "Unique example/state/value groups and their overlapping-GEM counts, which determine point size.", do.call(rbind, fig2_b_export_counts))

# c follows the installed pmhc_dist_per_clone: retain raw row sum >10, preserve
# assay row/GEM order, display all saved values, label npos using value >2.
# Concordance comes directly from the helper's returned, plotted pmhc_vec.
fig2_c_export_gems <- colnames(ones)[which(ones$clone_id == fig2_c_clone)]
fig2_c_export_counts <- SeuratObject::GetAssayData(ones, assay = "pMHC", layer = "counts")[,
  fig2_c_export_gems, drop = FALSE]
fig2_c_export_raw_sums <- rowSums(fig2_c_export_counts)
fig2_c_export_barcodes <- names(fig2_c_export_raw_sums)[fig2_c_export_raw_sums > 10]
fig2_c_export_rows <- unname(fig2_bc_to_pmhc[fig2_c_export_barcodes])
stopifnot(length(fig2_c_export_gems) == fig2_c_n, !anyNA(fig2_c_export_rows))
fig2_c_export_values <- fig2_c_export_annotations <- list()
for (slot in fig2_slots) {
  m <- as.matrix(SeuratObject::GetAssayData(ones, assay = "pMHC", layer = slot)[
    fig2_c_export_barcodes, fig2_c_export_gems, drop = FALSE])
  rownames(m) <- fig2_c_export_rows
  tab <- fig2_matrix_long(m, slot)
  tab$Barcode <- unname(fig2_pmhc_to_bc[tab$pmhc])
  tab$clone_id <- fig2_c_clone
  tab$distribution_y_category <- nrow(m) + 1L - tab$row_order
  fig2_c_export_values[[slot]] <- tab
  concordance <- fig2_c_results[[slot]]$pmhc_vec
  stopifnot(!anyDuplicated(as.character(concordance$pmhc)),
    setequal(as.character(concordance$pmhc), rownames(m)),
    identical(levels(concordance$pmhc), rev(rownames(m))))
  ci <- match(rownames(m), as.character(concordance$pmhc))
  npos <- rowSums(m > 2)
  fig2_c_export_annotations[[slot]] <- data.frame(layer = slot,
    state = fig2_state_labels[[slot]], clone_id = fig2_c_clone,
    row_order = seq_len(nrow(m)), pmhc = rownames(m), Barcode = fig2_c_export_barcodes,
    raw_UMI_sum = unname(fig2_c_export_raw_sums[fig2_c_export_barcodes]),
    n_GEMs = ncol(m), npos_threshold = 2, npos = as.integer(npos),
    displayed_npos_label = paste0("npos=", npos),
    concordance = as.numeric(concordance$concordance[ci]),
    concordance_returned_row = ci,
    distribution_y_category = nrow(m) + 1L - seq_len(nrow(m)),
    concordance_reaction_threshold = 1.2, concordance_reaction_fraction_cutoff = .5,
    stringsAsFactors = FALSE)
}
fig2_add_table("Figure2c_heatmap_and_distribution_values", "c",
  "Exact values shared by the heatmaps and per-GEM distributions; display jitter is cosmetic and is not added to measurements.", do.call(rbind, fig2_c_export_values))
fig2_add_table("Figure2c_row_annotations_and_concordance", "c",
  "Top-to-bottom row order, raw-sum inclusion values, exact npos labels and actual helper-returned plotted concordance.", do.call(rbind, fig2_c_export_annotations))
fig2_add_table("Figure2c_GEM_order", "c", "Left-to-right GEM order for the same 38-GEM clonotype in all layers.",
  data.frame(column_order = seq_along(fig2_c_export_gems), GEM = fig2_c_export_gems,
    input_column_order = match(fig2_c_export_gems, colnames(ones)), clone_id = fig2_c_clone,
    donor = as.character(ones@meta.data[fig2_c_export_gems, "BC"]), stringsAsFactors = FALSE))
fig2_add_table("Figure2c_feature_selection", "c",
  "All raw feature sums and the strict >10 inclusion rule, including excluded rows.",
  data.frame(assay_row_order = seq_along(fig2_c_export_raw_sums),
    Barcode = names(fig2_c_export_raw_sums), pmhc = unname(fig2_bc_to_pmhc[names(fig2_c_export_raw_sums)]),
    raw_UMI_sum = as.numeric(fig2_c_export_raw_sums), included = fig2_c_export_raw_sums > 10,
    stringsAsFactors = FALSE))

stopifnot(identical(unname(tools::md5sum(ones_file)), unname(fig2_input_md5)))
source(file.path(project_root, "export_figure_source_data.R"))
figure2_source_data_index <- write_figure_source_tables(figure = 2L,
  tables = fig2_export_tables, descriptions = unlist(fig2_export_descriptions),
  panels = unlist(fig2_export_panels), project_root = project_root,
  notes = c(
    paste0("Input: input_data/saved_objects/ones.Rds; MD5 ", unname(fig2_input_md5), "."),
    "Panels a-c use the in-house dataset.",
    "Panel a frames are display-only Rosner/BH classifications. All 100 features enter the saved first-GEM/mean pseudobulk calculation; 24 are displayed. Existing saved specificity assignments are not changed.",
    "Panel a green-frame coordinates use actual displayed GEM positions; dashed black outlines retain the plot's stored-clone-size calculation. npc coordinates range from 0 to 1, with y measured from the bottom.",
    "Panel b has GEM trajectories and overlapping-count-sized points, with no boxplot. Point-layer rows retain repeated overlapping points; overlap_counts contains one row per state/value group.",
    "Panel c heatmap and distribution values are identical measurements. geom_jitter adds cosmetic display offsets; exported source values exclude those offsets. Plot seeds are 101, 102 and 103 for Raw, Scaled and Smoothed.",
    "Panel c npos uses values >2. Its concordance uses the source z_score_c=1.2, fraction_c=0.5 and exclude_top_pmhc=TRUE; returned values are exported directly. No p-values are displayed in c.",
    "The footer obtains panel-a matrices from the same plotting helper without drawing again; it restores the RNG state. All CSVs are checked after writing, and the input object file MD5 is checked unchanged."))
