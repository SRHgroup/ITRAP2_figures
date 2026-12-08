# Helper functions for Figure2.R.
# Loaded by Figure2.R into the same environment as its panel data.

## Input checks ##
check_figure2_input <- function(object, label) {
  stopifnot(inherits(object, "Seurat"), "pMHC" %in% names(object@assays),
    all(c("clone_id", "clone_size", "pMHC_classification", "pMHC_confidence",
          "pMHC_pvalues", "pMHC_wclone_pvalues") %in% names(object@meta.data)),
    all(c("Barcode", "pmhc", "HLA") %in% names(object@misc$pmhc)),
    !anyDuplicated(object@misc$pmhc$Barcode), !anyDuplicated(object@misc$pmhc$pmhc))
  for (slot in fig2_slots) {
    m <- SeuratObject::GetAssayData(object, assay = "pMHC", layer = slot)
    stopifnot(identical(colnames(m), rownames(object@meta.data)),
              all(rownames(m) %in% object@misc$pmhc$Barcode))
  }
  message(label, ": ", ncol(object), " cells; ",
    nrow(SeuratObject::GetAssayData(object, assay = "pMHC", layer = "counts")), " pMHCs.")
}

## Panel a: Assignments and heatmaps ##
fig2_rosner_frame_pvalues <- function(scores) {
  scores <- sort(scores, decreasing = FALSE)
  scores[scores < 0] <- 0
  if (sum(scores != 0) < 25 && length(scores) > 25) {
    scores <- scores[order(scores)[(length(scores) - 26):length(scores)]]
  } else if (length(scores) > 25) {
    scores <- scores[scores != 0]
  }
  fit <- fig2_rosner_test(scores, k = 10, alpha = .001, pval_dist = "t",
                         params = "remove_topx", remove_for_params = 2)
  candidates <- fit$all.stats[fit$all.stats$Outlier, , drop = FALSE]
  if (!nrow(candidates)) return(setNames(numeric(), character()))
  selected <- scores[scores >= min(candidates$Value)]
  p <- rev(round(candidates$P.Values, digits = 3))
  if (length(selected) != length(p)) stop("Panel a: unmatched Rosner cutoff tie.")
  adjusted <- stats::p.adjust(p, method = "BH")
  names(adjusted) <- names(selected)
  adjusted[adjusted < .05]
}

# Draw a heatmap with assignment frames and example-clone outlines.
fig2_a_draw <- function(slot) {
  object <- fig2_a_object
  object$pMHC_classification <- unname(fig2_a_labels[[slot]][as.character(object$clone_id)])
  ITRAP2::pmhc_heatmap(object = object, slot = slot,
    hm_breaks = if (slot == "counts") c(0, 5, 10) else c(-5, 0, 10),
    hm_palette = c("blue", "white", "red"), highlight_pmhc.tcr = TRUE,
    pmhc_order = fig2_a_rows, show_legend_ann = FALSE,
    show_heatmap_legend = FALSE, clones_order = fig2_clones, clones = fig2_clones,
    column_split_var = NULL, show_row_names = slot == "scale.data",
    rowm.fonts = 8, clean_mat = FALSE, verbose = FALSE)
  ends <- cumsum(fig2_clone_table$clone_size)
  starts <- c(0, head(ends, -1))
  for (clone in c("17_2720", "3487_2473")) {
    i <- match(clone, fig2_clones)
    stopifnot(!is.na(i))
    x <- (starts[i] + ends[i]) / (2 * sum(fig2_clone_table$clone_size))
    w <- fig2_clone_table$clone_size[i] / sum(fig2_clone_table$clone_size)
    ComplexHeatmap::decorate_heatmap_body("pmhc_tcr_hmap", {
      grid::grid.rect(x = x, width = w, height = 1,
                      gp = grid::gpar(col = "black", lty = 2, lwd = 1.2, fill = NA))
    })
    ComplexHeatmap::decorate_annotation("clone_id", {
      grid::grid.rect(x = x, width = w, height = 1,
                      gp = grid::gpar(col = "black", lty = 2, lwd = 1.2, fill = NA))
    })
  }
  invisible(NULL)
}

## Source-data tables ##
fig2_add_table <- function(stem, panel, description, tab) {
  stopifnot(is.data.frame(tab), !stem %in% names(fig2_export_tables))
  fig2_export_tables[[stem]] <<- as.data.frame(tab, stringsAsFactors = FALSE)
  fig2_export_descriptions[[stem]] <<- description
  fig2_export_panels[[stem]] <<- panel
}

fig2_matrix_long <- function(m, slot) {
  stopifnot(is.matrix(m), !is.null(rownames(m)), !is.null(colnames(m)))
  data.frame(layer = slot, state = fig2_state_labels[[slot]],
    row_order = rep(seq_len(nrow(m)), times = ncol(m)),
    column_order = rep(seq_len(ncol(m)), each = nrow(m)),
    pmhc = rep(rownames(m), times = ncol(m)),
    GEM = rep(colnames(m), each = nrow(m)),
    value = as.vector(m), stringsAsFactors = FALSE)
}
