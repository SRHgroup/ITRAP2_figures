# Helper functions for Figure3.R.
# Loaded by Figure3.R into the same environment as its panel data.

## Input checks ##
fig3_check_input <- function(object, name) {
  stopifnot(inherits(object, "Seurat"), "pMHC" %in% names(object@assays),
    all(c("clone_id", "clone_size", "pMHC_classification", "pMHC_confidence",
          "pMHC_pvalues", "pMHC_wclone_pvalues") %in% names(object@meta.data)),
    all(c("Barcode", "pmhc", "HLA") %in% names(object@misc$pmhc)),
    !anyDuplicated(object@misc$pmhc$Barcode))
  # The tenx annotation contains repeated peptide/HLA names for distinct
  # barcodes. Display-panel mappings below must be checked individually.
  for (layer in c("counts", "data", "scale.data")) {
    m <- SeuratObject::GetAssayData(object, assay = "pMHC", layer = layer)
    stopifnot(identical(colnames(m), rownames(object@meta.data)),
              all(rownames(m) %in% object@misc$pmhc$Barcode))
  }
  message(name, ": ", ncol(object), " GEMs.")
}

## Panels a and c: Assignment heatmaps ##
fig3_ac_frame_table <- function(pairs) {
  pairs |>
    dplyr::filter(pMHC_classification %in% fig3_ac_rows) |>
    dplyr::group_by(clone_id, pMHC_classification) |>
    dplyr::summarise(n_supporting_gems = dplyr::n_distinct(cell_id), .groups = "drop") |>
    dplyr::left_join(fig3_ac_clone_table, by = "clone_id", relationship = "many-to-one") |>
    dplyr::mutate(row_index = match(pMHC_classification, fig3_ac_rows),
                  supporting_fraction = n_supporting_gems / clone_size)
}

fig3_ac_make_palette <- function(clones) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv))
  # pmhc_heatmap assigns seed3 colours to sorted IDs before displaying size order.
  setNames(getFromNamespace("get_random_grid_colors", "ITRAP2")(length(clones), seed = 3),
           sort(clones))
}

fig3_ac_make_heatmap <- function(show_row_names = TRUE) {
  annotation <- ComplexHeatmap::HeatmapAnnotation(
    clone_id = factor(fig3_ac_md$clone_id, levels = fig3_ac_clones),
    col = list(clone_id = fig3_ac_palette), show_legend = FALSE,
    show_annotation_name = show_row_names)
  ComplexHeatmap::Heatmap(fig3_ac_matrix, name = "fig3_pmhc_counts",
    col = fig3_ac_colour_fun, cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = show_row_names, show_column_names = FALSE,
    row_names_gp = grid::gpar(fontsize = 8), top_annotation = annotation,
    show_heatmap_legend = FALSE, use_raster = TRUE, raster_device = "png",
    raster_device_param = list(type = "cairo"))
}

fig3_ac_draw <- function(heatmap, frames) {
  result <- ComplexHeatmap::draw(heatmap)
  if (nrow(frames)) for (i in seq_len(nrow(frames))) {
    f <- frames[i, ]
    ComplexHeatmap::decorate_heatmap_body("fig3_pmhc_counts", {
      grid::grid.rect(x = ((f$first_column + f$last_column)/2 - .5)/ncol(fig3_ac_matrix),
        y = 1 - (f$row_index - .5)/nrow(fig3_ac_matrix),
        width = (f$last_column - f$first_column + 1)/ncol(fig3_ac_matrix),
        height = 1/nrow(fig3_ac_matrix),
        gp = grid::gpar(col = "green", lwd = 1, fill = NA))
    })
  }
  invisible(result)
}

fig3_a_draw <- function() fig3_ac_draw(fig3_a_heatmap, fig3_a_frames)

fig3_c_draw <- function() fig3_ac_draw(fig3_c_heatmap, fig3_c_frames)

## Source-data tables ##
fig3_csv_settings <- function(x) {
  flat <- unlist(x, recursive = TRUE, use.names = TRUE)
  data.frame(parameter = names(flat), value = as.character(flat),
             stringsAsFactors = FALSE)
}
