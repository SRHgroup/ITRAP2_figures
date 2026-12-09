# Functions used by Figure5.R. Source through the entry script.

# Join saved assignments, staining labels and structural confidence.
fig5_prepare_data <- function(ones, validation_path, hla_table = NULL) {
  required <- c("dplyr", "tidyr", "readr", "stringr")
  stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
  if (!inherits(ones, "Seurat")) stop("ones must be the saved in-house Seurat object.")
  if (!file.exists(validation_path)) stop("Figure 5 input file is missing.")

  # Read the combined input as text to preserve supplied decimal precision.
  validation_input <- readr::read_csv(validation_path, show_col_types = FALSE, # Download this table from Zenodo: https://doi.org/10.5281/zenodo.24969090
    col_types = readr::cols(.default = readr::col_character()))
  staining_columns <- c("TCR_name", "HLA", "peptide", "Mean_CD3", "mean_PE",
    "Mean_APC", "Mean_MFI", "Freq_event", "Count", "Status")
  # Optional restaining metadata are retained in the source-data export.
  staining_columns <- c(staining_columns, intersect(c("New_TCR_ID", "CD3_freq_parent",
    "CD3_count", "Status_note", "staining_update"), names(validation_input)))
  structural_columns <- c("clone_id", "pMHC_classification", "af_confidence", "ipsae_d0dom")
  stopifnot(all(c(staining_columns, structural_columns,
    "staining_record_order", "structural_record_order") %in% names(validation_input)))
  # Replicate staining rows and untested structural-score rows remain separate.
  raw_staining <- validation_input |>
    dplyr::filter(!is.na(staining_record_order)) |>
    dplyr::arrange(as.integer(staining_record_order))
  stopifnot(!anyDuplicated(raw_staining$staining_record_order))
  raw_staining <- raw_staining[, staining_columns]
  needed_staining <- c("TCR_name", "HLA", "peptide", "Status")
  if (!all(needed_staining %in% names(raw_staining))) stop("Staining columns are missing.")
  key_columns <- c("TCR_name", "HLA", "peptide")
  if (any(vapply(raw_staining[key_columns], function(x) any(is.na(x) | !nzchar(x)), logical(1)))) {
    stop("Staining identifiers must be nonempty; do not silently discard unidentified records.")
  }
  structural_scores_text <- validation_input |>
    dplyr::filter(!is.na(structural_record_order)) |>
    dplyr::select(structural_record_order, dplyr::all_of(structural_columns)) |>
    dplyr::distinct() |>
    dplyr::arrange(as.integer(structural_record_order))
  stopifnot(!anyDuplicated(structural_scores_text$structural_record_order))
  if (!all(structural_columns %in% names(structural_scores_text))) stop("Structural-score columns are missing.")
  structural_scores_text <- structural_scores_text[, structural_columns]
  if (anyDuplicated(structural_scores_text[c("clone_id", "pMHC_classification")])) {
    stop("Structural scores require unique clone_id/pMHC_classification keys.")
  }
  if (any(vapply(structural_scores_text[c("clone_id", "pMHC_classification")],
                 function(x) any(is.na(x) | !nzchar(x)), logical(1)))) {
    stop("Structural-score identifiers must be nonempty.")
  }
  structural_scores <- structural_scores_text
  for (column in c("af_confidence", "ipsae_d0dom")) {
    structural_scores[[column]] <- suppressWarnings(as.numeric(structural_scores_text[[column]]))
    if (any(!is.na(structural_scores_text[[column]]) & is.na(structural_scores[[column]]))) {
      stop("Nonnumeric structural score in ", column, ".")
    }
  }

  # Use the six HLA allele columns in the saved object or supplementary table.
  if (is.null(hla_table)) hla_table <- ones@misc$hla_genotypes
  hla_table <- as.data.frame(hla_table, stringsAsFactors = FALSE)
  names(hla_table) <- gsub("-", "_", names(hla_table), fixed = TRUE)
  allele_columns <- c("HLA_A1", "HLA_A2", "HLA_B1", "HLA_B2", "HLA_C1", "HLA_C2")
  if (!all(c("BC", allele_columns) %in% names(hla_table))) {
    stop("HLA input must contain BC and six HLA_A1/A2/B1/B2/C1/C2 allele columns.")
  }
  hla_table <- hla_table[, c("BC", allele_columns)]
  if (anyDuplicated(hla_table$BC)) stop("HLA input must contain one row per donor.")

  # Candidates require paired productive TCRs, saved positive assignments
  # and clones with more than three GEMs.
  sequence_columns <- c("full_tcr", "cdr1_alpha", "cdr2_alpha", "cdr3_alpha",
                        "cdr1_beta", "cdr2_beta", "cdr3_beta")
  metric_columns <- c("pMHC_confidence", "pMHC_pvalues", "pMHC_wclone_pvalues",
                      "pMHC_deltas", "pMHC_scaled_umis")
  pair_columns <- c("pMHC_classification", metric_columns, "clone_id", "junction_beta",
                    "junction_alpha", "clone_size", "BC", sequence_columns)
  metadata <- ones@meta.data
  if (!all(c(pair_columns, "productive_beta", "productive_alpha") %in% names(metadata))) {
    stop("Saved ones metadata lacks required paired-TCR, sequence or assignment fields.")
  }
  candidate_assignments <- metadata |>
    dplyr::filter(productive_beta & productive_alpha,
                  !is.na(pMHC_classification), pMHC_classification != "Negative") |>
    dplyr::select(dplyr::all_of(pair_columns)) |>
    tidyr::separate_rows(dplyr::all_of(c("pMHC_classification", metric_columns)), sep = ":") |>
    dplyr::mutate(
      HLA = sub("_.+", "", pMHC_classification),
      peptide = sub(".+_", "", pMHC_classification),
      tcr_pmhc = paste(junction_beta, junction_alpha, peptide, sep = "_")) |>
    dplyr::distinct() |>
    dplyr::filter(clone_size > 3, BC %in% c("BC390", "BC360", "BC311", "BC388")) |>
    dplyr::mutate(unique_id = paste(BC, tcr_pmhc, sep = "_"),
                  donor_tcr = paste(BC, clone_id, sep = "_")) |>
    dplyr::arrange(BC, pMHC_classification, clone_size)
  if (any(!candidate_assignments$BC %in% hla_table$BC)) stop("A candidate donor lacks HLA annotations.")
  candidate_assignments <- dplyr::left_join(candidate_assignments, hla_table, by = "BC") |>
    dplyr::rowwise() |>
    dplyr::mutate(hla_match = HLA %in% dplyr::c_across(dplyr::all_of(allele_columns))) |>
    dplyr::ungroup() |>
    dplyr::group_by(unique_id) |>
    dplyr::summarise(dplyr::across(dplyr::everything(), function(x) {
      values <- stats::na.omit(x)
      if (length(values)) values[1] else NA
    }), .groups = "drop") |>
    dplyr::mutate(TCR_name = paste(BC, clone_id, sep = "_"),
                  TCR_pMHC = paste(TCR_name, HLA, peptide, sep = "_"),
                  hla_match = as.character(hla_match))
  if (anyDuplicated(candidate_assignments$TCR_pMHC)) stop("Conflicting candidate pair rows after source collapse.")

  # Structural scores use clone/pMHC keys; check for collisions across donors.
  staining_keys <- raw_staining |>
    dplyr::mutate(
      donor = sub("_.*", "", TCR_name), clone_id = sub("^[^_]+_", "", TCR_name),
      pMHC_classification = paste(HLA, peptide, sep = "_"),
      TCR_pMHC = paste(TCR_name, HLA, peptide, sep = "_"))
  donor_keys <- staining_keys |>
    dplyr::distinct(TCR_name, clone_id, pMHC_classification) |>
    dplyr::count(clone_id, pMHC_classification)
  if (any(donor_keys$n > 1L)) stop("Donor-ambiguous structural-score key; resolve before joining.")
  if (any(staining_keys$HLA == "Negative" | staining_keys$peptide == "Negative")) {
    stop("Negative-control design records require explicit handling.")
  }
  valid_all <- dplyr::left_join(staining_keys, structural_scores,
                                by = c("clone_id", "pMHC_classification")) |>
    dplyr::mutate(stained = TRUE, staining_record_order = dplyr::row_number())
  overlap <- intersect(candidate_assignments$TCR_pMHC, valid_all$TCR_pMHC)
  knock_in <- candidate_assignments[candidate_assignments$TCR_pMHC %in% overlap, , drop = FALSE]
  valid <- valid_all[valid_all$TCR_pMHC %in% overlap, , drop = FALSE]

  # Conservative pair label for calibration/summary: any yes+no conflict is
  # unresolved; otherwise yes wins, then unresolved, then no. Heatmap frame
  # coloring separately uses any-positive precedence on raw replicate records.
  staining_pairs_all <- staining_keys |>
    dplyr::mutate(status_clean = tolower(trimws(as.character(Status)))) |>
    dplyr::group_by(TCR_name, HLA, peptide) |>
    dplyr::summarise(
      Status = dplyr::case_when(
        any(status_clean == "yes", na.rm = TRUE) & any(status_clean == "no", na.rm = TRUE) ~ "Unresolved",
        any(status_clean == "yes", na.rm = TRUE) ~ "yes",
        any(status_clean == "unresolved", na.rm = TRUE) ~ "Unresolved",
        any(status_clean == "no", na.rm = TRUE) ~ "no",
        TRUE ~ NA_character_),
      n_staining_records = dplyr::n(),
      any_positive_record = any(status_clean == "yes", na.rm = TRUE),
      .groups = "drop") |>
    dplyr::mutate(
      donor = sub("_.*", "", TCR_name), clone_id = sub("^[^_]+_", "", TCR_name),
      pMHC_classification = paste(HLA, peptide, sep = "_"),
      TCR_pMHC = paste(TCR_name, HLA, peptide, sep = "_"))

  collapse_sequence_values <- function(values) {
    values <- unique(as.character(values[!is.na(values)]))
    values <- values[nzchar(values)]
    if (!length(values)) NA_character_ else paste(values, collapse = "; ")
  }
  summary_clones <- knock_in |>
    dplyr::select(TCR_name, dplyr::all_of(sequence_columns)) |>
    dplyr::group_by(TCR_name) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(sequence_columns), collapse_sequence_values),
                     .groups = "drop")
  summary_metric_columns <- c("pMHC_deltas", "pMHC_scaled_umis", "pMHC_wclone_pvalues",
                              "pMHC_pvalues", "hla_match")
  summary_pair_metrics <- knock_in |>
    dplyr::select(TCR_name, HLA, peptide, dplyr::all_of(summary_metric_columns)) |>
    dplyr::distinct()
  if (anyDuplicated(summary_pair_metrics[c("TCR_name", "HLA", "peptide")])) {
    stop("Conflicting pair metrics in the staining summary.")
  }
  staining_summary <- staining_pairs_all |>
    dplyr::filter(!is.na(Status), nzchar(Status)) |>
    dplyr::select(TCR_name, clone_id, donor, HLA, peptide, pMHC_classification, Status) |>
    dplyr::left_join(structural_scores_text, by = c("clone_id", "pMHC_classification")) |>
    dplyr::left_join(summary_clones, by = "TCR_name") |>
    dplyr::left_join(summary_pair_metrics, by = c("TCR_name", "HLA", "peptide")) |>
    dplyr::arrange(donor, TCR_name, HLA, peptide) |>
    dplyr::select(dplyr::all_of(sequence_columns), clone_id, Status, pMHC_classification,
                  pMHC_deltas, pMHC_scaled_umis, pMHC_wclone_pvalues, pMHC_pvalues,
                  af_confidence, ipsae_d0dom, donor, HLA, hla_match, TCR_name)

  cohort_audit <- staining_pairs_all |>
    dplyr::left_join(structural_scores, by = c("clone_id", "pMHC_classification")) |>
    dplyr::left_join(knock_in |>
      dplyr::select(TCR_pMHC, clone_size, dplyr::all_of(metric_columns), hla_match),
      by = "TCR_pMHC") |>
    dplyr::mutate(
      included_in_main_figure_cohort = TCR_pMHC %in% overlap,
      definite_staining_label = Status %in% c("yes", "no"),
      missing_assignment_metrics = !dplyr::if_all(dplyr::all_of(metric_columns),
        function(x) is.finite(suppressWarnings(as.numeric(x)))),
      included_in_threshold_fitting_cohort = included_in_main_figure_cohort & definite_staining_label,
      missing_af_confidence = !is.finite(af_confidence),
      cohort_exclusion = dplyr::case_when(
        !included_in_main_figure_cohort ~ "No matching eligible stored ITRAP2 assignment",
        is.na(Status) ~ "Unknown staining status",
        Status == "Unresolved" ~ "Unresolved label: retained in main cohort, excluded from fitting",
        TRUE ~ "Included")) |>
    dplyr::arrange(donor, TCR_name, HLA, peptide)

  list(knock_in = knock_in, valid = valid, raw_staining = raw_staining,
       structural_scores = structural_scores,
       structural_scores_text = structural_scores_text,
       staining_summary = staining_summary, cohort_audit = cohort_audit,
       staining_pairs_all = staining_pairs_all,
       candidate_assignments = candidate_assignments, hla_table = hla_table)
}

# Raw-count heatmap with predicted and tetramer-supported frames.
fig5_make_panel_b <- function(ones, knock_in, valid) {
  stopifnot(inherits(ones, "Seurat"),
    all(c("TCR_name", "BC", "clone_id", "clone_size") %in% names(knock_in)),
    all(c("TCR_name", "HLA", "peptide", "Status") %in% names(valid)),
    all(c("Barcode", "pmhc", "Sequence") %in% names(ones@misc$pmhc)))

  clone_info <- knock_in |>
    dplyr::filter(!is.na(TCR_name), !is.na(BC), !is.na(clone_id)) |>
    dplyr::distinct(TCR_name, BC, clone_id, clone_size) |>
    dplyr::arrange(BC, dplyr::desc(clone_size), clone_id)
  clone_info <- as.data.frame(clone_info, stringsAsFactors = FALSE)
  stopifnot(nrow(clone_info) > 0L, !anyDuplicated(clone_info$TCR_name),
    identical(as.character(clone_info$TCR_name),
      paste(clone_info$BC, clone_info$clone_id, sep = "_")))
  clone_order <- as.character(clone_info$TCR_name)
  cell_keys <- paste(ones$BC, ones$clone_id, sep = "_")
  cells <- SeuratObject::Cells(ones)[cell_keys %in% clone_order]
  if (!length(cells)) stop("Figure 5b: no saved cells match the selected tested clones.")
  object <- subset(ones, cells = cells)
  original_clone_id <- as.character(object$clone_id)
  names(original_clone_id) <- colnames(object)
  object$clone_id <- paste(object$BC, object$clone_id, sep = "_")

  candidate_rows <- valid |>
    dplyr::filter(!is.na(HLA), !is.na(peptide)) |>
    dplyr::transmute(pmhc = paste(HLA, peptide, sep = "_")) |>
    dplyr::distinct() |>
    dplyr::pull(pmhc)
  # Staining display rule: any raw positive record gives a
  # black frame, even if a conservative calibration label is unresolved.
  frames <- valid |>
    dplyr::filter(!is.na(TCR_name), !is.na(HLA), !is.na(peptide)) |>
    dplyr::group_by(TCR_name, HLA, peptide) |>
    dplyr::summarise(n_staining_records = dplyr::n(),
      positively_validated = any(
        tolower(trimws(as.character(Status))) == "yes", na.rm = TRUE),
      .groups = "drop") |>
    dplyr::transmute(clone_id = as.character(TCR_name),
      pMHC_classification = paste(HLA, peptide, sep = "_"),
      n_staining_records, positively_validated,
      frame_color = dplyr::if_else(positively_validated, "black", "green4")) |>
    dplyr::arrange(frame_color == "black")
  frames <- as.data.frame(frames, stringsAsFactors = FALSE)
  palettes <- list(
    BC = c(BC311 = "#0173B2", BC360 = "#029E73", BC388 = "#DE8F05", BC390 = "#CC78BC"),
    clone_id = c("#0173B2", "#DE8F05", "#029E73", "#CC78BC", "#56B4E9",
                 "#D55E00", "#949494", "#FBAFE4", "#CA9161"))
  # Colour anchors are raw counts 0, 4 and 10.
  heatmap <- ITRAP2::pmhc_heatmap(object = object, slot = "counts",
    clones = clone_order, clones_order = clone_order,
    highlight_pmhc.tcr = FALSE, highlight_column = "pMHC_classification",
    highlight_color = "black", lwd = 2, custom_annotations = "BC",
    show_legend_ann = c(FALSE, TRUE), stop_large_highlighting = FALSE,
    hm_breaks = c(0, 4, 10), hm_palette = c("blue", "white", "red"),
    show_row_names = TRUE, pmhc_subset = candidate_rows,
    clean_mat = FALSE, verbose = FALSE)
  matrix <- heatmap@matrix
  heatmap@heatmap_param$use_raster <- TRUE
  heatmap@heatmap_param$raster_quality <- 4
  # Use the same native PNG rasterizer with Cairo for display-free compute jobs.
  heatmap@heatmap_param$raster_device <- "png"
  heatmap@heatmap_param$raster_device_param <- list(type = "cairo")

  ann <- object@meta.data[colnames(matrix), c("clone_id", "BC"), drop = FALSE]
  ann[] <- lapply(ann, as.character)
  plotted_clone_order <- unique(ann$clone_id)
  clone_colours <- stats::setNames(rep(palettes$clone_id, length.out = length(plotted_clone_order)),
                                  plotted_clone_order)
  missing_donors <- setdiff(unique(ann$BC), names(palettes$BC))
  if (length(missing_donors)) stop("Figure 5b: no fixed donor colour for ", paste(missing_donors, collapse = ", "))
  donor_order <- names(palettes$BC)[names(palettes$BC) %in% ann$BC]
  ann$clone_id <- factor(ann$clone_id, levels = plotted_clone_order)
  ann$BC <- factor(ann$BC, levels = donor_order)
  heatmap@top_annotation <- ComplexHeatmap::HeatmapAnnotation(df = ann,
    col = list(clone_id = clone_colours, BC = palettes$BC),
    annotation_label = c("Clone", "Donor"), annotation_name_gp = grid::gpar(fontsize = 9),
    annotation_legend_param = list(BC = list(title = "Donor", at = donor_order, labels = donor_order)),
    show_legend = c(FALSE, TRUE), simple_anno_size = grid::unit(3, "mm"), gap = grid::unit(1, "mm"))

  # Match frames to the displayed row/GEM order; mark absent pairs drawn=FALSE.
  clone_columns <- split(seq_len(ncol(matrix)), as.character(ann$clone_id))
  frames$frame_order <- seq_len(nrow(frames))
  frames$row_order <- match(frames$pMHC_classification, rownames(matrix))
  frames$first_column <- vapply(frames$clone_id, function(cl) {
    z <- clone_columns[[cl]]; if (length(z)) min(z) else NA_integer_
  }, integer(1))
  frames$last_column <- vapply(frames$clone_id, function(cl) {
    z <- clone_columns[[cl]]; if (length(z)) max(z) else NA_integer_
  }, integer(1))
  frames$drawn <- !is.na(frames$row_order) & !is.na(frames$first_column)
  frames$x_center_npc <- ((frames$first_column + frames$last_column) / 2 - .5) / ncol(matrix)
  frames$y_center_npc <- 1 - (frames$row_order - .5) / nrow(matrix)
  frames$width_npc <- (frames$last_column - frames$first_column + 1) / ncol(matrix)
  frames$height_npc <- 1 / nrow(matrix)
  draw <- function() {
    legend <- ComplexHeatmap::Legend(title = "Validation",
      labels = c("Stained", "Positively validated"), type = "points", pch = 0,
      legend_gp = grid::gpar(col = c("darkgreen", "black"), lwd = 2))
    drawn <- ComplexHeatmap::draw(heatmap, annotation_legend_list = list(legend))
    stopifnot(identical(as.integer(unlist(ComplexHeatmap::row_order(drawn, name = "pmhc_tcr_hmap"))),
                       seq_len(nrow(matrix))),
      identical(as.integer(unlist(ComplexHeatmap::column_order(drawn, name = "pmhc_tcr_hmap"))),
                seq_len(ncol(matrix))))
    ComplexHeatmap::decorate_heatmap_body("pmhc_tcr_hmap", {
      for (i in which(frames$drawn)) {
        grid::grid.rect(name = paste0("validation_frame_", i),
          x = frames$x_center_npc[i], y = frames$y_center_npc[i],
          width = frames$width_npc[i], height = frames$height_npc[i],
          gp = grid::gpar(col = frames$frame_color[i], lwd = 2, fill = NA))
      }
    })
    invisible(drawn)
  }

  pmhc_to_barcode <- stats::setNames(as.character(ones@misc$pmhc$Barcode),
                                    as.character(ones@misc$pmhc$pmhc))
  stopifnot(!anyDuplicated(ones@misc$pmhc$pmhc), !anyNA(pmhc_to_barcode[rownames(matrix)]))
  direct <- as.matrix(SeuratObject::GetAssayData(ones, assay = "pMHC", layer = "counts")[
    unname(pmhc_to_barcode[rownames(matrix)]), colnames(matrix), drop = FALSE])
  stopifnot(identical(as.vector(matrix), as.vector(direct)))
  columns <- data.frame(column_order = seq_len(ncol(matrix)), GEM = colnames(matrix),
    input_column_order = match(colnames(matrix), colnames(ones)),
    donor = as.character(ann$BC), clone_id = as.character(ann$clone_id),
    original_clone_id = unname(original_clone_id[colnames(matrix)]),
    clone_order = match(as.character(ann$clone_id), plotted_clone_order),
    clone_colour = unname(clone_colours[as.character(ann$clone_id)]),
    donor_colour = unname(palettes$BC[as.character(ann$BC)]), stringsAsFactors = FALSE)
  clone_info$clone_order <- match(clone_info$TCR_name, plotted_clone_order)
  clone_info$displayed_GEMs <- vapply(clone_info$TCR_name, function(cl) length(clone_columns[[cl]]), integer(1))
  rows <- data.frame(row_order = seq_len(nrow(matrix)), pmhc = rownames(matrix),
    Barcode = unname(pmhc_to_barcode[rownames(matrix)]), stringsAsFactors = FALSE)
  values <- data.frame(row_order = rep(seq_len(nrow(matrix)), times = ncol(matrix)),
    column_order = rep(seq_len(ncol(matrix)), each = nrow(matrix)),
    pmhc = rep(rownames(matrix), times = ncol(matrix)),
    GEM = rep(colnames(matrix), each = nrow(matrix)),
    raw_UMI_count = as.vector(matrix), stringsAsFactors = FALSE)
  values$Barcode <- rows$Barcode[values$row_order]
  values$clone_id <- columns$clone_id[values$column_order]
  tables <- list(Figure5b_heatmap_values = values, Figure5b_row_order = rows,
    Figure5b_GEM_order = columns, Figure5b_clone_order = clone_info,
    Figure5b_validation_frames = frames,
    Figure5b_colour_breaks = data.frame(value = c(0, 4, 10), colour = c("blue", "white", "red")))
  descriptions <- c(
    Figure5b_heatmap_values = "Unrounded saved raw pMHC UMI values in actual heatmap row/GEM order; no clipping or normalization.",
    Figure5b_row_order = "Actual top-to-bottom candidate pMHC rows, following the installed helper's assay/annotation order.",
    Figure5b_GEM_order = "Actual left-to-right GEM order and donor-qualified clone/colour annotations.",
    Figure5b_clone_order = "Selected post-overlap tested clones sorted by donor, descending stored size and clone ID; displayed cell counts retained separately.",
    Figure5b_validation_frames = "One frame per tested pair; any positive replicate gives black, all other statuses green4. Exact geometry and skipped-pair indicators retained.",
    Figure5b_colour_breaks = "Source raw-count colour anchors; automatic legend tick marks may differ from these interpolation anchors.")
  list(heatmap = heatmap, draw = draw, matrix = matrix, frames = frames,
    clone_info = clone_info, tables = tables, descriptions = descriptions,
    panels = stats::setNames(rep("b", length(tables)), names(tables)),
    notes = c(
      "Figure5b displays tested pairs overlapping the stored eligible ITRAP2 assignments.",
      "The any-positive-replicate black-frame rule is display-specific and separate from the conservative resolved status used for calibration/scatter panels.",
      "Raw UMI colour anchors are 0/4/10; auto legend ticks can be 0/5/10. Values are not clipped in the source table.",
      "Clone colours repeat every nine displayed clones; donor colours are fixed. Native raster quality 4 affects only rendering, not source values or vector frames."))
}

# F2 threshold profiles and delta/structural-confidence plots.
fig5_make_panels_cd <- function(knock_in, valid, struct_variable = "af_confidence",
                               recall_weight = 2, min_retained_fraction = .2) {
  stopifnot(struct_variable == "af_confidence", recall_weight == 2,
    min_retained_fraction >= 0, min_retained_fraction <= 1,
    all(c("TCR_pMHC", "Status", struct_variable) %in% names(valid)))
  metrics <- c("pMHC_pvalues", "pMHC_deltas", "pMHC_scaled_umis", "clone_size",
               "pMHC_wclone_pvalues", struct_variable)
  stopifnot(all(c("TCR_pMHC", "BC", "clone_id", "pMHC_classification",
                 setdiff(metrics, struct_variable)) %in% names(knock_in)))
  staining_pairs <- valid |>
    dplyr::mutate(status_clean = dplyr::case_when(
      tolower(trimws(as.character(Status))) == "yes" ~ "yes",
      tolower(trimws(as.character(Status))) == "no" ~ "no",
      tolower(trimws(as.character(Status))) == "unresolved" ~ "Unresolved",
      TRUE ~ NA_character_)) |>
    dplyr::filter(!is.na(status_clean)) |>
    dplyr::group_by(TCR_pMHC) |>
    dplyr::summarise(Status = dplyr::case_when(
      any(status_clean == "yes") & any(status_clean == "no") ~ "Unresolved",
      any(status_clean == "yes") ~ "yes",
      any(status_clean == "Unresolved") ~ "Unresolved", TRUE ~ "no"),
      n_staining_records = dplyr::n(),
      !!struct_variable := {
        values <- suppressWarnings(as.numeric(.data[[struct_variable]]))
        if (all(is.na(values))) NA_real_ else max(values, na.rm = TRUE)
      }, .groups = "drop")
  calibration_dat <- knock_in |>
    dplyr::inner_join(staining_pairs, by = "TCR_pMHC") |>
    dplyr::distinct(TCR_pMHC, .keep_all = TRUE) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(metrics),
      ~ suppressWarnings(as.numeric(.x))),
      status = factor(Status, levels = c("no", "Unresolved", "yes")),
      status_yes = status == "yes", status_no = status == "no",
      status_unresolved = status == "Unresolved") |>
    dplyr::filter(!is.na(status))
  directions <- stats::setNames(c("low", "high", "high", "high", "low", "high"), metrics)
  labels <- stats::setNames(c("Permutation p-value", "pMHC delta", "Scaled pMHC UMIs",
    "Clone size", "Within-clone p-value", "AlphaFold confidence"), metrics)
  score_name <- paste0("F", recall_weight)
  # Each metric uses finite values and inclusive thresholds. Unresolved pairs
  # contribute to the grid and retained fraction, but not TP, FP or recall.
  profiles <- dplyr::bind_rows(lapply(metrics, function(metric) {
    d <- calibration_dat[is.finite(calibration_dat[[metric]]), , drop = FALSE]
    dplyr::bind_rows(lapply(sort(unique(d[[metric]])), function(cutoff) {
      selected <- if (directions[[metric]] == "low") d[[metric]] <= cutoff else d[[metric]] >= cutoff
      tp <- sum(selected & d$status_yes); fp <- sum(selected & d$status_no)
      tn <- sum(!selected & d$status_no); fn <- sum(!selected & d$status_yes)
      precision <- if (tp + fp > 0) tp/(tp + fp) else NA_real_
      sensitivity <- if (sum(d$status_yes) > 0) tp/sum(d$status_yes) else NA_real_
      f <- if (is.na(precision) || is.na(sensitivity) || precision + sensitivity == 0)
        NA_real_ else (1 + recall_weight^2)*precision*sensitivity/(recall_weight^2*precision+sensitivity)
      tibble::tibble(metric = metric, direction = directions[[metric]], cutoff = cutoff,
        n = nrow(d), n_selected = sum(selected), selection_rate = sum(selected)/nrow(d),
        true_positives = tp, false_positives = fp, true_negatives = tn,
        sensitivity = sensitivity, specificity = if (sum(d$status_no) > 0) tn/sum(d$status_no) else NA_real_,
        precision = precision, !!score_name := f,
        unresolved_retained = sum(selected & d$status_unresolved),
        unresolved_retention_rate = if (sum(d$status_unresolved) > 0)
          sum(selected & d$status_unresolved)/sum(d$status_unresolved) else NA_real_,
        false_negatives = fn, n_yes = sum(d$status_yes), n_no = sum(d$status_no),
        n_unresolved = sum(d$status_unresolved), n_excluded_nonfinite = nrow(calibration_dat)-nrow(d),
        eligible_for_optimization = sum(selected)/nrow(d) >= min_retained_fraction)
    }))
  }))
  # Break F2 ties with the first maximum in ascending cutoff order.
  cutoffs <- profiles |>
    dplyr::filter(eligible_for_optimization) |>
    dplyr::group_by(metric) |>
    dplyr::slice_max(.data[[score_name]], n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(dplyr::desc(.data[[score_name]]), dplyr::desc(precision), dplyr::desc(sensitivity))
  stopifnot(nrow(cutoffs) == length(metrics), !anyDuplicated(cutoffs$metric))
  p_metrics <- c("pMHC_pvalues", "pMHC_wclone_pvalues")
  # Add 1e-6 only when drawing p-values; threshold calculations use the raw values.
  p_pseudocount <- 1e-6
  plot_x <- function(metric, cutoff) ifelse(metric %in% p_metrics,
    -log10(cutoff + p_pseudocount), cutoff)
  plot_data <- profiles |>
    dplyr::mutate(metric_label = unname(labels[metric]), plot_cutoff = plot_x(metric, cutoff)) |>
    tidyr::pivot_longer(cols = dplyr::all_of(c("precision", "sensitivity", score_name)),
      names_to = "performance_metric", values_to = "performance") |>
    dplyr::mutate(performance_metric = dplyr::recode(performance_metric,
      precision = "Precision (PPV)", sensitivity = "Sensitivity", F2 = "F2 score"))
  cutoffs$plot_cutoff <- plot_x(cutoffs$metric, cutoffs$cutoff)
  cutoffs$cutoff_label <- vapply(seq_len(nrow(cutoffs)), function(i) {
    x <- cutoffs$cutoff[i]
    if (!cutoffs$metric[i] %in% p_metrics) return(formatC(x, format = "g", digits = 4))
    if (x == 0) return("0")
    if (x >= .001) formatC(x, format = "f", digits = 3, drop0trailing = TRUE)
      else formatC(x, format = "e", digits = 1)
  }, character(1))
  colours <- c("Precision (PPV)" = "#0072B2", "Sensitivity" = "#D55E00", "F2 score" = "#009E73")
  # All six metrics are calibrated; the manuscript shows these five only.
  plot_order <- c("pMHC_pvalues", "pMHC_deltas", "pMHC_scaled_umis", "pMHC_wclone_pvalues", struct_variable)
  make_panel <- function(metric) {
    d <- plot_data[plot_data$metric == metric, , drop = FALSE]
    best <- cutoffs[cutoffs$metric == metric, , drop = FALSE]
    p <- ggplot2::ggplot(d, ggplot2::aes(plot_cutoff, performance,
      colour = performance_metric, group = performance_metric)) +
      ggplot2::geom_line(linewidth = .6, alpha = .75) +
      ggplot2::geom_point(ggplot2::aes(size = n_selected), alpha = .8) +
      ggplot2::geom_vline(data = best, ggplot2::aes(xintercept = plot_cutoff),
        linetype = "dashed", linewidth = .65, colour = "black") +
      ggplot2::geom_segment(data = best, ggplot2::aes(x = plot_cutoff, xend = plot_cutoff,
        y = 0, yend = .035), inherit.aes = FALSE, linewidth = .7) +
      ggplot2::geom_text(data = best, ggplot2::aes(x = plot_cutoff, y = .045,
        label = cutoff_label), inherit.aes = FALSE, size = 3, vjust = 0) +
      ggplot2::scale_colour_manual(values = colours, name = NULL) +
      ggplot2::scale_size_area(max_size = 5, name = "Pairs retained") +
      ggplot2::scale_y_continuous(labels = scales::percent_format()) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(title = labels[[metric]], x = if (metric %in% p_metrics) "p-value" else labels[[metric]], y = "Performance") +
      ggplot2::theme_classic() + ggplot2::theme(plot.title = ggplot2::element_text(size = 10, face = "bold"),
        axis.title.x = ggplot2::element_text(size = 9))
    if (metric %in% p_metrics) p <- p + ggplot2::scale_x_continuous(
      breaks = -log10(c(.5, .1, .05, .001, .00001, 0) + p_pseudocount),
      labels = c("0.5", "0.1", "0.05", "0.001", "1e-5", "0"))
    p
  }
  c_panels <- stats::setNames(lapply(plot_order, make_panel), plot_order)
  panel_c <- patchwork::wrap_plots(c_panels, ncol = 1, guides = "collect") &
    ggplot2::theme(legend.position = "right")
  delta_cutoff <- cutoffs$cutoff[cutoffs$metric == "pMHC_deltas"]
  af_cutoff <- cutoffs$cutoff[cutoffs$metric == struct_variable]
  d_data <- calibration_dat |>
    dplyr::filter(is.finite(pMHC_deltas), is.finite(.data[[struct_variable]])) |>
    dplyr::group_by(BC, pMHC_classification) |>
    dplyr::mutate(pmhc_clone_index = dplyr::dense_rank(as.character(clone_id)),
      pair_label = dplyr::if_else(pmhc_clone_index == 1L, as.character(pMHC_classification),
        paste0(pMHC_classification, "_", pmhc_clone_index))) |>
    dplyr::ungroup() |>
    dplyr::mutate(status_label = factor(as.character(status), levels = c("no", "Unresolved", "yes")))
  # Show the full delta range for each donor.
  panel_d <- ggplot2::ggplot(d_data, ggplot2::aes(x = pMHC_deltas,
    y = .data[[struct_variable]], colour = status_label)) +
    ggplot2::geom_point(size = 3, alpha = .85) +
    ggrepel::geom_text_repel(ggplot2::aes(label = pair_label), show.legend = FALSE,
      size = 2, max.overlaps = Inf, box.padding = .35, point.padding = .2, seed = 1) +
    ggplot2::geom_vline(xintercept = delta_cutoff, linetype = "dotted", linewidth = .8) +
    ggplot2::geom_hline(yintercept = af_cutoff, linetype = "dotted", linewidth = .8) +
    ggplot2::facet_wrap(ggplot2::vars(BC), ncol = 2) +
    ggplot2::scale_colour_manual(values = c(no = "grey65", Unresolved = "#7B3294", yes = "#E66101"),
      name = "Staining status", drop = FALSE) +
    ggplot2::labs(x = "pMHC delta", y = "AlphaFold confidence",
      subtitle = "Dotted lines: F2-optimal single-metric cutoffs") +
    ggplot2::theme_classic() + ggplot2::theme(legend.position = "bottom")
  settings <- list(structural_metric = struct_variable, F_beta = recall_weight,
    minimum_retained_fraction = min_retained_fraction, metrics_calibrated = metrics,
    metrics_displayed = plot_order, pvalue_plot_pseudocount = p_pseudocount,
    pvalue_display_transform = "-log10(p + 1e-6); raw p-values determine thresholds and labels",
    pvalue_comparison = "<=", other_metric_comparison = ">=",
    cutoff_grid = "ascending unique observed finite scores, including Unresolved pairs",
    tie_rule = "first maximum F2 in ascending cutoff order",
    finite_cohort = "separate finite-score cohort per metric",
    unresolved_role = "included in cutoff grid/selection rate, excluded from TP/FP/FN and performance denominators",
    structural_replicates = "maximum available score per TCR_pMHC",
    contradictory_yes_no = "Unresolved", yes_plus_unresolved = "yes", no_plus_unresolved = "Unresolved",
    optimization_validation = "descriptive on the same tested cohort; no independent holdout",
    d_selection = "finite delta and AF confidence; full delta range; no y cropping", text_repel_seed = 1L)
  list(c = panel_c, d = panel_d, c_panels = c_panels,
    staining_pairs = staining_pairs, calibration_dat = calibration_dat,
    profiles = profiles, cutoffs = cutoffs, plot_data_all_six_metrics = plot_data,
    c_plot_data = plot_data[plot_data$metric %in% plot_order, , drop = FALSE],
    d_plot_data = d_data, settings = settings,
    d_threshold_lines = data.frame(metric = c("pMHC_deltas", struct_variable),
      cutoff = c(delta_cutoff, af_cutoff)))
}
