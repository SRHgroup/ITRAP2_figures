# Functions used by Figure6.R. Source through the entry script.

# Validation cohorts and per-clone median smoothed signals.
fig6_prepare_data <- function(ones, summary_path, cohort_path, validation_path = NULL) {
  packages <- c("SeuratObject", "readr", "dplyr", "tidyr")
  stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
  stopifnot(inherits(ones, "Seurat"), file.exists(summary_path), file.exists(cohort_path))
  read_source <- function(path) readr::read_csv(path, na = "__MISSING__",
    col_types = readr::cols(.default = readr::col_character()), show_col_types = FALSE)
  summary_source <- read_source(summary_path)
  cohort_source <- read_source(cohort_path)
  expected_summary_columns <- c("full_tcr", "cdr1_alpha", "cdr2_alpha", "cdr3_alpha",
    "cdr1_beta", "cdr2_beta", "cdr3_beta", "clone_id", "Status", "pMHC_classification",
    "pMHC_deltas", "pMHC_scaled_umis", "pMHC_wclone_pvalues", "pMHC_pvalues",
    "af_confidence", "ipsae_d0dom", "donor", "HLA", "hla_match", "TCR_name")
  stopifnot(identical(names(summary_source), expected_summary_columns))
  summary_source$pair_id <- paste(summary_source$TCR_name, summary_source$pMHC_classification, sep = ":")
  cohort_source$pair_id <- paste(cohort_source$TCR_name, cohort_source$pMHC_classification, sep = ":")
  stopifnot(!anyDuplicated(summary_source$pair_id), !anyDuplicated(cohort_source$pair_id),
            setequal(summary_source$pair_id, cohort_source$pair_id),
            identical(summary_source$Status,
              cohort_source$Status[match(summary_source$pair_id, cohort_source$pair_id)]))
  if (any(!summary_source$Status %in% c("yes", "no", "Unresolved"))) {
    stop("Validation status must be yes/no/Unresolved; do not silently omit an unknown label.")
  }

  metadata <- ones@meta.data
  metrics <- c("pMHC_confidence", "pMHC_pvalues", "pMHC_wclone_pvalues",
               "pMHC_deltas", "pMHC_scaled_umis")
  required <- c("BC", "clone_id", "clone_size", "full_tcr", "pMHC_classification",
                "productive_alpha", "productive_beta", metrics)
  stopifnot(all(required %in% names(metadata)))
  scores <- SeuratObject::GetAssayData(ones, assay = "pMHC", layer = "scale.data")
  stopifnot(is.matrix(scores), identical(colnames(scores), rownames(metadata)),
            nrow(scores) == 100L, all(is.finite(scores)))
  annotation <- as.data.frame(ones@misc$pmhc, stringsAsFactors = FALSE)
  stopifnot(all(c("Barcode", "pmhc", "HLA") %in% names(annotation)),
            !anyDuplicated(annotation$Barcode), !anyDuplicated(annotation$pmhc),
            setequal(rownames(scores), annotation$Barcode))
  annotation <- annotation[match(rownames(scores), annotation$Barcode), , drop = FALSE]
  annotation$feature_index <- seq_len(nrow(annotation))
  rownames(annotation) <- NULL

  cell_table <- data.frame(
    GEM = rownames(metadata), input_column_index = seq_len(nrow(metadata)),
    donor = as.character(metadata$BC), clone_id = as.character(metadata$clone_id),
    stored_clone_size = as.numeric(metadata$clone_size),
    full_tcr = as.character(metadata$full_tcr), stringsAsFactors = FALSE)
  cell_table$clone_key <- ifelse(is.na(cell_table$donor) | is.na(cell_table$clone_id),
    NA_character_, paste(cell_table$donor, cell_table$clone_id, sep = "_"))
  all_clone_table <- cell_table |>
    dplyr::filter(!is.na(clone_key)) |>
    dplyr::group_by(clone_key, donor, clone_id) |>
    dplyr::summarise(
      n_GEMs = dplyr::n(), first_input_column = min(input_column_index),
      n_stored_clone_sizes = dplyr::n_distinct(stored_clone_size),
      stored_clone_size = dplyr::first(stored_clone_size),
      n_full_tcr = dplyr::n_distinct(full_tcr, na.rm = FALSE),
      full_tcr = dplyr::first(full_tcr), .groups = "drop")
  stopifnot(all(all_clone_table$n_stored_clone_sizes == 1L), all(all_clone_table$n_full_tcr == 1L))
  original_id_donors <- all_clone_table |>
    dplyr::group_by(clone_id) |>
    dplyr::summarise(n_donors = dplyr::n_distinct(donor),
      donor_names = paste(sort(unique(donor)), collapse = ";"),
      n_original_id_GEMs = sum(n_GEMs), .groups = "drop")
  collision_audit <- dplyr::filter(original_id_donors, n_donors > 1L)
  all_clone_table <- dplyr::left_join(all_clone_table, original_id_donors, by = "clone_id") |>
    dplyr::mutate(stored_metrics_pool_donors = n_donors > 1L)

  # Equivalent to the relevant extract_pairs fields, without irrelevant C-gene
  # annotations that create repeated rows. Conflicting metric sets are errors.
  reference <- metadata |>
    dplyr::filter(productive_beta & productive_alpha,
      !is.na(pMHC_classification), pMHC_classification != "Negative") |>
    dplyr::select(BC, clone_id, pMHC_classification, dplyr::all_of(metrics)) |>
    tidyr::separate_rows(dplyr::all_of(c("pMHC_classification", metrics)), sep = ":") |>
    dplyr::mutate(donor = as.character(BC), clone_id = as.character(clone_id),
      TCR_name = paste(donor, clone_id, sep = "_"),
      pair_id = paste(TCR_name, pMHC_classification, sep = ":")) |>
    dplyr::select(-BC) |>
    dplyr::distinct()
  if (anyDuplicated(reference$pair_id)) stop("Conflicting stored assignment metrics for a donor-qualified target.")
  for (column in metrics) {
    old <- reference[[column]]
    reference[[column]] <- suppressWarnings(as.numeric(old))
    if (any(!is.na(old) & is.na(reference[[column]]))) stop("Nonnumeric stored metric: ", column)
  }
  reference$feature_barcode <- annotation$Barcode[match(reference$pMHC_classification, annotation$pmhc)]
  if (anyNA(reference$feature_barcode)) stop("A reference assignment does not map uniquely to the measured panel.")

  validation <- summary_source |>
    dplyr::mutate(feature_barcode = annotation$Barcode[match(pMHC_classification, annotation$pmhc)],
                  pMHC_deltas = as.numeric(pMHC_deltas))
  if (anyNA(validation$feature_barcode)) stop("A stained pMHC is absent from the measured panel.")
  if (any(!validation$TCR_name %in% all_clone_table$clone_key)) stop("A stained TCR has no donor-qualified GEMs.")
  overlap <- match(validation$pair_id, reference$pair_id)
  shared <- !is.na(overlap)
  stopifnot(isTRUE(all.equal(validation$pMHC_deltas[shared], reference$pMHC_deltas[overlap[shared]],
                             tolerance = 0, check.attributes = FALSE)))

  # Input order is explicitly frozen for reproducible target-specific RNG streams.
  identities <- dplyr::bind_rows(
    dplyr::select(reference, pair_id, TCR_name, donor, clone_id, pMHC_classification, feature_barcode),
    dplyr::select(validation, pair_id, TCR_name, donor, clone_id, pMHC_classification, feature_barcode)) |>
    dplyr::distinct() |>
    dplyr::arrange(donor, TCR_name, pMHC_classification)
  stopifnot(!anyDuplicated(identities$pair_id))
  pairs <- identities |>
    dplyr::mutate(pair_index = dplyr::row_number(), clone_key = TCR_name,
      is_reference = pair_id %in% reference$pair_id,
      is_validation = pair_id %in% validation$pair_id) |>
    dplyr::left_join(dplyr::select(reference, pair_id, dplyr::all_of(metrics)), by = "pair_id") |>
    dplyr::left_join(dplyr::select(validation, pair_id, Status), by = "pair_id") |>
    dplyr::left_join(dplyr::select(all_clone_table, clone_key, n_GEMs, stored_clone_size,
      full_tcr, stored_metrics_pool_donors, n_donors, n_original_id_GEMs), by = "clone_key") |>
    dplyr::select(pair_index, pair_id, clone_key, feature_barcode, TCR_name, pMHC_classification,
      Status, is_reference, is_validation, pMHC_deltas, donor, clone_id, n_GEMs,
      stored_clone_size, full_tcr, stored_metrics_pool_donors, n_donors,
      n_original_id_GEMs, pMHC_confidence, pMHC_pvalues, pMHC_wclone_pvalues, pMHC_scaled_umis)
  stopifnot(!anyNA(pairs$n_GEMs), all(pairs$n_GEMs > 0L))
  clone_keys <- unique(pairs$clone_key)
  clone_table <- all_clone_table[match(clone_keys, all_clone_table$clone_key), , drop = FALSE]
  clone_table$matrix_column_index <- seq_len(nrow(clone_table))
  cell_counts <- dplyr::select(clone_table, clone_key, donor, clone_id, n_GEMs,
    stored_clone_size, n_original_id_GEMs, stored_metrics_pool_donors)
  cell_indices <- split(seq_len(nrow(cell_table)), cell_table$clone_key)
  pseudobulk <- vapply(clone_keys, function(clone_key) {
    cells <- cell_indices[[clone_key]]
    apply(scores[, cells, drop = FALSE], 1L, stats::median)
  }, numeric(nrow(scores)))
  rownames(pseudobulk) <- rownames(scores)
  colnames(pseudobulk) <- clone_keys
  stopifnot(all(is.finite(pseudobulk)), identical(colnames(pseudobulk), clone_table$clone_key),
            identical(rownames(pseudobulk), annotation$Barcode))
  cell_table$used_for_pseudobulk <- cell_table$clone_key %in% clone_keys
  collision_audit$represented_in_target_union <- collision_audit$clone_id %in% pairs$clone_id

  raw_status_audit <- NULL
  if (!is.null(validation_path)) {
    raw <- readr::read_csv(validation_path, show_col_types = FALSE, # Download this table from Zenodo: https://doi.org/10.5281/zenodo.24969090
      col_types = readr::cols(.default = readr::col_character()))
    stopifnot(all(c("staining_record_order", "TCR_name", "HLA", "peptide", "Status") %in% names(raw)))
    # Use staining records only; untested structural-score rows are not negatives.
    raw <- raw |>
      dplyr::filter(!is.na(staining_record_order)) |>
      dplyr::arrange(as.integer(staining_record_order)) |>
      dplyr::mutate(status_clean = tolower(trimws(Status))) |>
      dplyr::group_by(TCR_name, HLA, peptide) |>
      dplyr::summarise(Status = dplyr::case_when(
        any(status_clean == "yes", na.rm = TRUE) & any(status_clean == "no", na.rm = TRUE) ~ "Unresolved",
        any(status_clean == "yes", na.rm = TRUE) ~ "yes",
        any(status_clean == "unresolved", na.rm = TRUE) ~ "Unresolved",
        any(status_clean == "no", na.rm = TRUE) ~ "no", TRUE ~ NA_character_),
        n_staining_records = dplyr::n(), .groups = "drop") |>
      dplyr::mutate(pair_id = paste(TCR_name, paste(HLA, peptide, sep = "_"), sep = ":"))
    stopifnot(setequal(raw$pair_id, validation$pair_id),
      identical(raw$Status[match(validation$pair_id, raw$pair_id)], validation$Status))
    raw_status_audit <- raw
  }
  provenance_paths <- c(summary_path, cohort_path, validation_path)
  input_provenance <- data.frame(path = normalizePath(provenance_paths, mustWork = TRUE),
    md5 = unname(tools::md5sum(provenance_paths)), stringsAsFactors = FALSE)
  settings <- data.frame(
    setting = c("dataset", "layer", "aggregation", "features", "clone_unit", "reference_rule",
      "reference_confidence_filter", "reference_size_filter", "validation_cohort", "delta_source"),
    value = c("in-house", "scale.data", "median", as.character(nrow(scores)), "donor-qualified clone",
      "stored positive assignment and productive alpha+beta chains", "none", "none",
      "all stained pairs; unresolved retained explicitly", "frozen saved full-panel assignment metric; missing remains missing"),
    stringsAsFactors = FALSE)
  list(pairs = pairs, pseudobulk = pseudobulk,
    reference_pairs = pairs[pairs$is_reference, , drop = FALSE],
    validation_pairs = pairs[pairs$is_validation, , drop = FALSE],
    annotation = annotation, clone_table = clone_table, cell_counts = cell_counts,
    cell_table = cell_table, collision_audit = collision_audit,
    summary_source = summary_source, cohort_source = cohort_source,
    raw_status_audit = raw_status_audit, input_provenance = input_provenance, settings = settings)
}

# Sequential removal of background pMHCs for panels a and b.
fig6_make_legacy_inhouse_ab <- function(ones, rosner_fun = ITRAP2::rosnerTest2,
    pseudobulk_fun = ITRAP2::ClonePseudobulk,
    extract_pairs_fun = ITRAP2::extract_pairs, seed = 100L,
    legacy_scores_length = 100L) {
  stopifnot(inherits(ones, "Seurat"), is.function(rosner_fun),
    is.function(pseudobulk_fun), is.function(extract_pairs_fun),
    length(seed) == 1L, is.finite(seed), length(legacy_scores_length) == 1L,
    is.finite(legacy_scores_length), legacy_scores_length >= 0)
  # Only this formatting helper is absent from the installed Rosner namespace.
  # Record the package defaults in the returned settings.
  rosner <- rosner_fun
  environment(rosner) <- list2env(list(space = function(n) strrep(" ", n)),
                                parent = environment(rosner_fun))
  rng_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(rng_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)

  cols <- c("pMHC_classification", "pMHC_pvalues", "pMHC_wclone_pvalues",
    "clone_id", "clone_size", "pMHC_confidence", "junction_beta", "junction_alpha")
  pairs <- extract_pairs_fun(ones)
  stopifnot(all(cols %in% names(pairs)))
  pairs <- unique(as.data.frame(pairs[, cols], stringsAsFactors = FALSE))
  pairs$pMHC_confidence <- as.numeric(pairs$pMHC_confidence)
  pairs$clone_id <- as.character(pairs$clone_id)
  pairs$pMHC_classification <- as.character(pairs$pMHC_classification)
  # Record the high-confidence flag without applying it as a filter.
  high_confidence_clones <- unique(pairs$clone_id[which(pairs$pMHC_confidence > 1.5)])
  pairs$unused_confidence_selection <- pairs$clone_id %in% high_confidence_clones
  pairs$legacy_sequence_pair_key <- paste0(pairs$junction_beta, "_",
    pairs$junction_alpha, ":", pairs$pMHC_classification)
  baseline_unique_sequence_pairs <- length(unique(pairs$legacy_sequence_pair_key))

  # The helper uses median for dense scale.data; sparse inputs use the first GEM.
  ps <- pseudobulk_fun(object = ones, assay = "pMHC", slot = "scale.data")
  ps <- ps[, colnames(ps) %in% pairs$clone_id, drop = FALSE]
  labels <- stats::setNames(as.character(ones@misc$pmhc$pmhc),
                            as.character(ones@misc$pmhc$Barcode))
  stopifnot(!anyNA(labels[rownames(ps)]), ncol(ps) > 0L)
  rownames(ps) <- unname(labels[rownames(ps)])
  stopifnot(!anyDuplicated(rownames(ps)), !anyDuplicated(colnames(ps)))
  N <- nrow(ps)
  expected_by_clone <- split(pairs$pMHC_classification, pairs$clone_id)
  expected_by_clone <- lapply(expected_by_clone, unique)
  stopifnot(all(vapply(expected_by_clone[colnames(ps)], function(x)
    all(x %in% rownames(ps)), logical(1))))

  aggregate <- data.frame(dataset = "in_house", n_removed = 0:N,
    legacy_plot_x = seq_len(N + 1L), nominal_total_remaining = N - (0:N),
    r_pairs = numeric(N + 1L), wr_pairs = numeric(N + 1L),
    rosner_error = integer(N + 1L), first_detection_failure = integer(N + 1L),
    n_clones_evaluated = integer(N + 1L), n_successful_tests = integer(N + 1L),
    n_noop_explicit_removals = integer(N + 1L), stringsAsFactors = FALSE)
  aggregate$r_pairs[1] <- baseline_unique_sequence_pairs
  # The baseline is the saved full-panel assignment count, not a fresh test.
  aggregate$n_clones_evaluated[1] <- ncol(ps)
  iteration_rows <- vector("list", ncol(ps) * N)
  removal_rows <- vector("list", ncol(ps))
  outcome_rows <- vector("list", ncol(ps))
  record <- 0L
  for (ci in seq_len(ncol(ps))) {
    cl <- colnames(ps)[ci]
    scores_i <- ps[, cl]
    expected <- expected_by_clone[[cl]]
    background <- rownames(ps)[!rownames(ps) %in% expected]
    removal_order <- sample(background, length(background))
    removal_rows[[ci]] <- data.frame(dataset = "in_house", clone_id = cl,
      clone_processing_order = ci, removal_order = seq_along(removal_order),
      pmhc = removal_order, stringsAsFactors = FALSE)
    scores_i <- sort(scores_i, decreasing = FALSE)
    scores_i[scores_i < 0] <- 0
    stop_reason <- "no_failure_in_available_order"
    stop_iteration <- NA_integer_
    stop_error <- NA_character_
    last_effective_n <- length(scores_i)
    for (iteration in seq_along(removal_order)) {
      feature <- removal_order[iteration]
      removed_feature_present <- feature %in% names(scores_i)
      scores_i <- scores_i[names(scores_i) != feature]
      # k uses the feature count before zero-value preprocessing.
      n_before_preprocessing <- length(scores_i)
      nonzero_before <- sum(scores_i != 0)
      if (nonzero_before < 25 && legacy_scores_length > 25 && iteration == 1L) {
        scores_i <- scores_i[order(scores_i)[(length(scores_i) - 26):length(scores_i)]]
        zero_rule <- "first_step_keep_largest_27"
      } else if (legacy_scores_length > 25) {
        scores_i <- scores_i[scores_i != 0]
        zero_rule <- "drop_all_zeros"
      } else zero_rule <- "none_external_guard_false"
      last_effective_n <- length(scores_i)
      k <- length(expected) + 3L
      k_fail <- length(k) != 1L || !is.numeric(k) || !is.finite(k) ||
        k != round(k) || k < 1L || k > (n_before_preprocessing - 2L)
      while (k_fail) {
        k <- k - 1L
        k_fail <- length(k) != 1L || !is.numeric(k) || !is.finite(k) ||
          k != round(k) || k < 1L || k > (n_before_preprocessing - 2L)
        if (k == 1L) break
      }
      warnings <- character()
      fit <- tryCatch(withCallingHandlers(
        rosner(x = scores_i, k = k, alpha = .001,
          params = "remove_topx", remove_for_params = 2),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) e)
      is_error <- inherits(fit, "error")
      outliers <- passed <- right <- wrong <- expected_top <- character()
      first_failure <- FALSE
      helper_error <- if (is_error) conditionMessage(fit) else NA_character_
      if (!is_error) {
        potential <- sort(scores_i, decreasing = TRUE)[1:k]
        expected_top <- names(potential)[names(potential) %in% expected]
        # Check the top-k expected subset using positional outlier mapping.
        # An empty expected subset passes all() by definition.
        outliers <- names(potential)[fit$all.stats$Outlier]
        passed <- rownames(fit$all.stats)[fit$all.stats$P.Values < .05]
        right <- passed[passed %in% expected]
        wrong <- outliers[!outliers %in% expected]
        first_failure <- !all(expected_top %in% outliers)
      }
      ai <- iteration + 1L
      aggregate$n_clones_evaluated[ai] <- aggregate$n_clones_evaluated[ai] + 1L
      aggregate$n_noop_explicit_removals[ai] <- aggregate$n_noop_explicit_removals[ai] +
        as.integer(!removed_feature_present)
      if (is_error) {
        aggregate$rosner_error[ai] <- aggregate$rosner_error[ai] + 1L
      } else {
        aggregate$n_successful_tests[ai] <- aggregate$n_successful_tests[ai] + 1L
        aggregate$r_pairs[ai] <- aggregate$r_pairs[ai] + length(right)
        aggregate$wr_pairs[ai] <- aggregate$wr_pairs[ai] + length(wrong)
        aggregate$first_detection_failure[ai] <- aggregate$first_detection_failure[ai] + as.integer(first_failure)
      }
      record <- record + 1L
      iteration_rows[[record]] <- data.frame(dataset = "in_house", clone_id = cl,
        clone_processing_order = ci, n_removed = iteration,
        removed_pmhc = feature, removed_feature_present = removed_feature_present,
        nominal_total_remaining = N - iteration,
        nominal_nonspecific_remaining = length(background) - iteration,
        n_before_preprocessing = n_before_preprocessing,
        n_effective_features = length(scores_i),
        n_effective_nonspecific = sum(!names(scores_i) %in% expected),
        expected_feature_count = length(expected),
        expected_features_still_in_input = sum(expected %in% names(scores_i)),
        expected_features_in_top_k = if (is_error) NA_integer_ else length(expected_top),
        zero_rule = zero_rule, k = k, rosner_error = is_error,
        first_detection_failure = first_failure,
        detected_reference_pairs = if (is_error) NA_integer_ else length(right),
        new_outlier_pairs = if (is_error) NA_integer_ else length(wrong),
        expected_pmhcs = paste(expected, collapse = ":"),
        top_k_expected_pmhcs = if (is_error) NA_character_ else paste(expected_top, collapse = ":"),
        passed_pvalue_pmhcs = if (is_error) NA_character_ else paste(passed, collapse = ":"),
        outlier_pmhcs = if (is_error) NA_character_ else paste(outliers, collapse = ":"),
        error_message = helper_error,
        warning_message = if (length(warnings)) paste(unique(warnings), collapse = " | ") else NA_character_,
        stringsAsFactors = FALSE)
      if (is_error || first_failure) {
        stop_reason <- if (is_error) "rosner_error" else "first_detection_failure"
        stop_iteration <- iteration
        stop_error <- helper_error
        break
      }
    }
    outcome_rows[[ci]] <- data.frame(dataset = "in_house", clone_id = cl,
      clone_processing_order = ci, original_features = N,
      original_expected_features = length(expected),
      available_removal_steps = length(background), stop_reason = stop_reason,
      event_n_removed = stop_iteration,
      last_effective_features = last_effective_n,
      included_in_panel_a = stop_reason == "first_detection_failure" &&
        !is.na(stop_iteration) && stop_iteration > 2L,
      error_message = stop_error, stringsAsFactors = FALSE)
    if (ci %% 100L == 0L || ci == ncol(ps))
      message("In-house panels A/B: ", ci, "/", ncol(ps), " clones completed")
  }
  iterations <- do.call(rbind, iteration_rows[seq_len(record)])
  outcomes <- do.call(rbind, outcome_rows)
  removal_orders <- do.call(rbind, removal_rows)
  hist_input <- outcomes[outcomes$included_in_panel_a, , drop = FALSE]
  hist_input$event <- "False Negative"
  aggregate$n_clones_not_evaluated <- ncol(ps) - aggregate$n_clones_evaluated
  aggregate$n_successful_tests[1] <- NA_integer_
  aggregate$n_noop_explicit_removals[1] <- NA_integer_
  aggregate$baseline_saved_assignment_count <- aggregate$n_removed == 0L
  # Plot removal iterations, with the full-panel baseline at zero removals.
  a <- ggplot2::ggplot(hist_input, ggplot2::aes(x = event_n_removed, fill = event, colour = event)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(pmax(count, 1))),
      binwidth = 1, alpha = .5, position = "identity") +
    ggplot2::scale_y_log10() +
    ggplot2::scale_fill_manual(values = c("False Negative" = "blue", "Rosner Error" = "red")) +
    ggplot2::scale_colour_manual(values = c("False Negative" = "blue", "Rosner Error" = "red")) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "none") +
    ggplot2::labs(x = "# of non-specific pMHCs removed", y = "Counts", title = NULL) +
    ggplot2::xlim(0, N)
  b_input <- aggregate
  b_input$Metric <- "#detected pairs"
  b <- ggplot2::ggplot(b_input, ggplot2::aes(x = n_removed, y = r_pairs, fill = Metric)) +
    ggplot2::geom_col(width = .9, position = "identity", alpha = .8) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "none",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.text.x = ggplot2::element_text(size = 10, colour = "black", angle = 0,
        hjust = .5, vjust = 1, margin = ggplot2::margin(t = 5)),
      axis.title.x = ggplot2::element_text(size = 11, colour = "black", hjust = .5,
        margin = ggplot2::margin(t = 9)),
      plot.margin = ggplot2::margin(t = 8, r = 12, b = 12, l = 8)) +
    ggplot2::scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
      labels = c("0", "25", "50", "75", "100")) +
    ggplot2::scale_fill_manual(values = c("#detected pairs" = "blue")) +
    ggplot2::labs(x = "# of non-specific pMHCs removed", y = "# detected pairs", title = NULL) +
    ggplot2::coord_cartesian(xlim = c(0, N))
  built_a <- ggplot2::ggplot_build(a)$data[[1]]
  bins <- as.data.frame(built_a[, intersect(c("x", "xmin", "xmax", "count", "y"), names(built_a)), drop = FALSE])
  names(bins)[names(bins) == "y"] <- "display_log10_height_after_count_floor"
  bins$rendered <- is.finite(bins$xmin) & is.finite(bins$xmax) &
    is.finite(bins$display_log10_height_after_count_floor)
  bins$omission_reason <- ifelse(bins$rendered, NA_character_,
    "bin_boundary_outside_plot_x_limits")
  settings <- data.frame(parameter = c("seed", "RNGkind", "legacy_external_scores_length",
    "legacy_external_guard_gt25", "rosner_alpha", "rosner_params", "remove_for_params",
    "rosner_pval_dist_default", "pseudobulk_FUN_default", "original_features", "selected_clones",
    "selected_reference_rows", "baseline_unique_sequence_pairs", "confidence_filter_applied",
    "histogram_excluded_early_failures", "histogram_excluded_rosner_errors"),
    value = c(as.character(seed), "Mersenne-Twister/Inversion/Rejection",
      as.character(legacy_scores_length), as.character(legacy_scores_length > 25),
      "0.001", "remove_topx", "2", deparse(formals(rosner_fun)$pval_dist),
      deparse(formals(pseudobulk_fun)$FUN), as.character(N), as.character(ncol(ps)),
      as.character(nrow(pairs)), as.character(baseline_unique_sequence_pairs), "FALSE",
      as.character(sum(outcomes$stop_reason == "first_detection_failure" & !outcomes$included_in_panel_a)),
      as.character(sum(outcomes$stop_reason == "rosner_error"))), stringsAsFactors = FALSE)
  tables <- list(Figure6a_inhouse_first_failure_input = hist_input,
    Figure6a_inhouse_histogram_bins = bins,
    Figure6b_inhouse_detected_pairs = aggregate,
    Figure6ab_inhouse_clone_outcomes = outcomes,
    Figure6ab_inhouse_iteration_audit = iterations,
    Figure6ab_inhouse_removal_orders = removal_orders,
    Figure6ab_inhouse_reference_pairs = pairs,
    Figure6ab_inhouse_settings = settings)
  descriptions <- c(
    Figure6a_inhouse_first_failure_input = "Source-eligible first failures after more than two removal steps; helper errors excluded as in current source.",
    Figure6a_inhouse_histogram_bins = "Actual computed histogram bins/counts and log10 display heights, preserving the source count-floor of 1; rendered and omission_reason mark clipped boundary bins.",
    Figure6b_inhouse_detected_pairs = "Source raw detected-reference-pair totals and separate helper errors at each removal index; baseline aligned to zero.",
    Figure6ab_inhouse_clone_outcomes = "Every tested clone's first failure, helper error or no-observed-failure outcome, including cases omitted from histogram.",
    Figure6ab_inhouse_iteration_audit = "Every attempted step with nominal/effective remaining feature counts, no-op removals, top-k target restriction, detection and error details.",
    Figure6ab_inhouse_removal_orders = "One seeded random target-protected background-removal ordering per clone, including steps beyond its stopping point.",
    Figure6ab_inhouse_reference_pairs = "All extract_pairs assignments are used; confidence>1.5 is recorded but not applied.",
    Figure6ab_inhouse_settings = "Analysis parameters, preprocessing branch and omitted-event counts.")
  notes <- c(
    paste0("Seed ", seed, "; assumed external scores length ", legacy_scores_length,
      " controls only its >25 guard. Pseudobulk aggregation is median; Rosner default tail is t."),
    "Saved assignments define protected target pMHCs. The installed extract_pairs helper retains productive alpha/beta pairs; no biological validation labels or confidence filter enter panels a/b.",
    if (legacy_scores_length > 25)
      "Active external-scores>25 branch: first keep 27 large features when fewer than 25 are nonzero, then drop zeros. Some later nominal removals are no-ops; nominal total remaining and actual effective n are exported separately."
    else
      "Active external-scores<=25 branch: the source zero-handling guard is FALSE, so zeros are retained and only the sampled non-target feature is removed each step. The alternative keep-27/drop-zero branch remains inactive; nominal and effective feature counts are both exported.",
    "The source caps k using pre-processing n and stops at the first missing top-k expected outlier or Rosner error. Expected assignments outside the current top-k are not part of its stop check; the other expected assignments do not enter this stop check.",
    "Panel a counts first-failure clones, not all missed pairs. It omits failure at removal 1/2 and all Rosner errors, as the current source does; all omitted outcomes remain in the tables.",
    "Panel b sums expected features with raw helper P.Values<0.05 only while each clone is still evaluated. Its baseline is the number of unique stored beta/alpha/target sequence keys. The error/censoring counts are separate; this is not a full-panel biological accuracy curve.",
    paste0("Histogram rendering omits ", sum(!bins$rendered), " boundary bins containing ",
      sum(bins$count[!bins$rendered]), " observed failure events; these bins remain in the source table with rendered=FALSE and an omission reason."),
    "Panel b presentation uses width 0.9 identity columns, explicit 0/25/50/75/100 ticks and axis margins to avoid overlap; all source counts and x positions are unchanged.",
    "Both x axes show removal iterations. Panel b starts with the full-panel baseline at n_removed=0.",
    "The same helper may flag outliers using alpha 0.001 while panel-b counts use P.Values<0.05. These source criteria are preserved and are not interchangeable.",
    "These panels use the in-house dataset.")
  list(a = a, b = b, tables = tables, descriptions = descriptions,
    panels = stats::setNames(c("a", "a", "b", rep("a/b", 5)), names(tables)),
    notes = notes, pseudobulk = ps, outcomes = outcomes, iterations = iterations,
    aggregate = aggregate, settings = settings)
}

# Rosner outlier membership for a sampled pMHC panel.
fig6_make_subset_engine <- function(kmax = 10L, rosner_alpha = .001,
                                    remove_for_params = 2L, p_digits = 3L,
                                    zero_handling = c("keep_panel", "itrap2")) {
  zero_handling <- match.arg(zero_handling)
  # Membership depends on the Rosner alpha; p_digits does not affect the call.
  stopifnot(length(kmax) == 1L, is.finite(kmax), kmax >= 1, kmax == as.integer(kmax),
    length(rosner_alpha) == 1L, is.finite(rosner_alpha), rosner_alpha > 0, rosner_alpha < 1,
    identical(as.integer(remove_for_params), 2L))
  cache <- new.env(parent = emptyenv())
  critical_values <- function(n, k) {
    key <- as.character(n)
    if (!exists(key, cache, inherits = FALSE)) {
      l <- seq_len(k) - 1L
      tcrit <- stats::qt(1 - (rosner_alpha/2)/(n-l), df = n-l-2)
      assign(key, tcrit*(n-l-1)/sqrt((n-l-2+tcrit^2)*(n-l)), cache)
    }
    get(key, cache, inherits = FALSE)
  }
  engine <- function(scores, target, details = FALSE) {
    stopifnot(is.numeric(scores), !is.null(names(scores)), !anyDuplicated(names(scores)),
      length(target) == 1L, !is.na(target), target %in% names(scores))
    result <- list(status = "unsupported_nonfinite_input", supported = FALSE,
      rosner_alpha = rosner_alpha, n_panel = length(scores), n_effective = NA_integer_,
      n_nonzero = NA_integer_, k = NA_integer_, k_clamped = NA, calibration_warning = NA,
      background_mean = NA_real_, background_sd = NA_real_, background_sd_zero = NA,
      target_score = unname(scores[target]), target_selected = NA, detected = NA,
      n_outliers = NA_integer_, n_selected = NA_integer_, p_mapping_ambiguous = NA)
    if (!all(is.finite(scores))) return(result)
    x <- sort(scores, decreasing = FALSE)
    x[x < 0] <- 0
    if (zero_handling == "itrap2" && length(x) > 25L) {
      # Optional ITRAP2 preprocessing mode, including the top-27 feature rule.
      if (sum(x != 0) < 25L) x <- x[order(x)[(length(x)-26L):length(x)]]
      else x <- x[x != 0]
    }
    n <- length(x)
    result$n_effective <- n
    result$n_nonzero <- sum(x != 0)
    result$target_score <- if (target %in% names(x)) unname(x[target]) else NA_real_
    if (n < 3L) { result$status <- "unsupported_panel_size"; return(result) }
    k <- min(as.integer(kmax), n-2L)
    result$k <- k; result$k_clamped <- k < kmax
    result$calibration_warning <- k > 10L || k > floor(n/2) ||
      ((rosner_alpha > .01 && ((n >= 15L && n < 25L && k > 2L) || (n < 15L && k > 1L))) ||
         (rosner_alpha <= .01 && n < 15L && k > 1L))
    result$supported <- TRUE
    result$target_selected <- FALSE; result$detected <- FALSE
    result$p_mapping_ambiguous <- FALSE
    # remove_topx2 omits one largest score,
    # except n<=3, where all scores estimate the background mean and SD.
    bg <- if (n <= remove_for_params + 1L) x else x[seq_len(n-(remove_for_params-1L))]
    mu <- mean(bg); sigma <- stats::sd(bg)
    result$background_mean <- mu; result$background_sd <- sigma
    result$background_sd_zero <- sigma == 0
    values <- x[order(x, decreasing = TRUE)[seq_len(k)]]
    R <- abs(values-mu)/sigma
    lambda <- critical_values(n, k)
    flagged <- R > lambda; flagged[is.na(flagged)] <- FALSE
    if (any(flagged)) flagged[seq_len(max(which(flagged)))] <- TRUE
    result$n_outliers <- sum(flagged)
    if (details) result$details <- list(scores = x,
      candidates = data.frame(feature = names(values), Value = unname(values),
        R = as.numeric(R), lambda = lambda, Outlier = flagged),
      assigned = data.frame(feature = character()))
    if (!any(flagged)) {
      result$n_selected <- 0L
      result$status <- if (sigma == 0) "degenerate_no_outliers" else "no_outliers"
      return(result)
    }
    # Match assign_pmhc's score-gap rule, which retains every boundary tie.
    selected <- x[x >= min(values[flagged])]
    result$n_selected <- length(selected)
    result$target_selected <- target %in% names(selected)
    result$detected <- result$target_selected
    # Record p-vector length mismatches separately from the alpha-based decision.
    result$p_mapping_ambiguous <- length(selected) != sum(flagged)
    if (details) result$details$assigned <- data.frame(feature = names(selected))
    result$status <- if (result$target_selected) {
      if (sigma == 0) "selected_zero_background_sd" else "selected"
    } else if (!target %in% names(x)) "target_removed_preprocessing" else "target_not_outlier"
    result
  }
  attr(engine, "settings") <- list(component = "controlled Rosner assignment on frozen median scale.data",
    zero_handling = zero_handling, negative_handling = "clip to zero after ascending sort",
    kmax = kmax, k_rule = "min(kmax,n_effective-2)", computational_minimum_n = 3L,
    rosner_alpha = rosner_alpha, params = "remove_topx", remove_for_params = remove_for_params,
    actual_removed_for_background = 1L,
    decision = "target belongs to score-gap selected set after Rosner Outlier decision",
    additional_pvalue_filter = "none; derived p-values, rounding and BH not computed",
    warning_interpretation = "namespace sample-size/k warnings retained; not demonstrated nominal error control",
    zero_sd_interpretation = "literal Inf/NaN-statistic behavior retained and separately flagged",
    tied_mapping = "all boundary ties retained; p-vector length diagnostic does not alter selected membership")
  engine
}

# Target-preserving compositions with nested panel sizes.
fig6_run_subsampling <- function(pairs, pseudobulk, engine,
    panel_sizes = c(3L,5L,8L,10L,12L,15L,20L,25L,30L,40L,50L,75L,100L),
    repetitions = 200L, seed = 61001L, progress_every = 100L) {
  stopifnot(repetitions >= 2L, !anyDuplicated(pairs$pair_id),
    all(pairs$clone_key %in% colnames(pseudobulk)),
    all(pairs$feature_barcode %in% rownames(pseudobulk)))
  N <- nrow(pseudobulk)
  panel_sizes <- sort(unique(as.integer(panel_sizes)))
  stopifnot(all(panel_sizes >= 3L & panel_sizes <= N), max(panel_sizes) == N)
  old_kind <- RNGkind(); had_seed <- exists('.Random.seed', envir=.GlobalEnv, inherits=FALSE)
  if(had_seed) old_seed <- get('.Random.seed', envir=.GlobalEnv)
  on.exit({do.call(RNGkind, as.list(old_kind));
    if(had_seed) assign('.Random.seed',old_seed,envir=.GlobalEnv)
    else if(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv)},add=TRUE)
  RNGkind('Mersenne-Twister','Inversion','Rejection')
  probs <- baselines <- problems <- vector('list',nrow(pairs))
  validation_draws <- vector('list',sum(pairs$is_validation)); vi <- 0L
  start <- Sys.time()
  for (i in seq_len(nrow(pairs))) {
    pair <- pairs[i,]; v <- pseudobulk[,pair$clone_key]; target <- pair$feature_barcode
    ti <- match(target,names(v)); others <- setdiff(seq_len(N),ti)
    pair_seed <- as.integer(seed + pair$pair_index * 1009L)
    set.seed(pair_seed)
    full <- engine(v,target)
    baselines[[i]] <- cbind(data.frame(pair_id=pair$pair_id), as.data.frame(full))
    nr <- repetitions*length(panel_sizes)
    mat <- matrix(NA_real_,nrow=nr,ncol=10L)
    colnames(mat) <- c('replicate','panel_size','supported','selected','detected',
      'n_effective','k','calibration_warning','background_sd_zero','p_mapping_ambiguous')
    status <- character(nr); z <- 0L
    for(b in seq_len(repetitions)) {
      ordering <- sample(others,length(others),replace=FALSE)
      for(m in panel_sizes) {
        z <- z+1L
        ans <- if(m==N) full else engine(v[sort(c(ti,ordering[seq_len(m-1L)]))],target)
        mat[z,] <- c(b,m,ans$supported,ans$target_selected,ans$detected,
          ans$n_effective,ans$k,ans$calibration_warning,ans$background_sd_zero,ans$p_mapping_ambiguous)
        status[z] <- ans$status
      }
    }
    records <- as.data.frame(mat)
    records$rosner_alpha <- full$rosner_alpha
    records$status <- status
    for(nm in c('supported','selected','detected','calibration_warning','background_sd_zero','p_mapping_ambiguous')) {
      records[[nm]] <- as.logical(records[[nm]])
    }
    for(nm in c('replicate','panel_size','n_effective','k')) records[[nm]] <- as.integer(records[[nm]])
    summaries <- lapply(panel_sizes,function(m) {
      x <- records[records$panel_size==m,]
      ns <- sum(x$supported); nu <- nrow(x)-ns
      hits <- sum(x$detected %in% TRUE)
      probability <- if(nu==0L) hits/nrow(x) else NA_real_
      pv <- if(ns>0L) hits/ns else NA_real_
      exact_full <- m==N
      se <- if(exact_full && nu==0L) 0 else if(is.finite(probability)) sqrt(probability*(1-probability)/nrow(x)) else NA_real_
      if(is.finite(probability)) {
        if(exact_full) {lo<-hi<-probability} else {
          zz<-qnorm(.975);den<-1+zz^2/nrow(x)
          mid<-(probability+zz^2/(2*nrow(x)))/den
          half<-zz*sqrt(probability*(1-probability)/nrow(x)+zz^2/(4*nrow(x)^2))/den
          lo<-max(0,mid-half);hi<-min(1,mid+half)
        }
      } else {lo<-hi<-NA_real_}
      data.frame(pair_id=pair$pair_id,pair_index=pair$pair_index,panel_size=as.integer(m),
        rosner_alpha=full$rosner_alpha,n_draws=nrow(x),n_evaluations=if(exact_full) 1L else nrow(x),
        n_supported=ns,n_unsupported=nu,n_detected=hits,
        detection_probability=probability,probability_among_supported=pv,
        probability_lower_if_unsupported=hits/nrow(x),
        probability_upper_if_unsupported=(hits+nu)/nrow(x),
        monte_carlo_se=se,mc_interval_low=lo,mc_interval_high=hi,
        n_calibration_warning=sum(x$calibration_warning %in% TRUE),
        n_background_sd_zero=sum(x$background_sd_zero %in% TRUE),
        n_selected_zero_background_sd=sum(x$background_sd_zero %in% TRUE & x$detected %in% TRUE),
        n_p_mapping_ambiguous=sum(x$p_mapping_ambiguous %in% TRUE),
        n_effective_min=min(x$n_effective),n_effective_max=max(x$n_effective),
        k_min=min(x$k),k_max=max(x$k),pair_seed=pair_seed,exact_full_panel=exact_full)
    })
    probs[[i]] <- do.call(rbind,summaries)
    counts <- as.data.frame(table(records$panel_size,records$status),stringsAsFactors=FALSE)
    names(counts)<-c('panel_size','status','n_draws');counts<-counts[counts$n_draws>0,]
    counts$panel_size<-as.integer(counts$panel_size);counts$pair_id<-pair$pair_id
    counts$rosner_alpha<-full$rosner_alpha
    problems[[i]] <- counts[,c('pair_id','panel_size','rosner_alpha','status','n_draws')]
    if(pair$is_validation) {
      vi<-vi+1L
      validation_draws[[vi]] <- cbind(data.frame(pair_id=pair$pair_id),records)
    }
    if(i %% progress_every==0L || i==nrow(pairs)) message('Panel subsampling: ',i,'/',nrow(pairs),
      ' targets; ',round(as.numeric(difftime(Sys.time(),start,units='mins')),1),' min elapsed')
  }
  list(probabilities=do.call(rbind,probs),full_panel=do.call(rbind,baselines),
    validation_draws=do.call(rbind,validation_draws),status_counts=do.call(rbind,problems),
    settings=list(panel_sizes=panel_sizes,repetitions=repetitions,seed=seed,
      rosner_alpha=attr(engine,'settings')$rosner_alpha,additional_pvalue_filter='none',
      RNG='Mersenne-Twister/Inversion/Rejection',pair_seed='seed + pair_index*1009',
      sampling='target retained; uniform permutation of all other features; nested prefixes across sizes; original feature order restored before testing',
      full_panel='deterministic evaluation reused across repetitions; Monte Carlo interval is exact',
      uncertainty='pointwise Monte Carlo uncertainty from panel composition, not biological confidence intervals'))
}

# Smallest tested panel size meeting the detection criterion.
fig6_minimum_sizes <- function(probabilities, required_probability=.90) {
  data <- split(probabilities, interaction(probabilities$pair_id,probabilities$rosner_alpha,drop=TRUE,lex.order=TRUE))
  do.call(rbind,lapply(data,function(x) {
    x<-x[order(x$panel_size),]
    meets<-is.finite(x$detection_probability) & x$detection_probability>=required_probability
    sustained<-rev(cumprod(rev(as.integer(meets))))==1L
    eligible<-which(sustained)
    m90<-if(length(eligible)) min(x$panel_size[eligible]) else NA_integer_
    data.frame(pair_id=x$pair_id[1],rosner_alpha=x$rosner_alpha[1],required_probability=required_probability,
      minimum_panel_size=m90,reached=is.finite(m90),all_sizes_supported=all(x$n_unsupported==0L),
      any_p_mapping_ambiguity=any(x$n_p_mapping_ambiguous>0L),
      first_crossing=if(any(meets)) min(x$panel_size[meets]) else NA_integer_,
      full_panel_detected=tail(x$detection_probability,1)==1,
      minimum_calibration_warning=if(length(eligible)) x$n_calibration_warning[match(m90,x$panel_size)]>0 else NA,
      definition='smallest tested size at >=90% Rosner-selected detection sustained at every larger tested size; descriptive grid estimate')
  }))
}

# Distribute targets across workers with fixed per-target seeds.
fig6_run_subsampling_parallel <- function(pairs,pseudobulk,engine,panel_sizes,
    repetitions=200L,seed=61001L,workers=4L) {
  workers<-min(as.integer(workers),nrow(pairs))
  stopifnot(length(workers)==1L,is.finite(workers),workers>=1L)
  if(workers==1L) {
    ans<-fig6_run_subsampling(pairs,pseudobulk,engine,panel_sizes,repetitions,seed)
    ans$settings$workers<-1L;return(ans)
  }
  message('Panel subsampling: ',workers,' independent workers; ',repetitions,' draws per target.')
  chunks<-split(seq_len(nrow(pairs)),cut(seq_len(nrow(pairs)),breaks=workers,labels=FALSE))
  cl<-parallel::makePSOCKcluster(workers,outfile='')
  on.exit(parallel::stopCluster(cl),add=TRUE)
  parallel::clusterExport(cl,'fig6_run_subsampling',envir=environment(fig6_run_subsampling_parallel))
  pieces<-parallel::parLapply(cl,chunks,function(ids,pairs,pseudobulk,engine,panel_sizes,repetitions,seed) {
    fig6_run_subsampling(pairs[ids,,drop=FALSE],pseudobulk,engine,panel_sizes,repetitions,seed)
  },pairs=as.data.frame(pairs),pseudobulk=pseudobulk,engine=engine,panel_sizes=panel_sizes,
    repetitions=repetitions,seed=seed)
  out<-lapply(c('probabilities','full_panel','validation_draws','status_counts'),function(nm) {
    tab<-do.call(rbind,lapply(pieces,`[[`,nm));rownames(tab)<-NULL;tab
  });names(out)<-c('probabilities','full_panel','validation_draws','status_counts')
  out$settings<-pieces[[1]]$settings
  out$settings$workers<-workers
  out$settings$parallelism<-'independent target chunks; seeds fixed by pair_index for frozen inputs, independent of worker count'
  out
}

# Detection probabilities by panel size and staining outcome.
fig6_make_panels_cd <- function(pair_data, sampling, minimum_sizes) {
  # Plot detection under the fixed Rosner membership rule.
  pairs <- pair_data$pairs
  stopifnot(!anyDuplicated(pairs$pair_id))
  probability <- dplyr::left_join(sampling$probabilities, pairs,
    by = c('pair_id', 'pair_index'))
  alpha <- unique(probability$rosner_alpha)
  stopifnot(length(alpha) == 1L, is.finite(alpha), abs(alpha - .001) < 1e-12,
    !anyNA(probability$is_reference),
    !anyDuplicated(probability[, c('pair_id', 'panel_size', 'rosner_alpha')]))
  rule_label <- paste0('Rosner alpha = ', format(alpha, scientific = FALSE, trim = TRUE),
    '; no additional p-value filter')
  reference <- probability[probability$is_reference, ]
  has_unevaluable_draws <- any(reference$n_unsupported > 0L)
  qsafe <- function(x, p) {
    if (any(is.finite(x))) unname(stats::quantile(x[is.finite(x)], p)) else NA_real_
  }
  curve <- reference |>
    dplyr::group_by(panel_size, rosner_alpha) |>
    dplyr::summarise(
      n_pairs = dplyr::n(),
      n_supported_pairs = sum(is.finite(detection_probability)),
      mean_probability = if (all(is.finite(detection_probability))) mean(detection_probability) else NA_real_,
      mean_bound_low = mean(probability_lower_if_unsupported),
      mean_bound_high = mean(probability_upper_if_unsupported),
      median_probability = qsafe(detection_probability, .5),
      p10_probability = qsafe(detection_probability, .1),
      p90_probability = qsafe(detection_probability, .9),
      zero_sd_selected_fraction = sum(n_selected_zero_background_sd) / sum(n_draws),
      background_sd_zero_fraction = sum(n_background_sd_zero) / sum(n_draws),
      p_mapping_ambiguous_fraction = sum(n_p_mapping_ambiguous) / sum(n_draws),
      calibration_warning_fraction = sum(n_calibration_warning) / sum(n_draws),
      .groups = 'drop')

  stopifnot(!anyDuplicated(minimum_sizes[, c('pair_id', 'rosner_alpha')]),
    all(minimum_sizes$rosner_alpha == alpha))
  minima <- dplyr::left_join(minimum_sizes, pairs, by = 'pair_id')
  panel_max <- max(probability$panel_size)
  not_reached_y <- panel_max + 8
  minima$plot_minimum_size <- ifelse(minima$reached, minima$minimum_panel_size, not_reached_y)
  minima$label_group <- ifelse(!minima$is_validation, 'Not experimentally tested',
    dplyr::recode(as.character(minima$Status),
      yes = 'Staining positive', no = 'Staining negative', Unresolved = 'Unresolved'))
  group_colors <- c('Not experimentally tested' = 'grey72',
    'Staining positive' = '#D55E00', 'Staining negative' = '#0072B2',
    'Unresolved' = '#7B3294')
  panel_breaks <- c(3, 10, 20, 30, 50, 75, 100)
  panel_breaks <- panel_breaks[panel_breaks <= panel_max]
  c1 <- ggplot2::ggplot(curve, ggplot2::aes(panel_size, mean_bound_low)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = p10_probability, ymax = p90_probability),
      fill = '#56B4E9', alpha = .25) +
    ggplot2::geom_line(ggplot2::aes(linetype = 'Rosner detection'),
      colour = '#0072B2', linewidth = .8) +
    ggplot2::geom_point(colour = '#0072B2', size = 1.5) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_bound_low, ymax = mean_bound_high),
      width = 1.5, colour = '#0072B2') +
    ggplot2::geom_line(ggplot2::aes(y = zero_sd_selected_fraction,
      linetype = 'Calls with zero background SD'), colour = 'grey40', linewidth = .6) +
    ggplot2::scale_linetype_manual(values = c('Rosner detection' = 'solid',
      'Calls with zero background SD' = 'dashed'), name = NULL) +
    ggplot2::geom_hline(yintercept = .9, linetype = 'dotted', colour = 'grey45') +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
    ggplot2::scale_x_continuous(breaks = panel_breaks) +
    ggplot2::labs(title = 'Detection across panel compositions',
      subtitle = if (has_unevaluable_draws) {
        'Confirmed detection; shading: 10th-90th percentiles across evaluated pairs'
      } else 'Mean detection; shading: 10th-90th percentiles across pairs',
      x = 'pMHCs retained (including the target)', y = 'Conditional detection probability') +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8),
      legend.position = 'bottom')

  scatter <- minima[minima$is_reference & is.finite(minima$pMHC_deltas), ]
  scatter <- scatter[order(scatter$is_validation, scatter$Status == 'yes', na.last = TRUE), ]
  c2 <- ggplot2::ggplot(scatter,
      ggplot2::aes(pMHC_deltas, plot_minimum_size, colour = label_group)) +
    ggplot2::geom_point(ggplot2::aes(shape = all_sizes_supported,
      size = is_validation, alpha = is_validation),
      position = ggplot2::position_jitter(width = .0015, height = 0, seed = 61002)) +
    ggplot2::scale_size_manual(values = c('FALSE' = .8, 'TRUE' = 2), guide = 'none') +
    ggplot2::scale_alpha_manual(values = c('FALSE' = .35, 'TRUE' = .9), guide = 'none') +
    ggplot2::scale_shape_manual(values = c('TRUE' = 16, 'FALSE' = 17), name = NULL,
      labels = c('FALSE' = 'Some draws unevaluable', 'TRUE' = 'All draws evaluated')) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 2, alpha = 1), nrow = 2),
      shape = if (all(scatter$all_sizes_supported)) 'none' else
        ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1), nrow = 1)) +
    ggplot2::scale_colour_manual(values = group_colors, name = NULL) +
    ggplot2::scale_y_continuous(breaks = c(panel_breaks, not_reached_y),
      labels = c(as.character(panel_breaks), 'Not reached'), limits = c(0, panel_max + 13)) +
    ggplot2::labs(title = 'Smallest tested panel for sustained 90% detection',
      subtitle = 'Stored full-panel delta is held fixed',
      x = 'Stored full-panel pMHC delta', y = 'Minimum pMHCs retained') +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8),
      legend.position = 'bottom')
  reference_minima <- minima[minima$is_reference, ]
  c_caption <- paste0(
    nrow(reference_minima), ' stored reference pairs; ',
    sum(reference_minima$reached), ' reached sustained 90% detection on the tested grid. ',
    'Each panel retains its target. The minimum must hold at every larger tested size. ',
    if (has_unevaluable_draws) {
      'Error bars bound unevaluable draws; triangles mark pairs with any such draw. '
    } else '',
    'The dashed curve counts detected targets with zero background SD.')
  panel_c <- patchwork::wrap_plots(c1, c2, ncol = 2, widths = c(1, 1.15)) +
    patchwork::plot_annotation(title = 'C | Detection and minimum panel sizes',
      subtitle = rule_label,
      caption = paste(strwrap(c_caption, width = 155), collapse = '\n'),
      theme = ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 10),
        plot.caption = ggplot2::element_text(size = 8, hjust = 0)))

  draw <- dplyr::left_join(sampling$validation_draws,
    pairs[, c('pair_id', 'Status', 'donor', 'TCR_name')], by = 'pair_id')
  stopifnot(all(draw$rosner_alpha == alpha),
    !anyNA(draw$Status), !any(draw$supported & is.na(draw$detected)),
    !anyDuplicated(draw[, c('pair_id', 'panel_size', 'rosner_alpha', 'replicate')]))
  grouped <- draw |>
    dplyr::group_by(Status, panel_size, rosner_alpha, replicate) |>
    dplyr::summarise(n_pairs = dplyr::n(), n_supported = sum(supported),
      n_detected = sum(detected %in% TRUE),
      rate = if (all(supported)) n_detected / n_pairs else NA_real_,
      .groups = 'drop')
  summary <- grouped |>
    dplyr::group_by(Status, panel_size, rosner_alpha) |>
    dplyr::summarise(n_pairs = unique(n_pairs), n_draws = dplyr::n(),
      n_supported_draws = sum(is.finite(rate)),
      mean_rate = if (all(is.finite(rate))) mean(rate) else NA_real_,
      panel_draw_p05 = qsafe(rate, .05), panel_draw_p95 = qsafe(rate, .95),
      .groups = 'drop')
  donor <- draw |>
    dplyr::group_by(donor, Status, panel_size, rosner_alpha) |>
    dplyr::summarise(n_pairs = dplyr::n_distinct(pair_id), n_draws = dplyr::n(),
      n_supported = sum(supported), n_detected = sum(detected %in% TRUE),
      mean_rate = if (all(supported)) mean(detected) else NA_real_,
      .groups = 'drop')
  statuses <- c('yes', 'no', 'Unresolved')
  status_names <- c(yes = 'Staining positive', no = 'Staining negative', Unresolved = 'Unresolved')
  counts <- table(factor(pairs$Status[pairs$is_validation], levels = statuses))
  group_labels <- paste0(unname(status_names), ' (', as.integer(counts), ')')
  summary$label_group <- factor(summary$Status, levels = statuses, labels = group_labels)
  donor$label_group <- factor(donor$Status, levels = statuses, labels = group_labels)
  full_validation <- probability[probability$is_validation & probability$panel_size == panel_max, ]
  full_results <- vapply(statuses, function(status) {
    x <- full_validation[full_validation$Status == status, ]
    known <- is.finite(x$detection_probability)
    calls <- sum(x$detection_probability[known] == 1)
    paste0(tolower(status_names[[status]]), ': ', calls, '/', nrow(x),
      if (any(!known)) paste0(' (', sum(!known), ' unevaluable)') else '')
  }, character(1))
  d_caption <- paste0('Full-panel calls - ', paste(full_results, collapse = '; '), '. ',
    'All tested pairs are retained, including previously unassigned targets. ',
    'The bands describe variation across target-conditioned panel draws in this staining cohort.')
  panel_d <- ggplot2::ggplot(summary, ggplot2::aes(panel_size, mean_rate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = panel_draw_p05, ymax = panel_draw_p95),
      fill = 'grey80', alpha = .65) +
    ggplot2::geom_line(data = donor, ggplot2::aes(colour = donor, group = donor),
      linewidth = .45, alpha = .65) +
    ggplot2::geom_line(colour = 'black', linewidth = .9) +
    ggplot2::geom_point(colour = 'black', size = 1.2) +
    ggplot2::facet_grid(. ~ label_group, drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
    ggplot2::scale_x_continuous(breaks = panel_breaks) +
    ggplot2::scale_colour_manual(values = c(BC311 = '#0173B2', BC360 = '#029E73',
      BC388 = '#DE8F05', BC390 = '#CC78BC')) +
    ggplot2::labs(title = 'D | Detection in experimentally tested pairs',
      subtitle = paste0(rule_label, '\nBlack: pooled pairs; colours: donors; grey: central 90% of panel draws'),
      x = 'pMHCs retained (including the target)', y = 'Fraction of tested pairs detected',
      colour = 'Donor', caption = paste(strwrap(d_caption, width = 155), collapse = '\n')) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = 'bottom',
      plot.subtitle = ggplot2::element_text(size = 9),
      plot.caption = ggplot2::element_text(size = 8, hjust = 0))
  list(c = panel_c, d = panel_d, probabilities = probability, minimum_sizes = minima,
    c_curve = curve, c_scatter = scatter, validation_draws = draw,
    d_draw_summary = grouped, d_summary = summary, d_by_donor = donor)
}

# Format calculation settings for the source-data table.
flatten_settings<-function(x,stage) data.frame(stage=stage,setting=names(x),
  value=vapply(x,function(v) paste(v,collapse='; '),character(1)),row.names=NULL)
