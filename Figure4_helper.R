# Functions used by Figure4.R. Source through the entry script.

# Clone signals from sparse counts or dense transformed layers.
fig4_pseudobulk <- function(object, layer, aggregate_fun = mean) {
  m <- SeuratObject::GetAssayData(object, assay = 'pMHC', layer = layer)
  ids <- unique(as.character(object$clone_id[!is.na(object$clone_id)]))
  indices <- split(seq_len(ncol(object)), as.character(object$clone_id))
  sizes <- lengths(indices)[ids]
  ids <- ids[sizes >= 3L]
  out <- vapply(ids, function(id) {
    ix <- indices[[id]]
    if (inherits(m, 'sparseMatrix')) as.numeric(m[, ix[1]]) else
      apply(m[, ix, drop = FALSE], 1, aggregate_fun, na.rm = TRUE)
  }, numeric(nrow(m)))
  dimnames(out) <- list(rownames(m), ids)
  out
}

# Rosner or extreme-distribution assignments from clone signals.
fig4_assign_pairs <- function(object, pseudobulk, method = 'rosner',
                             min_size = 4L, remove_for_params = 2L,
                             rosner_alpha = .001, rosner_pval_dist = 'normal',
                             extreme_alpha = .001, double_loc_scale = TRUE,
                             adjust_within = TRUE, p_digits = 5L) {
  counts <- table(object$clone_id)
  pseudobulk <- pseudobulk[, counts[colnames(pseudobulk)] >= min_size, drop = FALSE]
  annotation <- setNames(object@misc$pmhc$pmhc, object@misc$pmhc$Barcode)
  # The installed Rosner helper refers to an unavailable formatting-only space().
  # Supply it privately without editing the package or changing the calculation.
  rosner <- getFromNamespace('rosnerTest2', 'ITRAP2')
  local_env <- new.env(parent = environment(rosner))
  local_env$space <- function(n) strrep(' ', n)
  environment(rosner) <- local_env
  failures <- list()
  rows <- lapply(seq_len(ncol(pseudobulk)), function(i) {
    scores <- sort(pseudobulk[, i]); scores[scores < 0] <- 0
    if (method == 'rosner') {
      if (sum(scores != 0) < 25 && length(scores) > 25) {
        scores <- scores[order(scores)[(length(scores) - 26):length(scores)]]
      } else if (length(scores) > 25) scores <- scores[scores != 0]
      ans <- tryCatch(rosner(scores, k = 10, alpha = rosner_alpha, pval_dist = rosner_pval_dist,
        params = 'remove_topx', remove_for_params = remove_for_params),
        error = function(e) stop('Rosner failed for ', colnames(pseudobulk)[i], ': ', conditionMessage(e)))
      if (!any(ans$all.stats$Outlier)) return(NULL)
      selected <- ans$all.stats[ans$all.stats$Outlier, ]
      hits <- names(scores)[scores >= min(selected$Value)]
      within <- rev(round(selected$P.Values, p_digits))
    } else {
      if (length(unique(scores)) < 2L) {
        failures[[length(failures) + 1L]] <<- data.frame(clone_id = colnames(pseudobulk)[i],
          reason = 'Constant scores: Gumbel fit undefined; no assignment')
        return(NULL)
      }
      p <- tryCatch(getFromNamespace('extreme_outlier_test', 'ITRAP2')(
        scores, type = 'regular', double_loc_scale = double_loc_scale),
        error = function(e) stop('Extreme fit failed for ', colnames(pseudobulk)[i], ': ', conditionMessage(e)))
      keep <- which(p < extreme_alpha)
      hits <- names(scores)[keep]; within <- round(p[keep], p_digits)
    }
    if (!length(hits)) return(NULL)
    stopifnot(length(hits) == length(within))
    if (adjust_within) within <- stats::p.adjust(within, method = 'BH')
    data.frame(clone_id = colnames(pseudobulk)[i], Barcode = hits,
      pMHC_classification = unname(annotation[hits]), pMHC_wclone_pvalues = within)
  })
  result <- dplyr::bind_rows(rows, data.frame(clone_id = character(), Barcode = character(),
    pMHC_classification = character(), pMHC_wclone_pvalues = numeric()))
  attr(result, 'test_failures') <- dplyr::bind_rows(failures)
  result
}

# Permutation p-values shared across assignment methods.
fig4_permutation_pairs <- function(object, pairs, seed = 100L, n_permutations = 1000L,
                                  stability_reference = c('all_gems', 'clone')) {
  stability_reference <- match.arg(stability_reference)
  # One fixed random stream, shared across methods for the same clone/pMHC.
  # Observed stability is calculated over all GEMs; permutation draws use
  # the same number of cells as the target clone.
  pair_table <- unique(pairs[, c('clone_id', 'Barcode')])
  m <- SeuratObject::GetAssayData(object, assay = 'pMHC', layer = 'data')
  indices <- split(seq_len(ncol(object)), as.character(object$clone_id))
  ids <- unique(as.character(object$clone_id[object$clone_id %in% pair_table$clone_id]))
  set.seed(seed)
  result <- lapply(ids, function(id) {
    features <- unique(pair_table$Barcode[pair_table$clone_id == id])
    x <- as.matrix(m[features, , drop = FALSE]); ix <- indices[[id]]
    observed <- rowMeans(x[, ix, drop = FALSE])
    stability <- if (stability_reference == 'clone') rowMeans(x[, ix, drop = FALSE] > 1) else rowMeans(x > 1)
    n_mean <- n_stability <- numeric(length(features))
    for (j in seq_len(n_permutations)) {
      sampled <- x[, sample(ncol(x), length(ix), replace = FALSE), drop = FALSE]
      n_mean <- n_mean + (rowMeans(sampled) >= observed)
      n_stability <- n_stability + (rowMeans(sampled > 1) >= stability)
    }
    p <- stats::pchisq(-2 * (log(n_mean / n_permutations) +
      log(n_stability / n_permutations)), df = 4, lower.tail = FALSE)
    data.frame(clone_id = id, Barcode = features, pMHC_pvalues = round(p, 3))
  })
  dplyr::bind_rows(result)
}

# Agreement with donor-pMHC responses from the bulk screen.
fig4_pair_qc <- function(pairs, object = ones) {
  donor_map <- object@meta.data |> dplyr::select(clone_id, BC) |> dplyr::distinct()
  observed <- pairs |> dplyr::left_join(donor_map, by = 'clone_id', relationship = 'many-to-many') |>
    dplyr::filter(pMHC_classification %in% pmhc_overlap, BC %in% expected_r$BC) |>
    dplyr::distinct(BC, pMHC_classification)
  expected <- expected_r |> dplyr::filter(pMHC_classification %in% pmhc_overlap) |>
    dplyr::distinct(BC, pMHC_classification)
  observed_keys <- paste(observed$BC, observed$pMHC_classification, sep = ':')
  expected_keys <- paste(expected$BC, expected$pMHC_classification, sep = ':')
  tp <- sum(observed_keys %in% expected_keys); fp <- sum(!observed_keys %in% expected_keys)
  fn <- sum(!expected_keys %in% observed_keys)
  data.frame(TP = tp, FP = fp, FN = fn, F1 = 2 * tp / (2 * tp + fp + fn),
    Precision = tp / (tp + fp), Sensitivity = tp / (tp + fn))
}

# Productive paired-junction-DNA and peptide keys for overlap diagrams.
fig4_tcr_peptide_set <- function(pairs, object = ones) {
  # Define each pair by productive paired junction DNA
  # plus peptide. Donor, V genes and HLA are not part of this particular key.
  identity <- object@meta.data |>
    dplyr::filter(productive_beta & productive_alpha) |>
    dplyr::select(clone_id, junction_beta, junction_alpha) |> dplyr::distinct()
  p <- pairs |> dplyr::inner_join(identity, by = 'clone_id', relationship = 'many-to-many')
  unique(paste(p$junction_beta, p$junction_alpha, sub('.*_', '', p$pMHC_classification), sep = '_'))
}

# Attach the calculated permutation p-values.
add_permutation <- function(pairs) dplyr::left_join(pairs, fig4_fresh_permutations,
  by = c('clone_id', 'Barcode'), relationship = 'many-to-one')

# Optional SVG and PNG exports of panel d.
export_figure4_d <- function(output_dir = file.path(project_root, 'figures', 'fig4'),
                            width_mm = 88, height_mm = 65, dpi = 300) {
  for (pkg in c('svglite', 'ragg')) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop('Export requires package: ', pkg)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(output_dir, c('figure4_d.svg', 'figure4_d.png'))
  svglite::svglite(files[1], width = width_mm / 25.4, height = height_mm / 25.4, bg = 'white')
  tryCatch(grid::grid.draw(figure4_d), finally = grDevices::dev.off())
  ragg::agg_png(files[2], width = width_mm, height = height_mm, units = 'mm', res = dpi, background = 'white')
  tryCatch(grid::grid.draw(figure4_d), finally = grDevices::dev.off())
  invisible(setNames(files, c('svg', 'png')))
}

# Evaluate bulk-screen agreement over one metric threshold grid.
.figure4_e_thresholds <- function(object, metric, thresholds, direction,
                                  expected_r, pmhc_overlap, donor_clone_map=NULL) {
  stopifnot(direction %in% c('<', '>', '>='))
  stopifnot(metric %in% c('pMHC_confidence','pMHC_pvalues','pMHC_wclone_pvalues'))
  metric_columns <- c('pMHC_classification', metric)
  # Passing pairs are pooled by clone_id and mapped to every GEM of that clone.
  if (is.data.frame(object)) {
    # Fresh full assignment tables already have one clone/pMHC per row.
    stopifnot(all(c('clone_id',metric_columns) %in% names(object)),
              is.data.frame(donor_clone_map),
              all(c('clone_id','BC') %in% names(donor_clone_map)))
    donor_clones <- dplyr::distinct(donor_clone_map, clone_id, BC)
    pairs <- object |>
      dplyr::select(dplyr::all_of(c('clone_id',metric_columns))) |>
      dplyr::filter(!is.na(pMHC_classification),pMHC_classification!='Negative') |>
      dplyr::distinct()
  } else {
    stopifnot(all(c('clone_id','BC',metric_columns) %in% colnames(object@meta.data)))
    donor_clones <- dplyr::distinct(object@meta.data, clone_id, BC)
    pairs <- object@meta.data |>
      dplyr::select(dplyr::all_of(c('clone_id',metric_columns))) |>
      dplyr::filter(!is.na(pMHC_classification),pMHC_classification!='Negative') |>
      dplyr::distinct() |>
      tidyr::separate_rows(dplyr::all_of(metric_columns),sep=':')
  }
  values <- suppressWarnings(as.numeric(pairs[[metric]]))
  if (metric == 'pMHC_confidence') {
    values[is.na(values) | values <= 0] <- -Inf
  } else values[is.na(values)] <- Inf
  expected <- expected_r |>
    dplyr::filter(pMHC_classification %in% pmhc_overlap) |>
    dplyr::distinct(BC, pMHC_classification)
  expected_keys <- paste(expected$BC, expected$pMHC_classification, sep=':')
  dplyr::bind_rows(lapply(thresholds, function(threshold) {
    keep <- switch(direction, '<'=values < threshold,
                   '>'=values > threshold, '>='=values >= threshold)
    passed <- dplyr::distinct(pairs[keep, , drop=FALSE],
                             clone_id, pMHC_classification)
    observed <- suppressWarnings(dplyr::inner_join(donor_clones, passed,
                                                   by='clone_id')) |>
      dplyr::filter(BC %in% expected$BC,
                    pMHC_classification %in% pmhc_overlap) |>
      dplyr::distinct(BC, pMHC_classification)
    observed_keys <- paste(observed$BC, observed$pMHC_classification, sep=':')
    tp <- sum(observed_keys %in% expected_keys)
    fp <- sum(!observed_keys %in% expected_keys)
    fn <- sum(!expected_keys %in% observed_keys)
    data.frame(threshold=threshold, TP=tp, FP=fp, FN=fn,
               n_pairs=length(observed_keys),
               n_exp_responses=length(expected_keys),
               Precision=if(tp+fp > 0) tp/(tp+fp) else NA_real_,
               Sensitivity=if(tp+fn > 0) tp/(tp+fn) else NA_real_)
  }))
}

# Combine the Rosner, permutation and confidence threshold profiles.
figure4_panel_e <- function(rosner_object, permutation_object, confidence_object,
                            expected_r, pmhc_overlap,
                            confidence_direction='>', donor_clone_map=NULL) {
  # Threshold grids for p-values and confidence.
  p_grid <- c(.5,.4,.3,.2,.1,.05,.04,.03,.02,.01,.008,.007,
              .005,.001,.0005,.0001,.00001,.000001)
  conf_grid <- seq(.5,5.5,.5)
  tables <- list(
    Rosner=.figure4_e_thresholds(rosner_object,'pMHC_wclone_pvalues',p_grid,'<',
                                 expected_r,pmhc_overlap,donor_clone_map),
    Permutation=.figure4_e_thresholds(permutation_object,'pMHC_pvalues',p_grid,'<',
                                      expected_r,pmhc_overlap),
    Confidence=.figure4_e_thresholds(confidence_object,'pMHC_confidence',conf_grid,
                                     confidence_direction,expected_r,pmhc_overlap)
  )
  # A shared size scale makes the single legend valid across all three plots.
  # n_pairs counts distinct donor-pMHC responses, not TCRs.
  size_limits <- range(log(unlist(lapply(tables, function(x)
    x$n_pairs[x$n_pairs > 0]))))
  plots <- lapply(names(tables), function(nm) {
    tab <- tables[[nm]]
    tab$x <- if(nm == 'Confidence') tab$threshold else -log10(tab$threshold)
    tab$log_n_responses <- ifelse(tab$n_pairs > 0, log(tab$n_pairs), NA_real_)
    long <- tidyr::pivot_longer(tab, c('Precision','Sensitivity'),
                                names_to='Metric', values_to='Value')
    p <- ggplot2::ggplot(long, ggplot2::aes(x=x,y=Value,colour=Metric)) +
      ggplot2::geom_line(linewidth=.7) +
      ggplot2::geom_point(ggplot2::aes(size=log_n_responses)) +
      ggplot2::scale_colour_manual(values=c(Precision='#F8766D',Sensitivity='#00BFC4')) +
      ggplot2::scale_size_continuous(name='log(n responses)',range=c(1,6),limits=size_limits) +
      ggplot2::labs(x=if(nm=='Confidence') 'Pairing confidence' else '-log10(P-value)',
                    y='Value',title=paste0('Precision and sensitivity\n',
                      if(nm=='Confidence') 'Confidence' else paste(nm,'p-value'))) +
      ggplot2::theme_classic(base_size=11) +
      ggplot2::theme(legend.position='bottom',plot.title=ggplot2::element_text(hjust=.5))
    if(nm!='Confidence') p <- p + ggplot2::geom_vline(xintercept=-log10(.05),colour='red')
    p
  })
  names(plots) <- names(tables)
  combined <- patchwork::wrap_plots(plots,nrow=1,guides='collect') &
    ggplot2::theme(legend.position='bottom')
  list(plot=combined,plots=plots,source_data=tables)
}

# Optional four-set overlap diagram; returns the plot without printing or exporting it.
plot_figure4_d_old <- function(extreme_assignments = fig4_eones_assignments,
                               rosner_assignments = fig4_rones_assignments,
                               object = ones, seed = 100L) {
  sets <- list(
    Extreme = fig4_tcr_peptide_set(extreme_assignments, object),
    Rosner = fig4_tcr_peptide_set(rosner_assignments, object),
    'Extreme+Permutation' = fig4_tcr_peptide_set(
      dplyr::filter(extreme_assignments, pMHC_pvalues < .05), object),
    'Rosner+Permutation' = fig4_tcr_peptide_set(
      dplyr::filter(rosner_assignments, pMHC_pvalues < .05), object))
  stopifnot(all(sets[['Extreme+Permutation']] %in% sets$Extreme),
            all(sets[['Rosner+Permutation']] %in% sets$Rosner))
  had_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign('.Random.seed', saved_seed, envir = .GlobalEnv)
    else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE))
      rm('.Random.seed', envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  fit <- eulerr::euler(sets, shape = 'ellipse')
  region_counts <- fit$original.values
  # Label nonempty observed regions with counts and percentages of the union.
  quantity_labels <- ifelse(region_counts > 0,
    sprintf('%d (%d%%)', region_counts,
            round(100 * region_counts / sum(region_counts))), '')
  plot(fit,
    fills = list(fill = c('#66c2a5', '#fc8d62', '#8da0cb', '#e78ac3'), alpha = .6),
    edges = TRUE, labels = list(col = c('#66c2a5', '#fc8d62', '#8da0cb', '#e78ac3'), font = 2),
    quantities = list(labels = quantity_labels, cex = .8), label_dist = .4)
}
