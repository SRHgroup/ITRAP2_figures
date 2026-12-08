# Functions for Supplementary Figure 3.
# Loaded by SupplementaryFigure3.R into the same environment as the panel code.

sup3_add_table <- function(suffix, data, description, panel) {
  key <- paste0('SupplementaryFigure3',suffix)
  sup3_tables[[key]] <<- as.data.frame(data)
  sup3_descriptions[key] <<- description
  sup3_panels[key] <<- panel
}

sup3_save <- function(plot,letter,width,height) {
  for(ext in c('svg','png')) ggplot2::ggsave(file.path(sup3_output,paste0('SupplementaryFigure3_',letter,'.',ext)),
    plot=plot,width=width,height=height,bg='white',dpi=300,
    device=if(ext=='svg') svglite::svglite else ragg::agg_png)
}

sup3_pseudobulk <- function(object, layer, aggregate_fun = mean) {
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

sup3_assign_pairs <- function(object, pseudobulk, method = 'rosner',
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

sup3_permutation_pairs <- function(object, pairs, seed = 100L, n_permutations = 1000L,
                                  stability_reference = c('all_gems', 'clone')) {
  stability_reference <- match.arg(stability_reference)
  # One fixed random stream, shared across methods for the same clone/pMHC.
  # all_gems measures observed stability across all GEMs and observed mean
  # within the clone. Simulations sample clone-sized groups from all GEMs.
  # Combine mean and stability p-values with Fisher df 4, then round to 3 digits.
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

sup3_pair_qc <- function(pairs, object = ones) {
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

sup3_expand_pairs <- function(object,dataset) {
  cols <- c('clone_id','pMHC_classification','pMHC_pvalues','pMHC_wclone_pvalues')
  tab <- object@meta.data %>% select(all_of(cols)) %>%
    filter(!is.na(pMHC_classification),pMHC_classification!='Negative') %>% distinct()
  # For tenx, filter the encoded within-clone-p string before expansion.
  # Export the selection flag and encoded value alongside separated p-values.
  tab$encoded_wclone_pvalues <- as.character(tab$pMHC_wclone_pvalues)
  tab$legacy_pre_expansion_pass <- if(dataset=='tenx') tab$pMHC_wclone_pvalues<.05 else TRUE
  tab <- tab %>% separate_rows(all_of(cols[-1]),sep=':') %>%
    mutate(pMHC_pvalues=as.numeric(pMHC_pvalues),pMHC_wclone_pvalues=as.numeric(pMHC_wclone_pvalues))
  ann <- setNames(object@misc$pmhc$pmhc,object@misc$pmhc$Barcode)
  mapped <- unname(ann[tab$pMHC_classification])
  tab$pmhc <- ifelse(is.na(mapped),tab$pMHC_classification,mapped)
  tab$HLA <- sub('_.+','',tab$pmhc);tab$HLA_gene <- gsub('[0-9]','',tab$HLA)
  tab$dataset <- dataset
  tab$used_in_panel_c <- if(dataset=='tenx') tab$legacy_pre_expansion_pass else tab$pMHC_wclone_pvalues+sup3_p_offset<.1
  tab$minus_log10_p <- -log10(tab$pMHC_pvalues+sup3_p_offset)
  tab
}

sup3_noise <- function(object,dataset) {
  tab <- as.data.frame(object@misc$noise_score)
  keys <- rownames(tab);idx <- match(keys,object@misc$pmhc$Barcode)
  missing <- is.na(idx);idx[missing] <- match(keys[missing],object@misc$pmhc$pmhc)
  stopifnot(!anyNA(idx),all(is.finite(tab$entropy)))
  data.frame(dataset=dataset,Barcode=object@misc$pmhc$Barcode[idx],pmhc=object@misc$pmhc$pmhc[idx],
    HLA=sub('_.+','',object@misc$pmhc$pmhc[idx]),entropy=tab$entropy)
}

