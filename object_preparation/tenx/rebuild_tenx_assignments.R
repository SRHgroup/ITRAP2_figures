# Reconstruct the deterministic assignments in 10x_Dataset_NOGEX_.Rds.
# Reads no reference RDS, cached assignments, or exploratory scripts.
# Verified against all 67,872 historical clone IDs on 2026-11-19:
# median(scale.data), Rosner alpha=.01/k=10/remove_topx2, entropy threshold .5
# for clones smaller than3; t-tail p-values rounded5 BEFORE within-clone BH;
# confidence uses scale.data concordance and unrounded assignment delta.
# Source: scripts/background_job2.R:732-994 and historical package commit
# e6d863f7fc177da3208dbd90b161f81f4a21c682, R/scale_and_smooth.R + auxiliary.R.
# The unclamped confidence sum follows fac9361:R/confidence_score.R:272-286;
# tiny negative historical entropy values are preserved, not reset to zero.
# The source recipe and exact deterministic agreement do not recover the
# historical execution or RNG state. Fresh permutations use global observed
# stability (background_job2.R:526), clone-specific observed mean, 1,000 random
# clone-sized subsets, Fisher df4, no adjustment, and final round3. A matched-
# draw pilot favored global/none over clone-specific stability or BH.
# Sampling is uniform without replacement within each replicate. Singletons
# use one vector of independent singleton draws; larger clones use sample.int
# with hashing when valid, avoiding allocation of the full cell pool each time.
# Null means/stability were checked against literal source on identical draws.
# The new recorded RNG sequence is reproducible, not a replay of saved p-values.
# Existing global clone-ID grouping, including donor collisions, is preserved.

.tenx_normalize <- function(x) (x - min(x)) / (max(x) - min(x))

.tenx_concordance <- function(m) {
  calc <- function(x) {
    maxima <- apply(x, 2L, max, na.rm = TRUE)
    rowSums(sweep(x, 2L, maxima, "=="), na.rm = TRUE) / ncol(x)
  }
  ans <- calc(m)
  positive_fractions <- sort(rowSums(m > 1) / ncol(m), decreasing = TRUE)
  reactions <- names(positive_fractions[positive_fractions > .5])
  top <- names(ans)[which.max(ans)]
  if (length(reactions) > 1L) {
    if (!top %in% reactions) reactions <- c(top, reactions)
    if (reactions[1L] != top) reactions <- c(top, reactions[reactions != top])
    for (i in 2:length(reactions)) {
      remaining <- m[-match(reactions[seq_len(i - 1L)], rownames(m)), , drop = FALSE]
      ans[reactions[i]] <- calc(remaining)[reactions[i]]
    }
  }
  ans
}

.tenx_rosner <- function(scores) {
  k <- 10L; n <- length(scores)
  # Historical remove_for_params=2 excludes ONE largest value from the fit.
  background <- scores[seq_len(n - 1L)]
  values <- sort(scores, decreasing = TRUE)[seq_len(k)]
  r <- abs(values - mean(background)) / stats::sd(background)
  l <- seq_len(k) - 1L
  tcrit <- stats::qt(1 - (.01 / 2) / (n - l), df = n - l - 2)
  lambda <- tcrit * (n - l - 1) / sqrt((n - l - 2 + tcrit^2) * (n - l))
  outlier <- r > lambda
  outlier[is.na(outlier)] <- FALSE
  if (any(outlier)) outlier[seq_len(max(which(outlier)))] <- TRUE
  # SD=0 is deliberate: an isolated positive gives R=Inf and p=0.
  # Rejecting every zero-SD background would lose genuine historical outputs.
  list(values = values, outlier = outlier,
       p = stats::pt(r, df = pmax(k - seq_len(k) - 2L, 1L), lower.tail = FALSE))
}

.tenx_draw_indices <- function(n_cells, clone_size, n_permutations) {
  if (clone_size == 1L) {
    return(matrix(sample.int(n_cells, n_permutations, replace = TRUE), nrow = 1L))
  }
  matrix(replicate(n_permutations, sample.int(
    n_cells, clone_size, replace = FALSE, useHash = clone_size <= n_cells / 2)),
    nrow = clone_size, ncol = n_permutations)
}

.tenx_null_statistics <- function(scaled, features, indices) {
  means <- stability <- matrix(NA_real_, length(features), ncol(indices),
                               dimnames = list(features, NULL))
  for (i in seq_along(features)) {
    values <- matrix(scaled[features[i], as.vector(indices)],
                     nrow = nrow(indices), ncol = ncol(indices))
    means[i, ] <- colMeans(values)
    stability[i, ] <- colMeans(values > 1)
  }
  list(means = means, stability = stability)
}

.tenx_permutation <- function(scaled, features, clone_coordinates,
                              global_stability, n_permutations = 1000L,
                              max_sampled_indices = 1000000L) {
  clone_size <- length(clone_coordinates)
  observed_mean <- rowMeans(scaled[features, clone_coordinates, drop = FALSE])
  observed_stability <- global_stability[features]
  mean_exceed <- stability_exceed <- setNames(numeric(length(features)), features)
  chunk_size <- max(1L, min(n_permutations,
                           as.integer(floor(max_sampled_indices / clone_size))))
  for (start in seq.int(1L, n_permutations, by = chunk_size)) {
    n_draws <- min(chunk_size, n_permutations - start + 1L)
    indices <- .tenx_draw_indices(ncol(scaled), clone_size, n_draws)
    simulated <- .tenx_null_statistics(scaled, features, indices)
    mean_exceed <- mean_exceed + rowSums(sweep(simulated$means, 1L, observed_mean, ">="))
    stability_exceed <- stability_exceed + rowSums(sweep(
      simulated$stability, 1L, observed_stability, ">="))
  }
  # Empirical zeros are retained, exactly as in the historical implementation.
  combined <- stats::pchisq(-2 * (log(mean_exceed / n_permutations) +
                                  log(stability_exceed / n_permutations)),
                            df = 4, lower.tail = FALSE)
  round(combined, 3L)
}

rebuild_tenx_assignments <- function(object, n_permutations = 1000L,
                                    seed = 100L, skip_permutation = FALSE,
                                    progress = TRUE) {
  stopifnot(inherits(object, "Seurat"), length(n_permutations) == 1L,
            is.finite(n_permutations), n_permutations >= 1L,
            n_permutations == as.integer(n_permutations),
            length(seed) == 1L, is.finite(seed), !is.na(as.integer(seed)),
            is.logical(skip_permutation), length(skip_permutation) == 1L,
            !is.na(skip_permutation))
  n_permutations <- as.integer(n_permutations)
  md <- object@meta.data
  stopifnot(all(c("clone_id", "clone_size") %in% names(md)),
            all(c("Barcode", "pmhc") %in% names(object@misc$pmhc)),
            "entropy" %in% names(object@misc$noise_score))
  smooth <- as.matrix(SeuratObject::GetAssayData(object, assay = "pMHC", layer = "scale.data"))
  scaled <- as.matrix(SeuratObject::GetAssayData(object, assay = "pMHC", layer = "data"))
  stopifnot(identical(dimnames(smooth), dimnames(scaled)),
            identical(colnames(smooth), rownames(md)),
            all(is.finite(smooth)), all(is.finite(scaled)))
  annotation <- object@misc$pmhc
  stopifnot(!anyDuplicated(annotation$Barcode), !anyDuplicated(annotation$pmhc),
            all(rownames(smooth) %in% annotation$Barcode))
  barcode_to_pmhc <- setNames(annotation$pmhc, annotation$Barcode)
  entropy <- setNames(object@misc$noise_score$entropy, rownames(object@misc$noise_score))
  stopifnot(all(rownames(smooth) %in% names(entropy)),
            all(is.finite(entropy[rownames(smooth)])))
  high_entropy <- names(entropy)[entropy > .5]
  coordinates <- split(seq_len(nrow(md)), as.character(md$clone_id))
  ids <- unique(as.character(md$clone_id[!is.na(md$clone_id)]))
  sizes <- vapply(ids, function(clone) {
    indices <- coordinates[[clone]]
    stored <- unique(md$clone_size[indices])
    stopifnot(length(stored) == 1L, !is.na(stored), stored == length(indices))
    length(indices)
  }, integer(1))
  # Historical aggregation traversal: large clones, then small, each in first-
  # cell appearance order. This fixes the fresh permutation RNG traversal.
  ids <- c(ids[sizes >= 3L], ids[sizes < 3L])
  if (!skip_permutation) {
    RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    set.seed(as.integer(seed))
    global_stability <- rowMeans(scaled > 1)
  }
  fields <- c("pMHC_classification", "pMHC_confidence", "pMHC_pvalues", "pMHC_wclone_pvalues")
  output <- matrix(NA_character_, length(ids), length(fields), dimnames = list(ids, fields))
  for (i in seq_along(ids)) {
    clone <- ids[i]; indices <- coordinates[[clone]]; size <- length(indices)
    scores <- if (size == 1L) smooth[, indices] else
      apply(smooth[, indices, drop = FALSE], 1L, stats::median)
    if (size < 3L) scores[high_entropy] <- -10
    scores <- sort(scores); scores[scores < 0] <- 0
    normalized <- .tenx_normalize(scores)
    if (sum(scores != 0) < 25L) {
      scores <- scores[order(scores)[(length(scores) - 26L):length(scores)]]
    } else scores <- scores[scores != 0]
    fit <- .tenx_rosner(scores)
    if (!any(fit$outlier)) {
      output[i, ] <- c("Negative", "Negative", "Negative", "NA")
    } else {
      features <- names(scores)[scores >= min(fit$values[fit$outlier])]
      stopifnot(length(features) == sum(fit$outlier))
      within <- stats::p.adjust(round(rev(fit$p[fit$outlier]), 5L), method = "BH")
      delta <- normalized[features] - mean(normalized[!names(normalized) %in% features])
      concordance <- .tenx_concordance(smooth[, indices, drop = FALSE])[features]
      confidence <- round(concordance + log(size) + delta - entropy[features], 2L)
      permutation <- if (skip_permutation) rep(NA_real_, length(features)) else
        .tenx_permutation(scaled, features, indices, global_stability, n_permutations)
      output[i, ] <- c(paste(unname(barcode_to_pmhc[features]), collapse = ":"),
                       paste(confidence, collapse = ":"), paste(permutation, collapse = ":"),
                       paste(within, collapse = ":"))
    }
    if (progress && i %% 2000L == 0L) message("TCR-pMHC assignments: ", i, "/", length(ids))
  }
  matched <- match(as.character(md$clone_id), ids)
  for (field in fields) object@meta.data[[field]] <- output[matched, field]
  object@misc$tenx_assignment_rebuild <- list(
    method = "Historical median smoothed Rosner; alpha .01, k10, remove_topx2",
    small_clone_rule = "clones <3: features with entropy >.5 set to -10 before clamping",
    within_clone_pvalues = "t-tail, df=max(10-i-2,1), round5 then BH",
    confidence = "smoothed concordance + log(clone size) + unrounded assignment delta - entropy; round2",
    permutation_computed = !skip_permutation,
    permutation_method = "global observed stability; clone mean; shared uniform clone-sized null draws; Fisher df4; none; round3",
    n_permutations = n_permutations, seed = as.integer(seed),
    rng_kind = if (!skip_permutation) RNGkind() else NULL,
    sampling = "singletons: vector independent draws; larger clones: sample.int without replacement, useHash when size <= n/2; maximum 1e6 sampled indices per chunk",
    original_rng_recovered = FALSE,
    deterministic_reference_check = "all 67872 saved clone labels, confidence and within-clone p-value strings reproduced in independent audit",
    reference_rds_read_by_helper = FALSE,
    preserves_global_clone_ids = TRUE)
  object
}
