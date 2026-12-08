# Reconstruct the numerical pMHC layers in 10x_Dataset_NOGEX_.Rds.
# Input: fresh pMHC raw counts plus reconstructed clone_id and clone_size.
# This file reads no reference object and reuses no saved transformed values.
#
# Important historical behavior retained:
# - The saved scale.data is exactly scaled data plus the replace_ones zeroing
#   rule below. Successful installed LOESS output does NOT match this target.
# - The historical noise helper overwrote earlier clones' entropy on each
#   iteration. Its effective final clone was recovered numerically as 2666_6604
#   (735 cells in the target); all 50 saved entropies match this clone exactly.
#   The original sampling seed is unknown. Seed100/.5 ends on 13068_12694 instead.
#   The effective clone is explicit below; no seed search or clone averaging is used.

.require_tenx_itrap2 <- function() {
  if (!requireNamespace('ITRAP2', quietly=TRUE)) {
    stop('The pinned ITRAP2 package is required.')
  }
  expected_sha <- '08843af42e32fd341c00698099d7b44c4c9f2f66'
  actual_sha <- utils::packageDescription('ITRAP2')$RemoteSha
  if (!identical(actual_sha, expected_sha)) {
    stop('This reconstruction requires ITRAP2 GitHub SHA ', expected_sha, '.')
  }
  invisible(TRUE)
}

rebuild_tenx_scaling <- function(tenx, verbose=TRUE) {
  .require_tenx_itrap2()
  ITRAP2::ScaleDataNoOutliers(
    tenx, assay='pMHC', slot='counts', outlier=3,
    return_params=FALSE, verbose=verbose
  )
}

rebuild_tenx_zeroing_only <- function(tenx) {
  .require_tenx_itrap2()
  metadata <- tenx[[]]
  if (!all(c('clone_id','clone_size') %in% names(metadata))) {
    stop('Reconstructed clone_id and clone_size are required.')
  }
  scaled <- SeuratObject::GetAssayData(tenx, assay='pMHC', layer='data')
  if (any(!is.finite(scaled))) {
    stop('The target reconstruction expects finite scaled pMHC values.')
  }
  clone_ids <- as.character(metadata$clone_id)
  expanded_clones <- unique(clone_ids[
    !is.na(clone_ids) & !is.na(metadata$clone_size) & metadata$clone_size>3
  ])
  eligible <- which(clone_ids %in% expanded_clones)
  groups <- split(eligible, clone_ids[eligible])
  zeroed <- as.matrix(scaled)
  for (indices in groups) {
    values <- scaled[, indices, drop=FALSE]
    zero_feature <- rowSums(values<0)==1 | rowSums(values==0)/ncol(values)>.9
    zeroed[zero_feature, indices] <- 0
  }
  tenx@assays$pMHC@scale.data <- zeroed
  # Preserve the target's empty status list; no successful LOESS fit is asserted.
  tenx@commands$smooth_pmhc <- list()
  tenx
}

rebuild_tenx_noise_legacy <- function(tenx, effective_clone_id='2666_6604') {
  .require_tenx_itrap2()
  metadata <- tenx[[]]
  if (!'clone_id' %in% names(metadata)) stop('Reconstructed clone_id is required.')
  if (length(effective_clone_id)!=1L || is.na(effective_clone_id)) {
    stop('Supply exactly one recovered effective clone ID.')
  }
  counts <- SeuratObject::GetAssayData(tenx, assay='pMHC', layer='counts')
  pmhc_names <- rownames(counts)
  clone_cells <- which(as.character(metadata$clone_id)==effective_clone_id)
  if (!length(clone_cells)) stop('The recovered effective clone is absent: ', effective_clone_id)

  # In this target the default assay is pMHC, so its historical implicit-assay
  # nonzero calculation is exactly the following raw pMHC calculation.
  nonzero <- sort(Matrix::rowSums(counts>0)/ncol(counts))
  quantiles <- apply(counts, 1, function(values) {
    stats::quantile(values, probs=c(.2,.4,.6,.8,1), na.rm=TRUE, names=FALSE)
  }, simplify=FALSE)
  clone_counts <- as.matrix(counts[, clone_cells, drop=FALSE])
  rows <- split(clone_counts[pmhc_names,,drop=FALSE], pmhc_names)
  entropy <- mapply(
    ITRAP2::calc_entropy, rows[pmhc_names], quantiles[pmhc_names],
    MoreArgs=list(with_weights=FALSE)
  )
  tenx@misc$non0_pmhc <- nonzero
  tenx@misc$noise_score <- data.frame(
    nonzero_ratio=nonzero[pmhc_names], entropy=entropy[pmhc_names],
    noise_score=nonzero[pmhc_names]+entropy[pmhc_names], row.names=pmhc_names
  )
  tenx
}

rebuild_tenx_transforms <- function(tenx, effective_clone_id='2666_6604', verbose=TRUE) {
  tenx <- rebuild_tenx_scaling(tenx, verbose=verbose)
  tenx <- rebuild_tenx_zeroing_only(tenx)
  rebuild_tenx_noise_legacy(tenx, effective_clone_id=effective_clone_id)
}
