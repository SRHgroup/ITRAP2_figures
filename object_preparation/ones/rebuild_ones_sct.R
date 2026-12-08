# Approximate reconstruction of the historical ones SCT assay.
# The diagnosed candidate used R 4.3.1, Seurat 4.4.0, SeuratObject 5.0.1,
# and sctransform 0.4.1. Its RNA input contained 18,155 genes and 8,141 cells.
# The resulting SCT counts/residuals and variable features are NOT identical
# to the historical assay. This helper reads no reference or cached candidate.

rebuild_ones_sct <- function(ones_input, verbose = TRUE) {
  if (!requireNamespace('Seurat', quietly = TRUE) ||
      !requireNamespace('future', quietly = TRUE)) {
    stop('The Seurat and future packages are required.')
  }
  if (!inherits(ones_input, 'Seurat') ||
      !'RNA' %in% names(ones_input@assays)) {
    stop('Supply a Seurat object containing the reconstructed RNA counts.')
  }

  # Match the successful single-process diagnostic, restoring the caller's plan.
  previous_plan <- future::plan()
  on.exit(future::plan(previous_plan), add = TRUE)
  future::plan(future::sequential)

  # This is the saved default clip range: +/-sqrt(8141/30) for 8,141 cells.
  clip_limit <- sqrt(ncol(ones_input[['RNA']]) / 30)

  # Use literal calls: embedding a Seurat object in do.call can make command
  # or deprecation tracking spend excessive time processing the expanded call.
  ones_sct <- Seurat::SCTransform(
    ones_input,
    assay = 'RNA',
    new.assay.name = 'SCT',
    do.correct.umi = TRUE,
    ncells = 5000,
    residual.features = NULL,
    variable.features.n = 3000,
    variable.features.rv.th = 1.3,
    vars.to.regress = NULL,
    do.scale = FALSE,
    do.center = TRUE,
    clip.range = c(-clip_limit, clip_limit),
    conserve.memory = FALSE,
    return.only.var.genes = TRUE,
    seed.use = 1448145,
    verbose = verbose,
    vst.flavor = NULL,
    method = 'poisson'
  )

  ones_sct <- Seurat::FindVariableFeatures(
    ones_sct,
    assay = 'SCT',
    selection.method = 'vst',
    loess.span = 0.3,
    clip.max = 'auto',
    num.bin = 20,
    binning.method = 'equal_width',
    nfeatures = 2000,
    mean.cutoff = c(0.1, 8),
    dispersion.cutoff = c(1, Inf),
    verbose = verbose
  )

  ones_sct
}

# Noise-reconstruction ordering:
# Run this helper before resetting seed 100 for the historical noise call.
# SCTransform uses its own seed; do not set seed 100 only before SCTransform.
# Historical settings: how='per_clone', downsample_rate=.5, with_weights=FALSE,
# slot='counts', probs=c(.2, .4, .6, .8, 1).
# With the same raw pMHC counts, cell/clone order, and seed-100 selection, the
# raw-count per-clone noise helper still ends on clone 3427_NA, reproducing all
# 100 historical entropy values exactly despite approximate SCT values.
# Its legacy last-clone overwrite is preserved in that statement, not corrected.
# The helper's separate implicit-SCT nonzero ratios remain approximate; their
# gene names still do not match the pMHC IDs, so the pMHC nonzero_ratio and
# combined noise_score columns remain NA as in the historical object.
