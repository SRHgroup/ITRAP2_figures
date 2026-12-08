# Reproduces saved pMHC data and scale.data values, conditional on retaining
# the saved cell order, raw counts and clone assignments. It does not establish
# how those upstream inputs were created. Tested on R 4.3.1 / ITRAP2 0.1.0.
rebuild_ones_transforms <- function(ones_input) {
  expected_sha <- '08843af42e32fd341c00698099d7b44c4c9f2f66'
  stopifnot(identical(utils::packageDescription('ITRAP2')$RemoteSha, expected_sha))
  ones_scaled <- ITRAP2::ScaleDataNoOutliers(
    ones_input, slot='counts', assay='pMHC', outlier=3,
    return_params=FALSE, verbose=FALSE
  )
  ITRAP2::smooth_pmhc(
    ones_scaled, assay='pMHC', cap_upper_quantiles=TRUE,
    cl_size_thresh=3, normalise=FALSE, span_val=1,
    replace_ones=TRUE, degree_val=1, family_val='symmetric',
    replacement_q=.85, verbose=FALSE
  )
}
