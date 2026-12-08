# DATA ACCESS -- saved objects and raw study inputs
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript object: input_data/saved_objects/10x_Dataset_NOGEX_.Rds.
# Original 10x donor datasets (filtered matrices and VDJ output files):
# https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2
# https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-2-1-standard-3-0-2
# https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-3-1-standard-3-0-2
# https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-4-1-standard-3-0-2
# Builder inputs: input_data/tenx/ds1...ds4 and HLA/pMHC CSVs in supplementary_tables/.
# See README.md, "Get the data", for object download links and the input inventory.
#
# Prepare the tenx analysis object from bundled Cell Ranger outputs and annotations.
# Run source("Prepare_tenx.R") from this repository, or use its full path.
# No saved analysis object, cell whitelist or cached assignments are read.
# Historical pMHC calculations are followed by the previously verified TCR
# metadata correction. Fresh seeded permutation estimates can differ from the
# original saved values; the historical RNG state was not retained.

## a. Repository paths and reproducible settings ##
repo_dir <- (function() {
  override <- Sys.getenv("ITRAP2_FIGURES_REPO", unset = "")
  if (nzchar(override)) return(normalizePath(override, mustWork = TRUE))
  sourced <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
  command_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  candidates <- c(rev(sourced), command_file, "Prepare_tenx.R",
                  file.path("scripts", "Figures", "figures_repo", "Prepare_tenx.R"))
  candidates <- candidates[basename(candidates) == "Prepare_tenx.R" & file.exists(candidates)]
  if (!length(candidates)) stop("Cannot locate this repository; set ITRAP2_FIGURES_REPO.")
  dirname(normalizePath(candidates[[1]], mustWork = TRUE))
})()
input_dir <- Sys.getenv("ITRAP2_TENX_INPUT_DIR", unset = file.path(repo_dir, "input_data", "tenx"))
helpers_dir <- file.path(repo_dir, "object_preparation", "tenx")
supplementary_dir <- file.path(repo_dir, "supplementary_tables")
output_dir <- Sys.getenv("ITRAP2_TENX_OUTPUT_DIR", unset = file.path(repo_dir, "outputs", "objects", "tenx"))
output_file <- file.path(output_dir, "tenx_reconstructed.Rds")
n_permutations <- as.integer(Sys.getenv("ITRAP2_N_PERMUTATIONS", "1000"))
permutation_seed <- 100L
# Effective last clone recovered from the original entropy-overwriting behavior.
# This reproduces the saved entropy; the original sampling seed is unknown.
effective_noise_clone <- "2666_6604"
include_comparison_metadata <- TRUE
stopifnot(dir.exists(input_dir), dir.exists(supplementary_dir), dir.exists(helpers_dir),
          is.finite(n_permutations), n_permutations >= 1L)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## b. Packages and self-contained compatibility helpers ##
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(dplyr)
  library(tidyr)
})
future::plan("sequential")
helpers <- new.env(parent = globalenv())
helper_names <- c("rebuild_tenx_raw.R", "rebuild_tenx_tcr.R",
                  "rebuild_tenx_transforms.R", "rebuild_tenx_assignments.R",
                  "rebuild_tenx_comparisons.R", "restore_tenx_current_identity.R")
for (helper in setdiff(helper_names, "rebuild_tenx_comparisons.R")) {
  sys.source(file.path(helpers_dir, helper), envir = helpers)
}
annotation_helper_file <- file.path(repo_dir, "object_preparation", "load_annotations.R")
sys.source(annotation_helper_file, envir = helpers)
helpers$.require_tenx_itrap2()
build_started <- Sys.time()
message("Building tenx from raw inputs: ", format(build_started))

## c. Raw pMHC counts and RNA-based cell filtering ##
# run_itrap2.R:17-53,149-150: donors ds1,ds2,ds4,ds3; RNA QC before discarding RNA.
# Strip library suffix, add donor prefix, make.unique BEFORE QC. Do not merge
# duplicated stripped barcodes. Retain percent.mt <20 and nFeature_RNA >100.
tenx <- helpers$rebuild_tenx_raw(input_dir)
message("Retained ", ncol(tenx), " cells and ", nrow(tenx[["pMHC"]]), " pMHCs.")

## d. TCR alpha/beta metadata and historical clone IDs ##
# Highest-UMI productive TRA/TRB, first input contig on ties; beta-anchored join.
# Chain IDs are independently numbered by donor, without donor prefix on clone_id.
# Keep this historical cross-donor collision behavior explicit, not silently fixed.
tcr <- helpers$rebuild_tenx_tcr(input_dir, cells = Cells(tenx))
tenx <- AddMetaData(tenx, tcr[, setdiff(names(tcr), "cell_id"), drop = FALSE])
clone_sizes <- table(tenx$clone_id)
tenx$clone_size <- as.integer(clone_sizes[as.character(tenx$clone_id)])
tenx$donor <- as.character(tenx$orig.ident)
tenx$BC <- as.character(tenx$orig.ident)
rm(tcr, clone_sizes)

## e. Complete supplementary annotations ##
# Preserve the native tenx table schemas, peptide_virus/epitope_type and HLA strings.
tenx <- helpers$add_supplementary_annotations(tenx, supplementary_dir, "tenx")

## f. Scaling, effective zeroing and historical noise scores ##
# Reproducibility note: entropy depends on the randomly downsampled clone set
# (and its processing order), so a fresh sampling run may give different values.
# Manuscript figures use the frozen entropy values in the supplied objects.
# This reconstruction preserves that saved state using the recorded seed or
# recovered effective clone, together with the historical behavior below.
# Default outlier-less scaling is exact. The saved scale.data contains the
# replace_ones zeroing step only, with no successful LOESS smoothing.
# The historical noise loop retained one clone's entropy; reconstruct that state.
tenx <- helpers$rebuild_tenx_transforms(tenx, effective_clone_id = effective_noise_clone)

## g. TCR-pMHC assignments and fresh reproducible permutation p-values ##
# Numerically recovered recipe: median(scale.data), Rosner alpha .01, t-tail,
# remove_topx2, small-clone entropy .5 mask. See helper for exact rounding/order.
# All deterministic labels/confidences/within-clone p-values match the target.
# Original random state was not saved: fresh permutations use explicit seed100.
tenx <- helpers$rebuild_tenx_assignments(tenx, n_permutations = n_permutations,
                                         seed = permutation_seed)

## h. Historical external-method comparisons and display metadata ##
# Derived from existing ITRAP/ICON output lists, not target metadata. These are
# comparison inputs, not needed to calculate ITRAP2 assignments. A known legacy
# GIL/ICON display-mask bug is preserved and documented by the helper.
if (include_comparison_metadata) {
  sys.source(file.path(helpers_dir, "rebuild_tenx_comparisons.R"), envir = helpers)
  tenx <- helpers$rebuild_tenx_comparisons(tenx, supplementary_dir,
                                         include_legacy_plot_flags = TRUE)
}

## i. Restore the current TCR metadata while preserving historical pMHC results ##
# Full-barcode TCR calls and donor-scoped clone IDs match the already approved
# correction. Retain the old identities and downstream-metric staleness flags.
# This step is deliberately AFTER transforms, assignments and legacy comparisons.
tenx <- helpers$restore_tenx_current_identity(tenx, input_dir)

## j. Record inputs, implementation and historical limitations ##
raw_input_files <- unlist(lapply(1:4, function(n) {
  donor <- file.path(input_dir, paste0("ds", n))
  c(file.path(donor, "filtered_feature_bc_matrix",
              c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")),
    file.path(donor, paste0("vdj_v1_hs_aggregated_donor", n,
                           "_all_contig_annotations.csv")))
}))
annotation_files <- file.path(supplementary_dir,
  c("tenx_pmhc_annotation.csv", "tenx_HLA_genotypes.csv"))
comparison_files <- if (include_comparison_metadata)
  file.path(supplementary_dir, c("tenx_ITRAP1_comparison_input.csv", "tenx_ICON_comparison_input.csv")) else character()
code_files <- c(file.path(repo_dir, "Prepare_tenx.R"),
                file.path(helpers_dir, helper_names), annotation_helper_file)
manifest_files <- c(raw_input_files, annotation_files, comparison_files, code_files)
stopifnot(all(file.exists(manifest_files)))
manifest <- data.frame(path = normalizePath(manifest_files),
  bytes = file.info(manifest_files)$size,
  sha256 = vapply(manifest_files, digest::digest, character(1),
                  algo = "sha256", file = TRUE), row.names = NULL)
write.table(manifest, file.path(output_dir, "input_and_code_checksums.tsv"),
            sep = "\t", quote = TRUE, row.names = FALSE)
tenx@misc$reconstruction_provenance <- list(
  started = as.character(build_started), completed = as.character(Sys.time()),
  target_description = "Current TCR identities with retained historical pMHC analysis state; original RDS not read by builder",
  input_dir = normalizePath(input_dir), input_and_code_checksums = manifest,
  raw = tenx@misc$tenx_raw_rebuild,
  assignment = tenx@misc$tenx_assignment_rebuild,
  transformation = "ScaleDataNoOutliers defaults; replace_ones zeroing only; no LOESS",
  noise = list(effective_clone_id = effective_noise_clone,
    original_seed_known = FALSE,
    behavior = "Historical per-clone entropy loop overwrote prior clones; effective last clone numerically recovered"),
  clone_ids = "Historical donor-local IDs used for historical analysis; current full-barcode calls and donor-scoped IDs restored afterward; originals retained in _old columns",
  external_comparison_metadata_included = include_comparison_metadata,
  original_reference_read = FALSE,
  permutation_pvalues_are_fresh = TRUE,
  session_info = utils::sessionInfo())
write.table(tenx@misc$tenx_raw_rebuild$input_summary,
            file.path(output_dir, "raw_input_summary.tsv"),
            sep = "\t", quote = TRUE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

## k. Save the separate reconstructed object ##
# Original RDS and exploratory scripts remain untouched. No figures are replaced.
stopifnot(identical(DefaultAssay(tenx), "pMHC"),
          identical(names(tenx@assays), "pMHC"),
          identical(Cells(tenx), rownames(tenx[[]])))
saveRDS(tenx, output_file, compress = "gzip")
message("Saved reconstructed tenx: ", output_file)
message("Elapsed minutes: ", round(as.numeric(difftime(Sys.time(), build_started,
                                                      units = "mins")), 2))
message("The original saved analysis objects and manuscript figures were not modified.")
