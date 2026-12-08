# DATA ACCESS -- saved objects and raw study inputs
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript object: input_data/saved_objects/ones.Rds (linked in README.md).
# Original in-house study: https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13758
# Builder inputs: input_data/in_house/ plus HLA/pMHC CSVs in supplementary_tables/.
# See README.md, "Get the data", for download links and the input inventory.
#
# Rebuild the in-house ones object from 10x counts and Change-O TCR tables.
# Run in a clean R session with the environment recorded in the companion README.
# source("Prepare_ones.R") from this repository, or source its full path.
# The result remains in `ones` and is saved separately from the original RDS.
# This builder never reads 1OS_dataset/ones.Rds. Frozen annotation inputs are
# explicitly documented in the object-preparation notes.
# Recoverable pMHC/TCR processing is reproduced; SCT is approximate and fresh
# permutation draws need not equal the original saved p-values.

## a. Paths and reproducible settings ##
# Locate this repository from source()/Rscript, or from the repository working directory.
script_dir <- local({
  source_files <- vapply(sys.frames(), function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L && !is.na(path)) path else NA_character_
  }, character(1))
  command_files <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  candidates <- c(rev(source_files[!is.na(source_files)]), command_files,
                  file.path(getwd(), "Prepare_ones.R"))
  candidates <- candidates[basename(candidates) == "Prepare_ones.R" & file.exists(candidates)]
  if (!length(candidates)) stop("Cannot locate Prepare_ones.R; source the file or run from the repository directory.")
  dirname(normalizePath(candidates[[1]], mustWork = TRUE))
})
input_dir <- file.path(script_dir, "input_data", "in_house")
helpers_dir <- file.path(script_dir, "object_preparation", "ones")
supplementary_dir <- file.path(script_dir, "supplementary_tables")
rna_features_file <- file.path(script_dir, "input_data", "reference", "in_house_rna_features.csv")
annotation_helper_file <- file.path(script_dir, "object_preparation", "load_annotations.R")
output_dir <- file.path(script_dir, "outputs", "objects", "in_house")
rebuild_sct <- tolower(Sys.getenv("ITRAP2_REBUILD_SCT", "true")) == "true"
n_permutations <- as.integer(Sys.getenv("ITRAP2_N_PERMUTATIONS", "1000"))
hto_seed <- 42L
noise_seed <- 100L
permutation_seed <- 100L
stopifnot(dir.exists(input_dir), file.exists(rna_features_file),
          file.exists(annotation_helper_file),
          is.finite(n_permutations), n_permutations > 0L)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# This separate output never replaces the saved manuscript analysis object.
output_file <- file.path(output_dir, "ones_reconstructed.Rds")

## b. Packages and private historical compatibility helpers ##
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(dplyr)
  library(tidyr)
})
future::plan("sequential")
expected_itrap2_sha <- "08843af42e32fd341c00698099d7b44c4c9f2f66"
stopifnot(identical(utils::packageDescription("ITRAP2")$RemoteSha,
                    expected_itrap2_sha))
helpers <- new.env(parent = globalenv())
helper_names <- c("rebuild_ones_raw.R", "rebuild_ones_tcr.R", "rebuild_ones_sct.R",
                  "rebuild_ones_transforms.R", "rebuild_ones_assignments.R",
                  "rebuild_ones_leaders.R")
for (helper in helper_names) sys.source(file.path(helpers_dir, helper), envir = helpers)
sys.source(annotation_helper_file, envir = helpers)
message("Building ones from raw inputs: ", format(Sys.time()))

## c. Read counts, demultiplex hashes and retain cells ##
# 1OS.R:77-127 documents Read10X, annotation, CLR and HTODemux(.99).
# The historical RNA gene list is frozen annotation, not inferred from expression.
# Singlet & percent.mt < 10 is an inferred, numerically verified retention rule.
# The experimental S1...S11 -> BC donor mapping is hardcoded in the raw helper.
ones <- helpers$rebuild_ones_raw(input_dir, rna_features_file,
                               hto_seed = hto_seed, mitochondrial_cutoff = 10)
message("Retained ", ncol(ones), " cells; ", nrow(ones[["pMHC"]]), " pMHCs.")

## d. Reconstruct alpha/beta clonotypes directly from Change-O tables ##
# Highest-UMI chain per cell, first input row on ties; historical V/J grouping
# and exact junction sequence clustering. No saved clone IDs are imported.
tcr <- helpers$rebuild_ones_tcr(input_dir, cells = Cells(ones),
                              legacy_presence_flags = TRUE)
parsing_problems <- attr(tcr, "input_parsing_problems")
for (chain in names(parsing_problems)) {
  write.table(parsing_problems[[chain]],
              file.path(output_dir, paste0(chain, "_input_parsing_problems.tsv")),
              sep = "\t", quote = TRUE, row.names = FALSE)
}
ones <- AddMetaData(ones, tcr[, setdiff(names(tcr), "cell_id"), drop = FALSE])
clone_sizes <- table(ones$clone_id)
ones$clone_size <- as.integer(clone_sizes[as.character(ones$clone_id)])
ones$clone_size[is.na(ones$clone_id)] <- 0L
# Legacy productive_* fields encode chain presence; original raw productivity
# remains available separately as productive_alpha_input/productive_beta_input.
rm(tcr, clone_sizes)

## e. Experimental annotations ##
# Full tables include the original Virus column; no separate virus join.
# Dataset prefixes select their native schemas, including HLA missing markers.
ones <- helpers$add_supplementary_annotations(ones, supplementary_dir, "in_house")

# Later sequence annotation is independently reconstructed from the exact dated
# IMGT reference used in Knock_in_validation.R; no stored leader strings copied.
leader_fasta <- file.path(script_dir, "input_data", "reference", "imgt_leaders.fasta")
ones <- AddMetaData(ones, helpers$rebuild_ones_leaders(ones@meta.data, leader_fasta))

## f. Recreate the RNA SCT assay using the recorded parameters ##
# This is approximate: the historical SCT fit/variable features are not fully
# recovered. It is separate from the exact pMHC state. No PCA/UMAP or manual
# cell-type, plotting, validation-staining annotations are invented.
if (rebuild_sct) {
  message("Rebuilding SCT (documented approximate component).")
  ones <- helpers$rebuild_ones_sct(ones)
  DefaultAssay(ones) <- "SCT"
} else {
  DefaultAssay(ones) <- "RNA"
}

## g. Reproduce historical pMHC noise/entropy behavior ##
# Reproducibility note: entropy depends on the randomly downsampled clone set
# (and its processing order), so a fresh sampling run may give different values.
# Manuscript figures use the frozen entropy values in the supplied objects.
# This reconstruction preserves that saved state using the recorded seed or
# recovered effective clone, together with the historical behavior below.
# 1OS.R documents per_clone, downsample=.5, with_weights=FALSE.
# The old helper OVERWRITES entropy on each clone, leaving the last clone.
# With this seed/order that is clone 3427_NA, reproducing all 100 saved values.
# Its implicit-assay nonzero calculation uses SCT/RNA gene IDs, making pMHC
# nonzero_ratio and composite noise_score NA. This faithfully preserves the
# saved behavior; it is not presented as a corrected noise estimator.
message("Rebuilding historical entropy.")
set.seed(noise_seed)
ones <- ITRAP2::score_pmhc_noise(ones, how = "per_clone", probs = c(.2,.4,.6,.8,1),
  downsample_rate = .5, with_weights = FALSE, slot = "counts", verbose = FALSE)

## h. Outlier-free scaling and clonal smoothing ##
# 1OS.R:224-225; all saved pMHC data and scale.data values were reproduced.
message("Scaling and smoothing pMHC counts.")
ones <- helpers$rebuild_ones_transforms(ones)

## i. Reconstruct assignments and deterministic metrics; recompute permutations ##
# Source-informed reconstruction of the saved state: mean(scale.data), Rosner
# normal tail, remove_topx=2, small clones included, BH after 5-digit rounding.
# Current literal median aggregation in 1OS.R does not replay the saved state.
# Confidence uses smoothed-cell concordance; later UMI/delta updates are separate.
# Permutations use the historical global-stability formula in background_job.R,
# which fits the saved values much more closely than the current clone-specific
# formula. Draws use a recorded new seed; original RNG state remains unknown.
message("Assigning TCR-pMHC pairs and running ", n_permutations, " permutations per clone.")
ones <- helpers$rebuild_ones_assignments(ones, skip_permutation = FALSE,
  n_permutations = n_permutations, seed = permutation_seed,
  permutation_stability = "global")

## j. Save the new object, input fingerprints and execution record ##
input_files <- c(
  file.path(input_dir, "sample_filtered_feature_bc_matrix",
            c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")),
  file.path(input_dir, "vdj-t", c("alpha_parse-select.tsv", "beta_clones_igblast-pass.tsv")),
  leader_fasta, rna_features_file, annotation_helper_file,
  file.path(supplementary_dir, c("in_house_pmhc_annotation.csv", "in_house_HLA_genotypes.csv")),
  file.path(helpers_dir, helper_names), file.path(script_dir, "Prepare_ones.R"))
stopifnot(all(file.exists(input_files)))
fingerprints <- data.frame(file = input_files,
                           bytes = file.info(input_files)$size,
                           md5 = unname(tools::md5sum(input_files)))
write.table(fingerprints, file.path(output_dir, "input_and_code_checksums.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
ones@misc$ones_reconstruction <- list(
  created = format(Sys.time(), tz = "UTC"),
  input_dir = normalizePath(input_dir), input_checksums = fingerprints,
  packages = sessionInfo(), hto_seed = hto_seed, noise_seed = noise_seed,
  permutation_seed = permutation_seed, n_permutations = n_permutations,
  sct_rebuilt = rebuild_sct, sct_exact_historical_replay = FALSE,
  reference_rds_read_by_builder = FALSE,
  annotation_note = "Complete pMHC/HLA tables supplied in supplementary_tables; RNA features supplied in input_data/reference; donor map author-confirmed",
  qc_note = "Singlet and percent.mt < 10: inferred rule, exact retained-cell match",
  entropy_note = "Historical last-clone overwrite and implicit-default-assay nonzero behavior preserved",
  omitted = "Manual cell/plot/staining labels, PCA/UMAP/clusters and unrelated cached misc objects",
  input_parsing_problems = parsing_problems)
saveRDS(ones, output_file)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Saved reconstructed ones: ", output_file)
message("The saved manuscript object was not read or modified by this builder.")
