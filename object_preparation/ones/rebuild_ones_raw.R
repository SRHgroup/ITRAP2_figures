# Input and HTO operations follow scripts/1OS.R:77-127. The missing Seurat
# construction is made explicit instead of overwriting the Read10X list.
# Historical RNA feature selection is an explicit frozen annotation input.
# The donor mapping is author-confirmed and hardcoded below; no assignments
# or cell-level donor labels are imported from ones.Rds.
rebuild_ones_raw <- function(input_dir, rna_features_file,
                           hto_seed = 42L, mitochondrial_cutoff = 10) {
  raw <- Seurat::Read10X(file.path(input_dir, "sample_filtered_feature_bc_matrix"))
  stopifnot(all(c("Gene Expression", "Antibody Capture") %in% names(raw)))
  for (nm in names(raw)) {
    colnames(raw[[nm]]) <- paste0("1OS_", sub("-1$", "", colnames(raw[[nm]])))
    stopifnot(!anyDuplicated(colnames(raw[[nm]])))
  }
  genes <- read.csv(rna_features_file, colClasses = "character",
                    check.names = FALSE, na.strings = "",
                    stringsAsFactors = FALSE)$gene
  # Experimental sample mapping explicitly confirmed by the author.
  donor_map <- c(S1="BC310", S2="BC311", S3="BC347", S4="BC355",
                 S5="BC356", S6="BC358", S7="BC359", S8="BC360",
                 S9="BC388", S10="BC390", S11="BC392",
                 Doublet="Doublet", Negative="Negative")
  stopifnot(!anyDuplicated(genes),
            all(genes %in% rownames(raw[["Gene Expression"]])))
  ones <- Seurat::CreateSeuratObject(
    counts = raw[["Gene Expression"]][genes, , drop = FALSE], project = "1OS"
  )
  capture <- raw[["Antibody Capture"]]
  pmhc <- capture[grepl("^sc-1OS", rownames(capture)), , drop = FALSE]
  hto <- capture[grepl("^S[0-9]+$", rownames(capture)), , drop = FALSE]
  # Seurat makes this same underscore-to-dash replacement when creating assays.
  rownames(pmhc) <- gsub("_", "-", rownames(pmhc), fixed = TRUE)
  ones[["pMHC"]] <- SeuratObject::CreateAssayObject(counts = pmhc)
  ones[["HTO"]] <- SeuratObject::CreateAssayObject(counts = hto)

  # Complete pMHC/HLA metadata is attached from supplementary CSVs by the
  # entry point after count/QC and TCR reconstruction. No Excel dependency.

  ones <- Seurat::NormalizeData(ones, assay = "HTO",
                                normalization.method = "CLR", verbose = FALSE)
  ones <- Seurat::HTODemux(ones, assay = "HTO", positive.quantile = .99,
                           seed = hto_seed, verbose = FALSE)
  ones$percent.mt <- Seurat::PercentageFeatureSet(ones, pattern = "^MT-")
  # Not present in the surviving 1OS.R: this explicit rule was inferred from
  # the reference and verified to recover exactly its 8,141 ordered cells.
  retained <- SeuratObject::Cells(ones)[
    ones$HTO_classification.global == "Singlet" &
      ones$percent.mt < mitochondrial_cutoff
  ]
  ones <- subset(ones, cells = retained)
  donor_values <- unname(donor_map[as.character(ones$HTO_classification)])
  stopifnot(!anyNA(donor_values))
  ones$BC <- factor(donor_values, levels = unname(donor_map))
  ones$HTO_classification2 <- ones$HTO_classification
  ones
}
