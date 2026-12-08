# Shared readers for supplementary metadata used by dataset reconstruction.
# CSVs preserve the native dataset-specific schemas and contain all columns.
# True missing values are empty fields; literal "NA" labels remain text.
# All identifiers/HLA alleles are read as character to preserve leading zeros.
read_supplementary_annotations <- function(supplementary_dir,
                                           dataset = c("in_house", "tenx")) {
  dataset <- match.arg(dataset)
  files <- file.path(supplementary_dir,
                     paste0(dataset, c("_pmhc_annotation.csv", "_HLA_genotypes.csv")))
  if (!all(file.exists(files))) stop("Missing supplementary annotation files: ",
                                    paste(files[!file.exists(files)], collapse = ", "))
  tables <- lapply(files, function(path) read.csv(
    path, colClasses = "character", check.names = FALSE,
    stringsAsFactors = FALSE, na.strings = "", fileEncoding = "UTF-8"))
  names(tables) <- c("pmhc", "hla_genotypes")
  stopifnot(all(c("Barcode", "HLA", "Sequence", "pmhc") %in% names(tables$pmhc)),
            !anyNA(tables$pmhc$Barcode), !anyDuplicated(tables$pmhc$Barcode),
            "BC" %in% names(tables$hla_genotypes),
            !anyNA(tables$hla_genotypes$BC), !anyDuplicated(tables$hla_genotypes$BC))
  # All columns in both source tables are character, including pep#.
  if (dataset == "in_house") {
    stopifnot(all(c("pep#", "Virus") %in% names(tables$pmhc)),
              all(c("HLA-A1", "HLA-A2", "HLA-B1", "HLA-B2", "HLA-C1", "HLA-C2") %in%
                    names(tables$hla_genotypes)))
    tables$pmhc <- tibble::as_tibble(tables$pmhc)
  } else {
    stopifnot(all(c("peptide_virus", "epitope_type") %in% names(tables$pmhc)),
              all(c("HLA_A", "HLA_B", "HLA_C") %in% names(tables$hla_genotypes)))
  }
  tables$hla_genotypes <- tibble::as_tibble(tables$hla_genotypes)
  tables
}

add_supplementary_annotations <- function(object, supplementary_dir,
                                          dataset = c("in_house", "tenx")) {
  dataset <- match.arg(dataset)
  tables <- read_supplementary_annotations(supplementary_dir, dataset)
  stopifnot(inherits(object, "Seurat"), "pMHC" %in% names(object@assays))
  features <- rownames(object[["pMHC"]])
  if (!setequal(features, tables$pmhc$Barcode)) {
    stop("The complete pMHC annotation must cover the assay features exactly.")
  }
  # Keep the supplied complete table's row/column order and native schema.
  # Consumers join via Barcode; do not collapse/relabel virus categories.
  object@misc$pmhc <- tables$pmhc
  object@misc$hla_genotypes <- tables$hla_genotypes
  object
}
