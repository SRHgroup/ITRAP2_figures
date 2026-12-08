# Reconstruct the pMHC-only tenx object and RNA QC metadata from Cell Ranger inputs.
# Source: scripts/run_itrap2.R:17-53,149-150; RNA is used for QC but is not retained
# in the requested NOGEX target. No reference RDS, cell whitelist or saved counts
# are read. Tested source order is ds1, ds2, ds4, ds3.
rebuild_tenx_raw <- function(input_dir, mitochondrial_cutoff = 20,
                             minimum_rna_features = 100, verbose = TRUE) {
  donors <- c("ds1", "ds2", "ds4", "ds3")
  matrices <- metadata <- summaries <- vector("list", length(donors))
  names(matrices) <- names(metadata) <- names(summaries) <- donors
  for (donor in donors) {
    if (verbose) message("Reading raw counts for ", donor, ": ", format(Sys.time()))
    raw <- Seurat::Read10X(file.path(input_dir, donor, "filtered_feature_bc_matrix"))
    stopifnot(all(c("Gene Expression", "Antibody Capture") %in% names(raw)))
    rna <- raw[["Gene Expression"]]
    antibody <- raw[["Antibody Capture"]]
    stopifnot(identical(colnames(rna), colnames(antibody)))
    # The original script removes library suffixes before Seurat makes duplicated
    # cell names unique. Preserve .1/.2 suffixes BEFORE QC, even if the first cell
    # with the same stripped barcode is subsequently discarded.
    stripped <- paste0(donor, "_", gsub("-[0-9]+", "", colnames(rna)))
    cells <- make.unique(stripped)
    count <- Matrix::colSums(rna)
    features <- Matrix::colSums(rna > 0)
    mito <- Matrix::colSums(rna[grepl("^MT-", rownames(rna)), , drop = FALSE]) / count * 100
    keep <- mito < mitochondrial_cutoff & features > minimum_rna_features
    stopifnot(!anyNA(keep))
    md <- data.frame(orig.ident = donor, nCount_RNA = unname(count),
      nFeature_RNA = as.numeric(unname(features)), percent.mt = unname(mito),
      row.names = cells, stringsAsFactors = FALSE)
    selected <- !grepl("^CD|^PD|^HLA|^Ig|^CCR", rownames(antibody))
    pmhc <- antibody[selected, keep, drop = FALSE]
    rownames(pmhc) <- gsub("_", "-", rownames(pmhc), fixed = TRUE)
    colnames(pmhc) <- cells[keep]
    matrices[[donor]] <- pmhc
    metadata[[donor]] <- md[keep, , drop = FALSE]
    summaries[[donor]] <- data.frame(donor = donor, input_cells = ncol(rna),
      stripped_barcodes = length(unique(stripped)), retained_cells = sum(keep),
      rna_features = nrow(rna), pmhc_features = nrow(pmhc))
    rm(raw, rna, antibody, pmhc)
    invisible(gc())
  }
  stopifnot(all(vapply(matrices, function(m)
    identical(rownames(m), rownames(matrices[[1]])), logical(1))))
  counts <- do.call(cbind, matrices)
  md <- do.call(rbind, unname(metadata))
  stopifnot(identical(colnames(counts), rownames(md)), !anyDuplicated(rownames(md)))
  tenx <- Seurat::CreateSeuratObject(counts = counts, assay = "pMHC",
    project = "SeuratProject", names.field = 1, names.delim = "_")
  # Creation lowercases the key by default; the historical assay kept this case.
  SeuratObject::Key(tenx[["pMHC"]]) <- "pMHC_"
  # The saved NOGEX object contains RNA QC summaries, not pMHC count-summary
  # columns. Every supplied value here is independently calculated from raw RNA.
  tenx@meta.data <- md
  SeuratObject::Idents(tenx) <- factor(md$orig.ident,
                                      levels = sort(unique(md$orig.ident)))
  tenx@misc$tenx_raw_rebuild <- list(
    donor_order = donors, mitochondrial_cutoff = mitochondrial_cutoff,
    minimum_rna_features_exclusive = minimum_rna_features,
    barcode_rule = "Strip -library suffix; donor prefix; make.unique before QC",
    input_summary = do.call(rbind, unname(summaries)))
  tenx
}
