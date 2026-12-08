# Rebuild external-method annotations from the original ITRAP/ICON CSVs.
# No reference RDS, reference labels, or cached annotation values are read.
#
# Sources: scripts/run_itrap2.R:320-326,357-360,556-579; the Barcode->pmhc
# dictionary appears at scripts/change_assigment_names.R:3. A whole-string
# recode of the joined external labels is an explicitly inferred compatibility
# step, verified against the saved target: single labels become HLA_peptide,
# while colon-combined ICON labels retain their original barcode strings.
# GIL/RAK/ELA flags follow scripts/Figures/Supl5.R:46-48,94-96,142-144.
# STEG ITRAP1 uses the same membership rule for STEGGGLAY (34 saved yes cells);
# its individual historical command was not located, so this is an inference.
#
# IMPORTANT: include_legacy_plot_flags=TRUE retains gil_specific_icon as the
# UNCORRECTED HISTORICAL DISPLAY FLAG from Supl5.R:48. That source indexes the
# ICON TCR vector using the ITRAP peptide mask. Their differing row counts
# introduce NA keys, and the resulting flag is not a valid ICON specificity
# annotation. It matches the saved values (66,875 yes), including that artifact.
# Setting the argument FALSE omits this field; it does not silently correct it.
#
# steg_specific_itrap2 is omitted: the current saved pMHC classifications imply
# 4,171 yes cells, while the stored display flag has 1,062 and differs on 3,771
# cells. Its historical generating state/command was not recovered.
#
# Usage: result <- rebuild_tenx_comparison_metadata(object@meta.data,
#          object@misc$pmhc, supplementary_dir, include_legacy_plot_flags=TRUE)
#        object <- AddMetaData(object, result)
# supplementary_dir contains the bundled ITRAP1 and ICON comparison CSVs.
# Returns only the recreated annotation columns, preserving metadata row names.

rebuild_tenx_comparison_metadata <- function(metadata, pmhc_annotation, supplementary_dir,
                                            include_legacy_plot_flags = TRUE) {
  for (pkg in c("readr", "dplyr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package: ", pkg)
  }
  stopifnot(is.data.frame(metadata), is.data.frame(pmhc_annotation),
            all(c("clone_ident", "full_tcr", "pMHC_classification") %in% names(metadata)),
            all(c("Barcode", "pmhc") %in% names(pmhc_annotation)),
            is.logical(include_legacy_plot_flags),
            length(include_legacy_plot_flags) == 1L,
            !is.na(include_legacy_plot_flags))
  files <- file.path(supplementary_dir, c("tenx_ITRAP1_comparison_input.csv", "tenx_ICON_comparison_input.csv"))
  stopifnot(all(file.exists(files)))
  itrap <- readr::read_csv(files[1], col_types = readr::cols(.default = readr::col_character()),
                           progress = FALSE)
  icon <- readr::read_csv(files[2], col_types = readr::cols(.default = readr::col_character()),
                          progress = FALSE)
  stopifnot(all(c("peptide_HLA", "cdr3_TRB", "cdr3_TRA") %in% names(itrap)),
            all(c("peptide_HLA_icon", "beta_cdr3", "alpha_cdr3") %in% names(icon)))
  itrap$peptide <- gsub(" .+", "", itrap$peptide_HLA)
  icon$peptide <- gsub(" .+", "", icon$peptide_HLA_icon)
  itrap$clone_ident <- paste(itrap$cdr3_TRB, itrap$cdr3_TRA, sep = "_")
  icon$clone_ident <- paste(icon$beta_cdr3, icon$alpha_cdr3, sep = "_")
  peptide_to_barcode <- setNames(pmhc_annotation$Barcode,
                                 gsub("-.+", "", pmhc_annotation$Barcode))
  barcode_to_pmhc <- setNames(pmhc_annotation$pmhc, pmhc_annotation$Barcode)
  stopifnot(!anyDuplicated(names(peptide_to_barcode)),
            !anyDuplicated(names(barcode_to_pmhc)),
            !anyDuplicated(itrap$clone_ident))
  itrap$itrap_classification <- dplyr::recode(itrap$peptide, !!!peptide_to_barcode)
  icon$icon_classification <- dplyr::recode(icon$peptide, !!!peptide_to_barcode)
  icon_pairs <- unique(icon[, c("clone_ident", "icon_classification")])
  icon_classes <- dplyr::summarise(
    dplyr::group_by(icon_pairs, clone_ident),
    icon_classification = paste(unique(icon_classification), collapse = ":"),
    .groups = "drop")
  out <- data.frame(row.names = rownames(metadata))
  out$itrap_classification <- itrap$itrap_classification[
    match(metadata$clone_ident, itrap$clone_ident)]
  out$icon_classification <- icon_classes$icon_classification[
    match(metadata$clone_ident, icon_classes$clone_ident)]
  # Recode complete strings; do not split or modernize compound ICON labels.
  out$itrap_classification <- dplyr::recode(out$itrap_classification, !!!barcode_to_pmhc)
  out$icon_classification <- dplyr::recode(out$icon_classification, !!!barcode_to_pmhc)
  peptides <- c(gil = "GILGFVFTL", rak = "RAKFKQLL", ela = "ELAGIGILTV")
  for (tag in names(peptides)) {
    peptide <- peptides[[tag]]
    out[[paste0(tag, "_specific_itrap1")]] <- ifelse(
      metadata$full_tcr %in% itrap$clone_ident[itrap$peptide == peptide], "yes", "no")
    out[[paste0(tag, "_specific_itrap2")]] <- ifelse(
      grepl(peptide, metadata$pMHC_classification), "yes", "no")
    if (tag != "gil") {
      out[[paste0(tag, "_specific_icon")]] <- ifelse(
        metadata$full_tcr %in% icon$clone_ident[icon$peptide == peptide], "yes", "no")
    }
  }
  if (include_legacy_plot_flags) {
    # Literal source bug; preserve mask recycling/NA indexing semantics.
    out$gil_specific_icon <- ifelse(
      metadata$full_tcr %in% icon$clone_ident[itrap$peptide == "GILGFVFTL"], "yes", "no")
  }
  out$steg_specific_itrap1 <- ifelse(
    metadata$full_tcr %in% itrap$clone_ident[itrap$peptide == "STEGGGLAY"], "yes", "no")
  attr(out, "comparison_metadata_provenance") <- list(
    input_files = normalizePath(files),
    external_labels = "raw CSV joins followed by whole-string Barcode-to-pmhc recoding; compound ICON strings retained",
    include_legacy_plot_flags = include_legacy_plot_flags,
    gil_specific_icon = if (include_legacy_plot_flags)
      "UNCORRECTED historical display flag: ICON TCRs indexed by ITRAP peptide mask (Supl5.R:48)" else "omitted",
    steg_specific_itrap1 = "same membership formula as documented peptide flags; exact historical line not located",
    omitted_fields = c("steg_specific_itrap2", if (!include_legacy_plot_flags) "gil_specific_icon"),
    omitted_steg_reason = "stored display flag disagrees with current saved pMHC classifications on 3771 cells; historical state unresolved",
    reference_values_read = FALSE)
  out
}

# Public builder API. Keep the provenance beside the new annotations.
rebuild_tenx_comparisons <- function(object, supplementary_dir,
                                    include_legacy_plot_flags = TRUE) {
  stopifnot(inherits(object, "Seurat"))
  metadata <- rebuild_tenx_comparison_metadata(
    object@meta.data, object@misc$pmhc, supplementary_dir,
    include_legacy_plot_flags = include_legacy_plot_flags)
  provenance <- attr(metadata, "comparison_metadata_provenance")
  object <- SeuratObject::AddMetaData(object, metadata = metadata)
  object@misc$tenx_comparison_rebuild <- provenance
  object
}
