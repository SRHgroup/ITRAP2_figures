# Reconstruct tenx TCR metadata directly from the four donor contig CSVs.
# Provenance: scripts/run_itrap2.R:58-140,556 (private definitions below).
# Frozen TCR-definition SHA-256: 54e8d54433760685605bbad561e55ebc2aa2b5850009c5b0e90d5d88894b61de
# Independently verified numeric IDs, V/D/J/C calls, AA junctions and UMIs
# match all 208,589 reference cells with dplyr 1.1.3 C ordering. No reference
# metadata, ID mapping, or saved assignments are used by this helper.
# The original recipe strips library suffixes BEFORE highest-UMI selection;
# the first input contig wins a UMI tie. It numbers V-call + AA-CDR3 groups
# separately in each donor and chain. Only cell IDs receive donor prefixes.
# Therefore numeric composite clone IDs can collide across different donors
# and TCRs; preserving these IDs is deliberate historical compatibility.
# No high_confidence, full_length, or J-call filter/grouping is added.
#
# input_dir contains ds1/, ds2/, ds3/, ds4/. Optional cells must be the actual
# count-object names after make.unique() and QC, in their required order.
# Returns metadata including cell_id; exclude cell_id when calling AddMetaData.
# clone_size is deliberately left to the caller: count unprefixed clone_id
# globally AFTER QC/cell alignment, retaining NA for missing clone_id. This
# reproduces all saved sizes; donor-scoped or pre-QC counts do not.

rebuild_tenx_tcr <- local({
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Required R package: dplyr")
  historical <- new.env(parent = asNamespace("dplyr"))
  evalq({
    rename_cols <- c(
      'barcode'="cell_id", "productive"="productive",
      "v_gene"="v_call", "d_gene"="d_call", "j_gene"="j_call", 
      "junction"="junction",  "c_gene"="c_call",  "umis"="umi_count"
    )
    
    filter_highest_umi_with_ties <- function(sub_df) {
      sub_df %>%
        group_by(barcode) %>%
        slice_max(order_by = umis, n = 1, with_ties = FALSE) %>%
        ungroup()
    }
    
    process_tcr <- function(df) {
      df <- df %>% 
        filter(is_cell == 'True') %>%
        filter(v_gene != 'None' & productive == 'True') %>%
        mutate(barcode = gsub('-[0-9]+', '', barcode))
      # Splitting the dataframe into two based on the chain type
      df_TRA <- df %>% filter(chain == "TRA") %>% filter_highest_umi_with_ties()
      df_TRB <- df %>% filter(chain == "TRB") %>% filter_highest_umi_with_ties()
      
      df_TRA$junction <- df_TRA$cdr3
      df_TRA <- df_TRA[,names(rename_cols)]
      colnames(df_TRA) <- recode(colnames(df_TRA), !!!rename_cols)
      df_TRA$locus <- 'TRA'
      df_TRB$junction <- df_TRB$cdr3
      df_TRB <- df_TRB[,names(rename_cols)]
      colnames(df_TRB) <- recode(colnames(df_TRB), !!!rename_cols)
      df_TRB$locus <- 'TRB'
      
      df_TRA <- df_TRA %>% mutate(combined = paste(v_call, junction, sep = "_")) %>%
        group_by(combined) %>%
        mutate(clone_id = cur_group_id()) %>%
        ungroup() %>%
        select(-combined)
      df_TRA$locus <- NULL
      colnames(df_TRA)[colnames(df_TRA) != 'cell_id'] <- paste(colnames(df_TRA)[colnames(df_TRA) != 'cell_id'], 'alpha', sep='_')
      
      df_TRB <- df_TRB %>% mutate(combined = paste(v_call, junction, sep = "_")) %>%
        group_by(combined) %>%
        mutate(clone_id = cur_group_id()) %>%
        ungroup() %>%
        select(-combined)
      df_TRB$locus <- NULL
      colnames(df_TRB)[colnames(df_TRB) != 'cell_id'] <- paste(colnames(df_TRB)[colnames(df_TRB) != 'cell_id'], 'beta', sep='_')
      
      df_TR <- left_join(df_TRB, df_TRA, by='cell_id') 
      df_TR$clone_id <- paste(df_TR$clone_id_beta, df_TR$clone_id_alpha, sep='_')
      df_TR$clone_id[is.na(df_TR$clone_id_beta)] <- NA
      # Combining the filtered dataframes back together
      return(df_TR)
    }
  }, envir = historical)
  function(input_dir, cells = NULL) {
    old <- options(dplyr.legacy_locale = FALSE)
    on.exit(options(old), add = TRUE)
    tables <- lapply(1:4, function(n) {
      donor <- paste0("ds", n)
      csv_file <- file.path(input_dir, donor,
        paste0("vdj_v1_hs_aggregated_donor", n, "_all_contig_annotations.csv"))
      raw <- utils::read.csv(csv_file, stringsAsFactors = FALSE)
      stopifnot(all(c("barcode", "is_cell", "productive", "chain", "v_gene",
                      "d_gene", "j_gene", "c_gene", "cdr3", "umis") %in% names(raw)))
      result <- as.data.frame(historical$process_tcr(raw))
      result$cell_id <- paste0(donor, "_", gsub("-[0-9]+", "", result$cell_id))
      stopifnot(!anyDuplicated(result$cell_id))
      result
    })
    out <- do.call(rbind, tables)
    stopifnot(!anyDuplicated(out$cell_id))
    if (!is.null(cells)) {
      stopifnot(is.character(cells), !anyNA(cells), !anyDuplicated(cells))
      out <- out[match(cells, out$cell_id), , drop = FALSE]
      out$cell_id <- cells
    }
    rownames(out) <- out$cell_id
    # Saved metadata uses logical flags and numeric (double) chain IDs/UMIs,
    # consistent with later TSV import rather than read.csv's original types.
    # Only representation is normalized; no productive values are inferred.
    for (chain in c("alpha", "beta")) {
      out[[paste0("productive_", chain)]] <- as.logical(out[[paste0("productive_", chain)]])
      out[[paste0("clone_id_", chain)]] <- as.numeric(out[[paste0("clone_id_", chain)]])
      out[[paste0("umi_count_", chain)]] <- as.numeric(out[[paste0("umi_count_", chain)]])
    }
    # Explicit compatibility: full_tcr is missing without clone_id in the
    # saved target, although the literal line140 post-join paste gives NA_NA.
    # clone_ident (line556) keeps that literal paste for every count cell.
    out$clone_ident <- paste(out$junction_beta, out$junction_alpha, sep = "_")
    out$full_tcr <- out$clone_ident
    out$full_tcr[is.na(out$clone_id)] <- NA_character_
    out
  }
})
