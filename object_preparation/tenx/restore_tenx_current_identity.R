# Restore the current donor-scoped TCR metadata after the historical analysis.
# This is the previously verified metadata correction from Correct_tenx_clones.R,
# expressed as a function of the newly rebuilt object and bundled raw inputs.
# It reads no reference RDS, clone-ID lookup, audit output or cached metadata.
# The historical transforms, entropy and pMHC metrics must be calculated BEFORE
# this step, matching the current saved object's retained downstream values.
# No object is published or overwritten here; this helper returns the new object.

restore_tenx_current_identity <- function(tenx, input_dir) {
  stopifnot(inherits(tenx, 'Seurat'), dir.exists(input_dir),
            is.null(tenx@misc$clone_assignment_correction))
  original <- tenx
  raw_dir <- input_dir
  old <- original@meta.data
  stopifnot(identical(rownames(old), colnames(original)), !anyDuplicated(rownames(old)))
  eq <- function(a,b) (is.na(a)&is.na(b))|(!is.na(a)&!is.na(b)&a==b)
  input_files <- character()

  ## a. Recover the original barcodes, retaining the exact saved QC cell set ##
  barcode_tables <- lapply(c('ds1','ds2','ds4','ds3'), function(donor) {
    barcode_file <- file.path(raw_dir, donor, 'filtered_feature_bc_matrix/barcodes.tsv.gz')
    if (!file.exists(barcode_file)) barcode_file <- sub('\\.gz$', '', barcode_file)
    input_files <<- c(input_files, barcode_file)
    con <- if (grepl('\\.gz$',barcode_file)) gzfile(barcode_file) else file(barcode_file)
    raw_barcodes <- readLines(con); close(con)
    data.frame(cell_id=make.unique(paste0(donor,'_',gsub('-[0-9]+','',raw_barcodes))),
               donor=donor, original_barcode=raw_barcodes, stringsAsFactors=FALSE)
  })
  barcodes <- do.call(rbind,barcode_tables)
  stopifnot(!anyDuplicated(barcodes$cell_id))
  barcodes <- barcodes[match(rownames(old),barcodes$cell_id),]
  stopifnot(identical(barcodes$cell_id,rownames(old)), identical(barcodes$donor,old$donor))
  barcodes$suffix <- sub('^.*-','',barcodes$original_barcode)
  barcodes$namespace_status <- ifelse(barcodes$donor=='ds3' & barcodes$suffix %in% c('11','12'),
    'unresolved_ds3_11_12', ifelse(barcodes$donor=='ds2' & barcodes$suffix=='15',
    'unlinked_ds2_15','supported_suffix_mapping'))
  supported <- barcodes$namespace_status=='supported_suffix_mapping'

  ## b. Select productive highest-UMI chains by FULL barcode, first row on ties ##
  select_calls <- function(donor) {
    path <- file.path(raw_dir, donor, paste0('vdj_v1_hs_aggregated_donor',sub('ds','',donor),'_all_contig_annotations.csv'))
    input_files <<- c(input_files,path)
    raw <- read.csv(path,stringsAsFactors=FALSE)
    raw$source_row <- seq_len(nrow(raw))
    eligible <- raw %>% filter(is_cell=='True', productive=='True', v_gene!='None')
    pick <- function(chain) eligible %>% filter(.data$chain==.env$chain) %>%
      group_by(barcode) %>% slice_max(order_by=umis,n=1,with_ties=FALSE) %>% ungroup()
    a <- pick('TRA'); b <- pick('TRB')
    for (selected in list(a,b)) stopifnot(
      !anyNA(selected$v_gene), !anyNA(selected$cdr3),
      all(nzchar(selected$v_gene)),all(nzchar(selected$cdr3)),
      !any(selected$v_gene %in% c('None','NA')),!any(selected$cdr3 %in% c('None','NA')))
    message('Selected full-barcode TCR calls for ',donor)
    # Preserve the existing beta-anchored TCR definition: alpha-only GEMs have
    # no assigned clone. Their original raw contigs remain available in inputs.
    ans <- data.frame(donor=donor,original_barcode=b$barcode, stringsAsFactors=FALSE)
    for (chain in c('beta','alpha')) {
      v <- if (chain=='beta') b else a[match(b$barcode,a$barcode),]
      ans[[paste0('productive_',chain)]] <- as.logical(v$productive)
      fields <- c(v_call='v_gene',d_call='d_gene',j_call='j_gene',c_call='c_gene',junction='cdr3',umi_count='umis')
      for (field in names(fields)) ans[[paste0(field,'_',chain)]] <- v[[fields[[field]]]]
      ans[[paste0('selected_contig_',chain)]] <- v$contig_id
      ans[[paste0('selected_source_row_',chain)]] <- v$source_row
    }
    ans
  }
  calls <- do.call(rbind,lapply(paste0('ds',1:4),select_calls))
  call_key <- paste(calls$donor,calls$original_barcode,sep='|')
  stopifnot(!anyDuplicated(call_key))
  idx <- match(paste(barcodes$donor,barcodes$original_barcode,sep='|'),call_key)
  aligned <- calls[idx,]
  md <- old
  tcr_fields <- c('productive','v_call','d_call','j_call','junction','c_call','umi_count')
  changed_fields <- c(unlist(lapply(c('beta','alpha'),function(chain)paste0(tcr_fields,'_',chain))),
                      'clone_id_beta','clone_id_alpha','clone_id','clone_size','full_tcr','clone_ident')
  for (field in changed_fields) md[[paste0(field,'_old')]] <- old[[field]]
  for (chain in c('beta','alpha')) for (field in tcr_fields) {
    name <- paste0(field,'_',chain)
    md[[name]][supported] <- aligned[[name]][supported]
  }
  chain_key <- function(metadata, chain) {
    key <- paste(metadata[[paste0('v_call_',chain)]],metadata[[paste0('junction_',chain)]],sep='|')
    key[is.na(metadata[[paste0('v_call_',chain)]]) | is.na(metadata[[paste0('junction_',chain)]])] <- NA_character_
    key
  }

  ## c. Stable donor-scoped IDs, with new IDs for previously unseen chain keys ##
  # Keep each known chain's old numeric ID within its donor. New V+AA-CDR3 keys
  # receive IDs above that donor/chain's existing maximum, in byte-sorted order.
  # The donor prefix in composite clone_id prevents cross-donor collisions.
  chain_maps <- list()
  for (chain in c('beta','alpha')) {
    old_key <- chain_key(old,chain); new_key <- chain_key(md,chain)
    md[[paste0('clone_id_',chain)]] <- NA_real_
    for (donor in unique(old$donor)) {
      keep <- old$donor==donor
      existing <- unique(data.frame(key=old_key[keep], id=old[[paste0('clone_id_',chain)]][keep],stringsAsFactors=FALSE))
      existing <- existing[!is.na(existing$key)&!is.na(existing$id),]
      stopifnot(!anyDuplicated(existing$key),!anyDuplicated(existing$id))
      added_keys <- sort(setdiff(unique(new_key[keep & !is.na(new_key)]),existing$key),method='radix')
      max_id <- if(nrow(existing))max(existing$id) else 0
      added <- data.frame(key=added_keys,id=max_id+seq_along(added_keys),stringsAsFactors=FALSE)
      map <- rbind(existing,added)
      md[[paste0('clone_id_',chain)]][keep] <- map$id[match(new_key[keep],map$key)]
      map$donor <- donor; map$chain <- chain; map$previously_seen <- map$key %in% existing$key
      chain_maps[[paste(donor,chain)]] <- map
    }
  }
  md$clone_id <- paste(md$donor,md$clone_id_beta,md$clone_id_alpha,sep='_')
  md$clone_id[is.na(md$clone_id_beta)] <- NA_character_
  md$clone_ident <- paste(md$junction_beta,md$junction_alpha,sep='_')
  md$full_tcr <- md$clone_ident
  md$full_tcr[is.na(md$clone_id)] <- NA_character_
  sizes <- table(md$clone_id)
  md$clone_size <- as.integer(sizes[md$clone_id])
  new_beta <- chain_key(md,'beta'); new_alpha <- chain_key(md,'alpha')
  old_beta <- chain_key(old,'beta'); old_alpha <- chain_key(old,'alpha')
  biological_key <- function(donor,beta,alpha) {
    key <- paste(donor,beta,ifelse(is.na(alpha),'<missing_alpha>',alpha),sep='||')
    key[is.na(beta)] <- NA_character_; key
  }
  old_key <- biological_key(old$donor,old_beta,old_alpha)
  new_key <- biological_key(md$donor,new_beta,new_alpha)
  md$tcr_call_changed <- !eq(old_key,new_key)
  md$tcr_barcode_namespace_status <- barcodes$namespace_status
  md$tcr_original_barcode <- barcodes$original_barcode
  md$tcr_assignment_source <- ifelse(supported,'full_original_barcode','legacy_call_retained_unresolved_namespace')
  for (chain in c('beta','alpha')) {
    md[[paste0('tcr_selected_contig_',chain)]] <- aligned[[paste0('selected_contig_',chain)]]
    md[[paste0('tcr_selected_contig_',chain)]][!supported] <- NA_character_
  }
  both <- !is.na(old$clone_id)&!is.na(md$clone_id)
  intersection_key <- paste(old$clone_id[both],md$clone_id[both],sep='\034')
  intersection_size <- as.integer(table(intersection_key)[intersection_key])
  partition_changed <- xor(is.na(old$clone_id),is.na(md$clone_id))
  partition_changed[both] <- intersection_size!=old$clone_size[both] | intersection_size!=md$clone_size[both]
  md$clone_membership_changed <- partition_changed
  unresolved_clones <- unique(md$clone_id[!supported & !is.na(md$clone_id)])
  md$clone_contains_unresolved_namespace <- !is.na(md$clone_id) & md$clone_id %in% unresolved_clones
  md$sequence_annotations_stale <- md$tcr_call_changed
  # Existing pMHC metrics and clone-based transformed values remain historical.
  # Flag the full affected groups, including cells whose own TCR call is stable.
  md$clonal_metrics_stale <- partition_changed | md$tcr_call_changed
  # The published object received these two flags in a later finalization step.
  # Retain that column order without changing any values.
  final_flags <- c('clone_contains_unresolved_namespace','sequence_annotations_stale')
  md <- md[, c(setdiff(names(md), final_flags), final_flags), drop=FALSE]
  tenx@meta.data <- md


  mapping_cells <- data.frame(cell_id=rownames(md),donor=md$donor,
    original_barcode=barcodes$original_barcode,namespace_status=barcodes$namespace_status,
    clone_id_old=old$clone_id,clone_id_new=md$clone_id,clone_size_old=old$clone_size,clone_size_new=md$clone_size,
    TCR_key_old=old_key,TCR_key_new=new_key,TCR_call_changed=md$tcr_call_changed,
    clone_membership_changed=partition_changed,clonal_metrics_stale=md$clonal_metrics_stale,
    clone_contains_unresolved_namespace=md$clone_contains_unresolved_namespace,
    sequence_annotations_stale=md$sequence_annotations_stale,stringsAsFactors=FALSE)
  mapping <- mapping_cells %>% group_by(donor,clone_id_old,clone_id_new) %>%
    summarise(n_GEMs=n(),old_clone_size=first(clone_size_old),new_clone_size=first(clone_size_new),
      n_TCR_calls_changed=sum(TCR_call_changed),n_unresolved=sum(namespace_status!='supported_suffix_mapping'),.groups='drop')

  summary <- data.frame(metric=c('QC_GEMs_retained','old_assigned_GEMs','new_assigned_GEMs','old_clone_groups','new_clone_groups',
      'supported_TCR_calls_changed','missing_calls_recovered','stored_calls_without_own_beta_removed','assigned_TCR_keys_replaced',
      'unresolved_namespace_GEMs_retained','GEMs_with_changed_clone_membership','GEMs_with_changed_clone_size'),
    value=c(nrow(md),sum(!is.na(old$clone_id)),sum(!is.na(md$clone_id)),length(unique(na.omit(old$clone_id))),length(sizes),
      sum(md$tcr_call_changed),sum(is.na(old$clone_id)&!is.na(md$clone_id)),sum(!is.na(old$clone_id)&is.na(md$clone_id)),
      sum(both&md$tcr_call_changed),sum(!supported),sum(partition_changed),sum(!eq(old$clone_size,md$clone_size))))

  tenx@misc$clone_assignment_correction <- list(
    version='1.0-rebuilt',timestamp=format(Sys.time(),tz='UTC',usetz=TRUE),baseline_md5=NA_character_,
    original_backup=NA_character_,baseline_source="Fresh historical reconstruction from bundled Cell Ranger inputs",method='Full original barcode; productive/is_cell/V-call filters; highest UMI, first tie; beta anchor; donor+V-call+AA-CDR3 grouping',
    unresolved_policy='Retain original chain calls for ds3 suffix11/12 and ds2 suffix15; donor scope still corrected',
    clone_id_format='donor_betaID_alphaID; existing per-donor chain IDs retained where known',
    old_metadata_columns=paste0(changed_fields,'_old'),old_to_new_mapping=mapping,
    cell_mapping_file=NA_character_,cell_mapping_note='Old/new identities and provenance remain in per-GEM metadata; no external mapping file is required.',
    frozen_slots='All assay matrices and existing misc entries including noise_score; all pMHC classification/confidence/pvalues; external-method fields',
    downstream_status='Not recalculated after TCR correction. clonal_metrics_stale marks changed memberships/calls; historical pMHC metrics and clone-derived transformations may be inconsistent with corrected groups.',
    summary=summary)


  checks <- c(
    same_cells_and_order=identical(colnames(original),colnames(tenx)),
    same_assays=identical(original@assays,tenx@assays),
    same_saved_entropy=identical(original@misc$noise_score,tenx@misc$noise_score),
    old_assignments_preserved=identical(old$clone_id,md$clone_id_old),
    old_sizes_preserved=identical(old$clone_size,md$clone_size_old),
    unresolved_TCR_keys_preserved=all(eq(old_key[!supported],new_key[!supported])),
    correct_clone_sizes=identical(md$clone_size,as.integer(table(md$clone_id)[md$clone_id])),
    no_call_change_in_unresolved=all(!md$tcr_call_changed[!supported]),
    no_donor_collision=all(tapply(md$donor[!is.na(md$clone_id)],md$clone_id[!is.na(md$clone_id)],function(x)length(unique(x)))==1L),
    ID_to_sequence_bijective={p<-unique(data.frame(id=md$clone_id,key=new_key));p<-p[!is.na(p$id),];!anyDuplicated(p$id)&&!anyDuplicated(p$key)})
  for (field in setdiff(names(old),changed_fields)) checks[paste0('unchanged_',field)] <- identical(old[[field]],md[[field]])
  for (name in names(original@misc)) checks[paste0('unchanged_misc_',name)] <- identical(original@misc[[name]],tenx@misc[[name]])
  for (name in setdiff(slotNames(original),c('meta.data','misc'))) checks[paste0('unchanged_slot_',name)] <- identical(slot(original,name),slot(tenx,name))
  for (field in changed_fields) checks[paste0('saved_old_',field)] <- identical(old[[field]],md[[paste0(field,'_old')]])
  for (chain in c('alpha','beta')) for (field in tcr_fields) {
    name <- paste0(field,'_',chain)
    checks[paste0('unresolved_unchanged_',name)] <- identical(old[[name]][!supported],md[[name]][!supported])
  }
  checks['valid_Seurat_object'] <- isTRUE(validObject(tenx))
  stopifnot(all(checks),all(eq(new_key[supported],biological_key(md$donor,chain_key(aligned,'beta'),chain_key(aligned,'alpha'))[supported])))
  stopifnot(sum(md$tcr_call_changed)==11471L,sum(!supported)==19363L)
  tenx@misc$clone_assignment_correction$input_files <- normalizePath(unique(input_files))
  tenx@misc$clone_assignment_correction$invariant_checks <- checks
  message('Restored current TCR metadata; all ',length(checks),' preservation checks passed.')
  tenx
}
