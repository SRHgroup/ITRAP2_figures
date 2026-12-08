# Shared, deterministic data/plot helpers for Supplementary Figures 4 and 5.
# Reads the saved tenx object and supplied method-comparison tables.
supp45_setup <- function(figure) {
  root <- Sys.getenv('ITRAP2_PROJECT_ROOT', unset='.')
  root <- normalizePath(root, mustWork=TRUE)
  if (!file.exists(file.path(root,'input_data/saved_objects','10x_Dataset_NOGEX_.Rds')))
    stop('Run from the repository directory, or set ITRAP2_PROJECT_ROOT to that directory.')
  packages <- c('Seurat','SeuratObject','Matrix','dplyr','tidyr','readr','tibble',
                'ggplot2','patchwork','ggvenn','ggrepel','ComplexHeatmap','circlize','svglite','ragg')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Missing packages: ',paste(missing,collapse=', '))
  suppressPackageStartupMessages({library(Seurat);library(dplyr);library(tidyr);library(ggplot2)})
  output <- file.path(root,'figures','supplementary_reproduced',paste0('SupplementaryFigure',figure))
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  list(root=root,output=output,packages=packages)
}
supp45_read <- function(root) {
  files <- c(tenx=file.path(root,'input_data/saved_objects/10x_Dataset_NOGEX_.Rds'),
    icon=file.path(root,'supplementary_tables/tenx_ICON_comparison_input.csv'),
    itrap=file.path(root,'supplementary_tables/tenx_ITRAP1_comparison_input.csv'),
    historical_itrap2=file.path(root,'supplementary_tables/tenx_ITRAP2_historical_comparison_input.tsv'),
    annotation=file.path(root,'supplementary_tables/tenx_pmhc_annotation.csv'))
  stopifnot(all(file.exists(files)))
  input_md5 <- setNames(unname(tools::md5sum(files)),names(files))
  obj <- readRDS(files['tenx'])
  annotation <- readr::read_csv(files['annotation'],show_col_types=FALSE)
  stopifnot(all(c('Barcode','pmhc','Sequence') %in% names(annotation)),!anyDuplicated(annotation$Barcode))
  md <- tibble::rownames_to_column(obj@meta.data,'gem')
  stopifnot(identical(md$gem,colnames(obj)),all(c('clone_id_old','full_tcr_old','clonal_metrics_stale')%in%names(md)))
  md$clone_id <- as.character(md$clone_id);md$clone_id_old <- as.character(md$clone_id_old)
  # Retain saved entropy without new clone sampling.
  entropy <- data.frame(Barcode=rownames(obj@misc$noise_score),entropy=obj@misc$noise_score$entropy) %>%
    left_join(annotation[,c('Barcode','pmhc','Sequence')],by='Barcode')
  icon <- readr::read_csv(files['icon'],show_col_types=FALSE) %>%
    transmute(method='ICON',full_tcr=paste(beta_cdr3,alpha_cdr3,sep='_'),
      peptide=sub(' .*','',peptide_HLA_icon),pmhc=paste(sub('.* ','',peptide_HLA_icon),peptide,sep='_'))
  itrap <- readr::read_csv(files['itrap'],show_col_types=FALSE) %>%
    transmute(method='ITRAP1',full_tcr=paste(cdr3_TRB,cdr3_TRA,sep='_'),
      peptide=sub(' .*','',peptide_HLA),pmhc=paste(sub('.* ','',peptide_HLA),peptide,sep='_'))
  external <- bind_rows(icon,itrap) %>% mutate(pair_key=paste(full_tcr,peptide,sep='_')) %>% distinct()
  # Use paired-CDR3 identity to identify clones with at least 3 GEMs.
  sizes <- md %>% filter(!is.na(clone_id),!is.na(full_tcr),productive_alpha%in%TRUE,productive_beta%in%TRUE) %>%
    group_by(full_tcr) %>% summarise(max_clone_size=max(clone_size),.groups='drop')
  external <- external %>% left_join(sizes,by='full_tcr')
  # Parallel ':' fields are expanded together, before deduplicating. Saved
  # assignment values are read from the saved per-GEM metadata.
  meta_pairs <- md %>% filter((!is.na(clone_id)&!is.na(full_tcr)) | (!is.na(clone_id_old)&!is.na(full_tcr_old)),
      !is.na(pMHC_classification),pMHC_classification!='Negative') %>%
    select(clone_id,clone_id_old,donor,full_tcr,full_tcr_old,clone_size,
      productive_alpha,productive_beta,productive_alpha_old,productive_beta_old,clone_size_old,clonal_metrics_stale,
      pMHC_classification,pMHC_pvalues,pMHC_wclone_pvalues) %>% distinct()
  fields <- c('pMHC_classification','pMHC_pvalues','pMHC_wclone_pvalues')
  split_fields <- lapply(meta_pairs[fields],function(v)strsplit(as.character(v),':',fixed=TRUE))
  lengths0 <- lengths(split_fields[[1]])
  stopifnot(all(lengths(split_fields[[2]])==lengths0),all(lengths(split_fields[[3]])==lengths0))
  pairs <- meta_pairs[rep(seq_len(nrow(meta_pairs)),lengths0),setdiff(names(meta_pairs),fields),drop=FALSE]
  pairs$pmhc <- unlist(split_fields[[1]],use.names=FALSE)
  pairs$permutation_p <- suppressWarnings(as.numeric(unlist(split_fields[[2]],use.names=FALSE)))
  pairs$within_clone_p <- suppressWarnings(as.numeric(unlist(split_fields[[3]],use.names=FALSE)))
  pairs$peptide <- sub('.*_','',pairs$pmhc)
  pairs$pair_key <- paste(pairs$full_tcr,pairs$peptide,sep='_')
  pairs <- distinct(pairs)
  # Supplied ITRAP2 table for the overall Venn and similarity comparisons.
  historical <- readr::read_delim(files['historical_itrap2'],
    col_select=c(pMHC,CDR3b,CDR3a,clone_id,pMHC_pvalues,pMHC_wclone_pvalues,`#GEMs`,peptide,tcr_pmhc,rank_p,hla_match,donor),
    show_col_types=FALSE) %>%
    transmute(method='ITRAP2',full_tcr=paste(CDR3b,CDR3a,sep='_'),pmhc=pMHC,peptide,
      pair_key=tcr_pmhc,permutation_p=pMHC_pvalues,within_clone_p=pMHC_wclone_pvalues,
      historical_clone_size=`#GEMs`,rank_p,hla_match,donor) %>% distinct()
  historical <- historical %>% left_join(sizes,by='full_tcr')
  old_sizes <- md %>% filter(!is.na(clone_id_old),!is.na(full_tcr_old),productive_alpha_old%in%TRUE,productive_beta_old%in%TRUE) %>% group_by(full_tcr_old) %>% summarise(max_clone_size_old=max(clone_size_old),.groups='drop')
  external <- external %>% left_join(old_sizes,by=c('full_tcr'='full_tcr_old'))
  list(obj=obj,md=md,annotation=annotation,entropy=entropy,external=external,pairs=pairs,
       historical=historical,files=files,input_md5=input_md5)
}
supp45_pair_sets <- function(data, cohort=c('all','at_least_3'), historical=FALSE, corrected=FALSE) {
  cohort <- match.arg(cohort)
  ext <- data$external
  if(historical) {
    own <- data$historical %>% filter(permutation_p<=.05,hla_match%in%TRUE)
    # Overall Venn eligibility uses clone sizes supplied with the comparison table.
    if(cohort=='at_least_3') own <- filter(own,historical_clone_size>=3)
  } else {
    own <- data$pairs
    if(!corrected) own <- own %>% filter(!is.na(clone_id_old),!is.na(full_tcr_old)) %>% mutate(full_tcr=full_tcr_old,clone_size=clone_size_old,productive_alpha=productive_alpha_old,productive_beta=productive_beta_old,pair_key=paste(full_tcr_old,peptide,sep='_'))
    else own <- own %>% filter(!is.na(clone_id),!is.na(full_tcr))
    own <- own %>% filter(productive_alpha%in%TRUE,productive_beta%in%TRUE,
      permutation_p<.05,within_clone_p<.01) %>% mutate(method='ITRAP2')
    if(cohort=='at_least_3') own <- filter(own,clone_size>=3)
  }
  if(cohort=='at_least_3') ext <- if(corrected) filter(ext,max_clone_size>=3) else filter(ext,max_clone_size_old>=3)
  bind_rows(ext %>% select(method,full_tcr,pmhc,peptide,pair_key),
    own %>% select(method,full_tcr,pmhc,peptide,pair_key)) %>% distinct() %>% mutate(cohort=cohort)
}
supp45_membership <- function(pairs, peptide='all') {
  z <- if(peptide=='all') pairs else filter(pairs,.data$peptide==.env$peptide)
  keys <- sort(unique(z$pair_key))
  out <- data.frame(pair_key=keys,ICON=keys%in%z$pair_key[z$method=='ICON'],
    ITRAP1=keys%in%z$pair_key[z$method=='ITRAP1'],ITRAP2=keys%in%z$pair_key[z$method=='ITRAP2'])
  out$region <- apply(out[,c('ICON','ITRAP1','ITRAP2')],1,function(x)paste(c('ICON','ITRAP1','ITRAP2')[x],collapse='&'))
  out$peptide_panel <- rep(peptide,nrow(out))
  out
}
supp45_overlaps <- function(pairs,entropy) {
  peps <- entropy$Sequence[!is.na(entropy$Sequence)]
  bind_rows(lapply(peps,function(pep){
    m <- supp45_membership(pairs,pep); n<-nrow(m)
    data.frame(peptide=pep,pmhc=entropy$pmhc[match(pep,entropy$Sequence)],
      entropy=entropy$entropy[match(pep,entropy$Sequence)],unique_pairs=n,empty_union=(n==0),
      comparison=c('ITRAP1-ITRAP2','ITRAP1-ICON','ITRAP2-ICON','overall'),
      shared=c(sum(m$ITRAP1&m$ITRAP2),sum(m$ITRAP1&m$ICON),sum(m$ITRAP2&m$ICON),sum(m$ITRAP1&m$ITRAP2&m$ICON)),
      ratio=if(n)c(sum(m$ITRAP1&m$ITRAP2),sum(m$ITRAP1&m$ICON),sum(m$ITRAP2&m$ICON),sum(m$ITRAP1&m$ITRAP2&m$ICON))/n else rep(0,4))
  }))
}
supp45_save <- function(draw,name,output,width=8,height=6,print_current=TRUE) {
  if(print_current) draw()
  for(ext in c('pdf','svg','png')) {
    p <- file.path(output,paste0(name,'.',ext))
    if(ext=='pdf') grDevices::cairo_pdf(p,width=width,height=height)
    if(ext=='svg') svglite::svglite(p,width=width,height=height)
    if(ext=='png') ragg::agg_png(p,width=width,height=height,units='in',res=300)
    tryCatch(draw(),finally=grDevices::dev.off())
  }
}
supp45_heatmap <- function(matrix,annotation,title,frames=NULL,clone_palette=NULL) {
  stopifnot(identical(colnames(matrix),annotation$gem))
  clone_levels <- unique(annotation$clone_id)
  if(is.null(clone_palette)){set.seed(3);clone_palette <- setNames(sample(grDevices::hcl.colors(length(clone_levels),'Dynamic')),clone_levels)}
  ann <- data.frame(Clone=factor(annotation$clone_id,levels=clone_levels))
  cols <- list(Clone=clone_palette)
  extra <- intersect(c('ITRAP2','ITRAP1','ICON'),names(annotation))
  for(nm in extra){ann[[nm]]<-annotation[[nm]];cols[[nm]]<-c(yes='green',no='red')}
  ht <- ComplexHeatmap::Heatmap(matrix,name='Raw UMI count',
    col=circlize::colorRamp2(c(0,5,10),c('blue','white','red')),
    cluster_rows=FALSE,cluster_columns=FALSE,show_column_names=FALSE,
    row_names_gp=grid::gpar(fontsize=8),column_title=title,column_title_gp=grid::gpar(fontsize=10),
    top_annotation=ComplexHeatmap::HeatmapAnnotation(df=ann,col=cols,show_legend=FALSE,
      annotation_name_gp=grid::gpar(fontsize=7),simple_anno_size=grid::unit(2.5,'mm')),
    use_raster=TRUE,raster_quality=3,raster_by_magick=FALSE,
    heatmap_legend_param=list(title='UMIs',title_gp=grid::gpar(fontsize=8),labels_gp=grid::gpar(fontsize=8),at=c(0,5,10),labels=c('0','5','>=10')))
  force(frames)
  function(){
    ComplexHeatmap::draw(ht)
    if(!is.null(frames)&&nrow(frames)) ComplexHeatmap::decorate_heatmap_body('Raw UMI count',{
      grid::grid.rect(x=((frames$xmin+frames$xmax)/2-.5)/ncol(matrix),
        y=1-(frames$row-.5)/nrow(matrix),width=(frames$xmax-frames$xmin+1)/ncol(matrix),
        height=1/nrow(matrix),default.units='npc',gp=grid::gpar(col='green',fill=NA,lwd=.7))
    })
  }
}
supp45_matrix <- function(data,gems,pmhcs) {
  bc <- data$annotation$Barcode[match(pmhcs,data$annotation$pmhc)]
  stopifnot(!anyNA(bc),!anyDuplicated(gems))
  mat <- as.matrix(SeuratObject::GetAssayData(data$obj,assay='pMHC',layer='counts')[bc,gems,drop=FALSE])
  rownames(mat)<-pmhcs;mat
}
supp45_matrix_table <- function(mat,panel) {
  out <- as.data.frame(t(mat),check.names=FALSE) %>% tibble::rownames_to_column('gem')
  out$panel <- panel;out
}
supp45_provenance <- function(data,setup) {
  stopifnot(identical(names(data$files),names(data$input_md5)))
  data.frame(input=names(data$files),path=unname(data$files),md5=unname(data$input_md5))
}
