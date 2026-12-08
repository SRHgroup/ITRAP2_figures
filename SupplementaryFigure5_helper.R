# Functions for Supplementary Figure 5.
# Loaded by SupplementaryFigure5.R into the same environment as the panel code.

source(file.path(project_root, 'supplementary_figure45_helpers.R'), local = TRUE)

supp5_add<-function(name,x,description,panel){stem<-paste0('SupplementaryFigure5_',name);supp5_tables[[stem]]<<-as.data.frame(x,stringsAsFactors=FALSE);supp5_descriptions[stem]<<-description;supp5_panels[stem]<<-panel}

supp5_gem_flags<-function(md,peptide,cutoff){
  # Align each saved pMHC assignment with its per-GEM p-value fields.
  keys<-paste(md$pMHC_classification,md$pMHC_pvalues,md$pMHC_wclone_pvalues,sep='|')
  unique_rows<-md[!duplicated(keys),c('pMHC_classification','pMHC_pvalues','pMHC_wclone_pvalues')]
  unique_keys<-keys[!duplicated(keys)]
  yes<-vapply(seq_len(nrow(unique_rows)),function(i){
    p<-strsplit(as.character(unique_rows$pMHC_classification[i]),':',fixed=TRUE)[[1]]
    pv<-suppressWarnings(as.numeric(strsplit(as.character(unique_rows$pMHC_pvalues[i]),':',fixed=TRUE)[[1]]))
    w<-suppressWarnings(as.numeric(strsplit(as.character(unique_rows$pMHC_wclone_pvalues[i]),':',fixed=TRUE)[[1]]))
    if(length(p)!=length(pv)||length(p)!=length(w))stop('Unaligned saved assignment fields.')
    any(sub('.*_','',p)==peptide & pv<supp5_permutation_cutoff & w<cutoff,na.rm=TRUE)
  },logical(1))
  yes[match(keys,unique_keys)]
}

