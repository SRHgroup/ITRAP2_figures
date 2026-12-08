# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Supplementary Figure 4: external-method assignment comparisons (10x).
# Run from this repository directory: source("SupplementaryFigure4.R").
# ITRAP2_PROJECT_ROOT can specify the repository directory when running elsewhere.
# Overall Venns use the supplied ITRAP2 comparison table, permutation p<=0.05
# and HLA matching. Peptide Venns and entropy-overlap plots use saved
# assignments with permutation p<0.05 and within-clone p<0.01.
# Heatmaps use saved clone membership, raw signals and assignment frames.

## Setup ##
project_root <- Sys.getenv('ITRAP2_PROJECT_ROOT',unset='.')
source(file.path(project_root, "SupplementaryFigure4_helper.R"), local = TRUE)
supp4_setup <- supp45_setup(4)
supp4_data <- supp45_read(supp4_setup$root)
supp4_pdf_opened <- !interactive() && grDevices::dev.cur()==1L
if(supp4_pdf_opened) grDevices::cairo_pdf(file.path(supp4_setup$output,'SupplementaryFigure4_all_panels.pdf'),onefile=TRUE,width=12,height=8)
supp4_tables <- list();supp4_descriptions <- supp4_panels <- character()
supp4_all <- supp45_pair_sets(supp4_data,'all')
supp4_three <- supp45_pair_sets(supp4_data,'at_least_3')
supp4_overall_all <- supp45_pair_sets(supp4_data,'all',historical=TRUE)
supp4_overall_three <- supp45_pair_sets(supp4_data,'at_least_3',historical=TRUE)
supp4_add('comparison_pairs',bind_rows(mutate(supp4_all,recipe='saved_historical'),mutate(supp4_three,recipe='saved_historical'),
  mutate(supp4_overall_all,recipe='archived_overall'),mutate(supp4_overall_three,recipe='archived_overall')),
  'Comparison sets with panel-specific input recipes. Pair key is beta_CDR3_alpha_CDR3_peptide.','a,b,d,e')
supp4_add('external_methods_input',supp4_data$external,'ICON/ITRAP1 paired-CDR3 inputs with clone-size mapping.','a-e')
supp4_add('historical_itrap2_metrics',supp4_data$historical,'Supplied ITRAP2 comparison input, including thresholds, HLA matches and clone sizes.','a,b')
supp4_add('saved_assignment_metrics',supp4_data$pairs,'Saved assignment records, sequence keys and assignment metrics.','a-e')
supp4_add('GEM_clone_mapping',supp4_data$md[,c('gem','donor','clone_id','clone_id_old','full_tcr','full_tcr_old','clone_size','clone_size_old','clonal_metrics_stale')],
  'Saved per-GEM sequence and clone-identity fields used by the panel-specific joins.','a-e')

## a: Method overlap across all clone sizes ##
supplementary_figure4_a <- supp4_venns('a','all')

## b: Method overlap for clones with at least three GEMs ##
supplementary_figure4_b <- supp4_venns('b','at_least_3')

## c: Donor heatmaps and method-specific assignments ##
# Join ICON/ITRAP1 peptide assignments to clone groups by paired-CDR3 identity.
supp4_pmhcs<-c('A0201_GILGFVFTL','A0201_GLCTLVAML','A2402_CYTWNQMNL','A0301_KLGGALQAK','A0301_RLRAEAQVK','A0301_RIAAWMATY',
 'A1101_IVTDFSVIK','A1101_AVFDRKSDAK','A2402_AYAQKIFKI','A2402_QYDPVAALF','B0801_RAKFKQLL','B0801_FLRGRAYGL','A2402_AYSSAGASI')
supplementary_figure4_c <- list()
for(donor_i in unique(supp4_data$md$donor)){
  md<-supp4_data$md %>% filter(donor==donor_i,!is.na(clone_id),clone_size>5)
  clones<-md %>% distinct(clone_id,clone_size) %>% arrange(desc(clone_size),clone_id) %>% pull(clone_id)
  if(nrow(md)>16000){set.seed(123);md<-md[sample(seq_len(nrow(md)),16000),]}
  md<-md %>% arrange(match(clone_id,clones),gem) %>% mutate(column_index=row_number())
  mat<-supp45_matrix(supp4_data,md$gem,supp4_pmhcs)
  supp4_add(paste0('c_',donor_i,'_raw_values'),supp45_matrix_table(mat,donor_i),'Raw UMI counts for all displayed GEMs; columns are pMHCs.','c')
  supp4_add(paste0('c_',donor_i,'_GEM_order'),md[,c('gem','clone_id','clone_id_old','full_tcr','clone_size','column_index')],
    'Heatmap GEM order, selected current clones >5 GEMs; fixed seed 123 cap16000 if needed.','c')
  for(method in c('ICON','ITRAP1','ITRAP2')){
    if(method=='ITRAP2') hit<-supp4_data$pairs %>% filter(donor==donor_i,!is.na(clone_id),!is.na(full_tcr),permutation_p<.01,within_clone_p<.001) %>% distinct(clone_id,pmhc)
    else hit<-md %>% select(clone_id,full_tcr) %>% distinct() %>% inner_join(filter(supp4_data$external,.data$method==.env$method),by='full_tcr',relationship='many-to-many') %>% distinct(clone_id,pmhc)
    bounds<-md %>% group_by(clone_id) %>% summarise(xmin=min(column_index),xmax=max(column_index),.groups='drop')
    frames<-hit %>% inner_join(bounds,by='clone_id') %>% filter(pmhc%in%supp4_pmhcs) %>% mutate(row=match(pmhc,supp4_pmhcs),method=method,donor=donor_i)
    draw<-supp45_heatmap(mat,md,paste(donor_i,method),frames=frames)
    nm<-paste('c',donor_i,method,sep='_');supplementary_figure4_c[[nm]]<-draw
    supp45_save(draw,paste0('supplementary_figure4_',nm),supp4_setup$output,9,4)
    supp4_add(paste0(nm,'_frames'),frames,'Green assignment frames calculated from selected method and current displayed clone coordinates.','c')
  }
}

## d: Entropy and overlap for clones with at least three GEMs ##
supp4_d_data <- supp45_overlaps(supp4_three,supp4_data$entropy)
supplementary_figure4_d<-supp4_scatter(supp4_d_data,'Clones with >=3 GEMs')
supp45_save(function()print(supplementary_figure4_d),'supplementary_figure4_d',supp4_setup$output,8,5)
supp4_add('d_overlap_values',supp4_d_data,'Pairwise and three-way intersections, three-method union denominator and saved entropy; >=3 GEMs.','d')

## e: Entropy and overlap across all clone sizes ##
supp4_e_data<-supp45_overlaps(supp4_all,supp4_data$entropy)
supplementary_figure4_e<-supp4_scatter(supp4_e_data,'All clone sizes')
supp45_save(function()print(supplementary_figure4_e),'supplementary_figure4_e',supp4_setup$output,8,5)
supp4_add('e_overlap_values',supp4_e_data,'Same calculation as d with all clone sizes.','e')

## Export plotting data ##
supp4_add('inputs',supp45_provenance(supp4_data,supp4_setup),'Inputs and MD5 hashes.','all')
supp4_add('package_versions',data.frame(package=supp4_setup$packages,version=vapply(supp4_setup$packages,function(p)as.character(packageVersion(p)),character(1))), 'Package versions for this run.','all')
supp4_notes<-c(
  'Venn and entropy-overlap comparisons use saved full_tcr_old and clone_size_old fields to join the supplied assignment tables. Heatmaps use clone_id and full_tcr.',
  'The overall Venn uses the supplied ITRAP2 comparison table with permutation p<=0.05 and HLA matching. Peptide Venns and entropy-overlap use saved assignments with permutation p<0.05 and within-clone p<0.01, without HLA filtering.',
  'Method-comparison inputs are supplied in supplementary_tables. The tenx_comparison_input_manifest.csv records paths, delimiters and checksums.',
  'Source tables include comparison inputs, GEM mapping, matrix values and assignment-frame geometry.',
  'Green frames mark clone-pMHC assignments.',
  'Heatmaps use raw counts with colour breaks 0,5,10. Clones with >5 GEMs are ordered by size, then clone_id; each donor is capped at 16000 GEMs with seed 123.',
  'Overlap uses the union across all three methods as denominator. An empty union is displayed as 0 and identified by unique_pairs=0 and empty_union=TRUE.',
  'Entropy is read from the saved object, including negligible negative floating-point values near zero.',
  'Method overlap measures assignment agreement, not experimental accuracy.'
)
source(file.path(supp4_setup$root,'export_supplementary_source_data.R'), local = TRUE)
supp4_index<-write_supplementary_source_tables(4,supp4_tables,supp4_descriptions,supp4_panels,supp4_setup$root,supp4_notes)
writeLines(c('# Supplementary Figure 4 reproduction',supp4_notes),file.path(supp4_setup$output,'README.md'))
writeLines(capture.output(sessionInfo()),file.path(supp4_setup$output,'sessionInfo.txt'))
stopifnot(all(supp4_d_data$ratio>=0 & supp4_d_data$ratio<=1),all(supp4_e_data$ratio>=0 & supp4_e_data$ratio<=1),
 identical(unname(tools::md5sum(supp4_data$files)),supp4_tables$SupplementaryFigure4_inputs$md5))
if(supp4_pdf_opened) grDevices::dev.off()
message('SUPPLEMENTARY_FIGURE4_COMPLETE: ',supp4_setup$output)
