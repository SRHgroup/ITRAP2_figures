# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Supplementary Figure 5: method yield, sequence similarity, and example heatmaps.
# Run from this repository directory: source("SupplementaryFigure5.R").
# ITRAP2_PROJECT_ROOT can specify the repository directory when running elsewhere.
# Panel a uses supplied TCR sequence-similarity values, which are distinct from
# the pMHC signal-separation metric. Panels b/c use saved assignment tables,
# raw pMHC counts and paired-CDR3 membership.

## Setup ##
project_root<-Sys.getenv('ITRAP2_PROJECT_ROOT',unset='.')
source(file.path(project_root, "SupplementaryFigure5_helper.R"), local = TRUE)
supp5_setup<-supp45_setup(5);supp5_data<-supp45_read(supp5_setup$root)
supp5_pdf_opened<-!interactive()&&grDevices::dev.cur()==1L
if(supp5_pdf_opened) grDevices::cairo_pdf(file.path(supp5_setup$output,'SupplementaryFigure5_all_panels.pdf'),onefile=TRUE,width=10,height=8)
supp5_tables<-list();supp5_descriptions<-supp5_panels<-character()
supp5_similarity_file<-file.path(supp5_setup$root,'supplementary_tables/tenx_TCR_similarity_input.csv')
stopifnot(file.exists(supp5_similarity_file))
supp5_data$files<-c(supp5_data$files,delta_similarity=supp5_similarity_file)
supp5_data$input_md5<-c(supp5_data$input_md5,delta_similarity=unname(tools::md5sum(supp5_similarity_file)))
supp5_similarity<-readr::read_delim(supp5_similarity_file,delim=' ',show_col_types=FALSE)
stopifnot(nrow(readr::problems(supp5_similarity))==0,!anyDuplicated(supp5_similarity[c('method','Sequence')]))
supp5_add('external_delta_similarity_input',supp5_similarity,'Supplied TCR sequence-similarity results used for panel a.','a')
supp5_add('external_comparison_pairs',supp5_data$external,'Supplied ICON/ITRAP1 paired-CDR3 assignments with clone-size mapping.','a,b,c')
supp5_add('historical_itrap2_metrics',supp5_data$historical,'Supplied ITRAP2 comparison input, including p-values, rank, HLA matching and clone size.','a')

## a: Assignment yield and TCR sequence similarity ##
# TCR similarity determines pMHC order. Pair counts use supplied ICON/ITRAP1
# assignments and ITRAP2 records with p<0.01, rank==1 and HLA matching.
# The similarity-table n_clones field is exported separately from these counts.
supp5_sim<-supp5_similarity %>% left_join(supp5_data$annotation[,c('Sequence','pmhc')],by='Sequence') %>%
 mutate(Method=recode(method,icon='ICON',itrap='ITRAP1',itrap2='ITRAP2'))
stopifnot(!anyNA(supp5_sim$pmhc),all(is.finite(supp5_sim$delta)))
supp5_pmhc_order<-filter(supp5_sim,Method=='ITRAP2') %>% arrange(desc(delta)) %>% pull(pmhc)
supp5_counts<-bind_rows(supp5_data$external %>% filter(pmhc%in%supp5_pmhc_order) %>% count(method,pmhc,name='n_pairs') %>% rename(Method=method),
 supp5_data$historical %>% filter(hla_match%in%TRUE,permutation_p<.01,rank_p==1,pmhc%in%supp5_pmhc_order) %>% count(method,pmhc,name='n_pairs') %>% rename(Method=method))
supp5_a_values<-supp5_sim %>% left_join(supp5_counts,by=c('Method','pmhc')) %>% mutate(n_pairs=replace_na(n_pairs,0L))
supp5_means<-supp5_a_values %>% group_by(Method) %>% summarise(delta=mean(delta),n_pairs=mean(n_pairs),.groups='drop') %>% mutate(pmhc='mean',Sequence=NA_character_,method=NA_character_,n_clones=NA_real_)
supp5_a_values<-bind_rows(supp5_a_values,supp5_means) %>% mutate(pmhc=factor(pmhc,levels=c(supp5_pmhc_order,'mean')),Method=factor(Method,levels=c('ITRAP2','ITRAP1','ICON')))
supp5_baseline<-min(supp5_a_values$delta)
supp5_a_values<-supp5_a_values %>% mutate(delta_display=delta-supp5_baseline,pair_count_display=-n_pairs)
supp5_palette<-c(ITRAP2='#F8766D',ITRAP1='#00BA38',ICON='#619CFF')
supp5_a_counts<-ggplot(supp5_a_values,aes(pmhc,pair_count_display,fill=Method))+geom_col(position='dodge')+
 coord_flip()+scale_y_continuous(labels=abs)+scale_fill_manual(values=supp5_palette)+theme_classic()+
 labs(x=NULL,y='Assigned pairs')+theme(legend.position='none',axis.text.y=element_text(size=8))
supp5_a_similarity<-ggplot(supp5_a_values,aes(pmhc,delta_display,fill=Method))+geom_col(position='dodge')+
 coord_flip()+scale_y_continuous(breaks=c(round(supp5_baseline,2),seq(0,1.4,.2))-supp5_baseline,labels=function(x)format(round(x+supp5_baseline,2),trim=TRUE))+scale_fill_manual(values=supp5_palette)+theme_classic()+
 labs(x=NULL,y='Delta TCR sequence similarity')+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank())
supplementary_figure5_a<-patchwork::wrap_plots(supp5_a_counts,supp5_a_similarity,nrow=1,widths=c(1.2,1))
supp45_save(function()print(supplementary_figure5_a),'supplementary_figure5_a',supp5_setup$output,10,9)
supp5_add('a_bar_values',supp5_a_values,'Assignment counts and supplied similarity values; mean rows, negative count display, shifted baseline explicitly retained.','a')

## b: Peptide-specific method overlap ##
supp5_three<-supp45_pair_sets(supp5_data,'at_least_3')
supp5_b_values<-supp45_overlaps(supp5_three,supp5_data$entropy)
supp5_b_order<-supp5_b_values %>% filter(comparison=='ITRAP1-ITRAP2') %>% arrange(desc(ratio),match(peptide,supp5_data$entropy$Sequence)) %>% pull(peptide)
supp5_comparison_order<-c('ITRAP1-ITRAP2','ITRAP1-ICON','ITRAP2-ICON','overall')
supp5_b_matrix<-matrix(supp5_b_values$ratio[match(as.vector(outer(supp5_b_order,supp5_comparison_order,paste,sep='|')),paste(supp5_b_values$peptide,supp5_b_values$comparison,sep='|'))]*100,
 nrow=length(supp5_b_order),dimnames=list(supp5_b_order,supp5_comparison_order))
supp5_b_rows<-filter(supp5_b_values,comparison=='overall') %>% arrange(match(peptide,supp5_b_order)) %>% mutate(row_index=row_number(),unique_pairs_display=pmin(unique_pairs,2500))
supplementary_figure5_b<-ComplexHeatmap::Heatmap(supp5_b_matrix,name='Overlap %',cluster_rows=FALSE,cluster_columns=FALSE,row_names_side='left',
 col=circlize::colorRamp2(c(0,10,20,40,100),c('blue','white','pink','red','brown')),
 heatmap_legend_param=list(title='Overlap (%)',title_gp=grid::gpar(fontsize=8),labels_gp=grid::gpar(fontsize=8)),
 row_names_gp=grid::gpar(fontsize=8),column_names_gp=grid::gpar(fontsize=8),column_title='Assignment overlap: clones with >=3 GEMs',
 left_annotation=ComplexHeatmap::rowAnnotation(`Distinct pairs`=ComplexHeatmap::anno_barplot(supp5_b_rows$unique_pairs_display,gp=grid::gpar(fill='grey50'),axis_param=list(direction='reverse',at=c(0,400,800),labels_rot=0,gp=grid::gpar(fontsize=6))),width=grid::unit(2,'cm'),annotation_name_gp=grid::gpar(fontsize=9),annotation_name_offset=grid::unit(7,'mm')),
 right_annotation=ComplexHeatmap::rowAnnotation(Entropy=ComplexHeatmap::anno_barplot(supp5_b_rows$entropy,gp=grid::gpar(fill='black'),axis_param=list(labels_rot=0,gp=grid::gpar(fontsize=7))),width=grid::unit(2,'cm'),annotation_name_gp=grid::gpar(fontsize=9),annotation_name_offset=grid::unit(7,'mm')))
supp45_save(function()ComplexHeatmap::draw(supplementary_figure5_b),'supplementary_figure5_b',supp5_setup$output,8,11)
supp5_add('b_comparison_pairs',supp5_three,'Comparison set for clones with >=3 GEMs; distinct beta-alpha-peptide keys.','b')
supp5_add('b_overlap_values',supp5_b_values,'Pairwise and all-three intersections divided by three-method union; saved entropy retained.','b')
supp5_add('b_row_order',supp5_b_rows,'Heatmap row order and sidebars; counts above2500 clipped only for display.','b')

## c: Raw signals and method assignments for three peptides ##
# Filter assignments at within-clone p<0.001 and permutation p<0.05.
# Source tables also record assignment flags at within-clone p<0.01.
supp5_within_cutoff<-.001;supp5_permutation_cutoff<-.05
supp5_peptides<-c(c1='GILGFVFTL',c2='RAKFKQLL',c3='ELAGIGILTV')
supp5_pmhcs<-c('A0201_ELAGIGILTV','A0201_GILGFVFTL','B0801_RAKFKQLL')
supplementary_figure5_c<-list();supp5_cutoff_audit<-list();supp5_flag_audit<-list()
for(tag in names(supp5_peptides)){
 pep<-supp5_peptides[[tag]];md<-supp5_data$md
 md$ITRAP2<-ifelse(grepl(pep,md$pMHC_classification,fixed=TRUE),'yes','no')
 for(method in c('ITRAP1','ICON'))md[[method]]<-ifelse(md$full_tcr%in%supp5_data$external$full_tcr[supp5_data$external$method==method & supp5_data$external$peptide==pep],'yes','no')
 selected_clones<-unique(md$clone_id[!is.na(md$clone_id)&(md$ITRAP2=='yes'|md$ITRAP1=='yes'|md$ICON=='yes')])
 md<-md %>% filter(clone_id%in%selected_clones)
 # Limit the display to 10000 GEMs using seed 123.
 if(nrow(md)>10000){set.seed(123);md<-md[sample(seq_len(nrow(md)),10000),]}
 flags001<-supp5_gem_flags(md,pep,.001);flags01<-supp5_gem_flags(md,pep,.01)
 supp5_cutoff_audit[[tag]]<-data.frame(panel=tag,peptide=pep,gem=md$gem,clone_id=md$clone_id,
    within_001=flags001,within_01=flags01,permutation_cutoff=supp5_permutation_cutoff)
 old_flag_name<-paste0(c(GILGFVFTL='gil',RAKFKQLL='rak',ELAGIGILTV='ela')[[pep]],'_specific_icon')
 supp5_flag_audit[[tag]]<-data.frame(panel=tag,gem=md$gem,clone_id=md$clone_id,full_tcr=md$full_tcr,
    old_ICON_flag=as.character(md[[old_flag_name]]),reconstructed_ICON_flag=md$ICON)
 for(state in c('original','filtered')){
   display<-md
   if(state=='filtered')display$ITRAP2<-ifelse(flags001,'yes','no')
   clone_order<-display %>% group_by(clone_id) %>% summarise(ITRAP2=any(ITRAP2=='yes'),ITRAP1=any(ITRAP1=='yes'),ICON=any(ICON=='yes'),.groups='drop') %>%
      arrange(ITRAP2,ITRAP1,ICON,clone_id) %>% pull(clone_id)
   display<-display %>% arrange(match(clone_id,clone_order),gem) %>% mutate(column_index=row_number())
   mat<-supp45_matrix(supp5_data,display$gem,supp5_pmhcs)
   title<-if(state=='original')paste(pep,'saved assignments, no additional filter') else paste(pep,'within-clone p < 0.001; permutation p < 0.05')
   draw<-supp45_heatmap(mat,display,title)
   name<-paste(tag,state,sep='_');supplementary_figure5_c[[name]]<-draw
   supp45_save(draw,paste0('supplementary_figure5_',name),supp5_setup$output,10,4)
   supp5_add(paste0(name,'_raw_values'),supp45_matrix_table(mat,name),'Raw UMI counts for displayed GEMs; no denoising re-estimated.','c')
   supp5_add(paste0(name,'_GEM_order'),display[,c('gem','donor','clone_id','clone_id_old','full_tcr','full_tcr_old','column_index','ITRAP2','ITRAP1','ICON')],
     'Displayed clone groups and method-specific GEM assignment flags.','c')
 }
}
supp5_add('c_threshold_label_audit',bind_rows(supp5_cutoff_audit),'Per-GEM assignment flags at within-clone cutoffs 0.001 and 0.01, both with permutation p<0.05.','c')
supp5_add('c_ICON_flag_audit',bind_rows(supp5_flag_audit),'Saved ICON flags and peptide-specific flags calculated from ICON paired-CDR3 membership.','c')

## Export plotting data ##
supp5_add('inputs',supp45_provenance(supp5_data,supp5_setup),'Inputs and MD5 hashes.','all')
supp5_add('package_versions',data.frame(package=supp5_setup$packages,version=vapply(supp5_setup$packages,function(p)as.character(packageVersion(p)),character(1))), 'Package versions for this run.','all')
supp5_notes<-c(
  'Method-comparison and TCR-similarity inputs are supplied in supplementary_tables; paths, delimiters and checksums are recorded in tenx_comparison_input_manifest.csv.',
  'Panel a uses supplied TCR sequence-similarity values. The similarity calculation is upstream of this plotting script; the complete input table is exported.',
  'TCR similarity delta is distinct from pMHC signal separation. The right-hand bar baseline is the observed minimum similarity delta; unshifted values and display coordinates are exported.',
  'Panel a counts ICON/ITRAP1 assignments and ITRAP2 HLA-matched records with permutation p<0.01 and rank 1. These counts can differ from n_clones in the separately supplied similarity table.',
  'Panel b uses full_tcr_old and clone_size_old fields for comparison keys and the >=3 GEM filter. Pairwise and three-way intersections use the union across all three methods as denominator.',
  'Panel c uses clone_id and paired-CDR3 membership with saved per-GEM assignments and p-values. External method flags require matching peptide and paired-CDR3 identity.',
  'Filtered panel c uses within-clone p<0.001 and permutation p<0.05. Source tables also provide per-GEM flags for a within-clone cutoff of 0.01.',
  'Panel c is capped at 10000 GEMs with seed 123, then ordered by clone-group method flags and clone_id. Matrix and GEM-order tables specify the displayed cells.',
  'An empty three-method union is displayed as 0 and identified by unique_pairs=0 and empty_union=TRUE.',
  'Entropy is read from the saved object. Method overlap measures assignment agreement, not experimental validation.'
)
source(file.path(supp5_setup$root,'export_supplementary_source_data.R'), local = TRUE)
supp5_index<-write_supplementary_source_tables(5,supp5_tables,supp5_descriptions,supp5_panels,supp5_setup$root,supp5_notes)
writeLines(c('# Supplementary Figure 5 reproduction',supp5_notes),file.path(supp5_setup$output,'README.md'))
writeLines(capture.output(sessionInfo()),file.path(supp5_setup$output,'sessionInfo.txt'))
stopifnot(all(supp5_b_values$ratio>=0 & supp5_b_values$ratio<=1),identical(unname(tools::md5sum(supp5_data$files)),supp5_tables$SupplementaryFigure5_inputs$md5))
if(supp5_pdf_opened)grDevices::dev.off()
message('SUPPLEMENTARY_FIGURE5_COMPLETE: ',supp5_setup$output)
