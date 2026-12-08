# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Supplementary Figure 3: outlier-detection and permutation diagnostics.
# Run from this repository directory: source("SupplementaryFigure3.R").
# ITRAP2_PROJECT_ROOT can specify the repository directory when running elsewhere.
# Reads saved ones/tenx objects and the bundled donor-pMHC bulk-reference table.
# Prints panels a-e and exports the panel graphics and numerical source tables.

## Setup ##
project_root <- normalizePath(Sys.getenv('ITRAP2_PROJECT_ROOT', unset='.'), mustWork=TRUE)
source(file.path(project_root, "SupplementaryFigure3_helper.R"), local = TRUE)
sup3_repo <- project_root
sup3_output <- file.path(project_root,'figures','supplementary_reproduced','SupplementaryFigure3')
dir.create(sup3_output, recursive=TRUE, showWarnings=FALSE)
sup3_packages <- c('Seurat','SeuratObject','ITRAP2','dplyr','tidyr','tibble','readr',
                  'ggplot2','patchwork','cowplot','extRemes','Matrix','svglite','ragg')
sup3_missing <- sup3_packages[!vapply(sup3_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(sup3_missing)) stop('Missing packages: ',paste(sup3_missing,collapse=', '))
suppressPackageStartupMessages({library(Seurat);library(ITRAP2);library(dplyr)
  library(tidyr);library(tibble);library(ggplot2);library(patchwork)})
sup3_files <- c(ones=file.path(project_root,'input_data/saved_objects','ones.Rds'),
  tenx=file.path(project_root,'input_data/saved_objects','10x_Dataset_NOGEX_.Rds'),
  bulk_reference=file.path(sup3_repo,'supplementary_tables','Figure4cde_bulk_reference.csv'))
if(!all(file.exists(sup3_files))) stop('Missing input: ',paste(sup3_files[!file.exists(sup3_files)],collapse=', '))
sup3_input_md5 <- tools::md5sum(sup3_files)
ones <- readRDS(sup3_files['ones'])
tenx <- readRDS(sup3_files['tenx'])
expected_r <- readr::read_csv(sup3_files['bulk_reference'],show_col_types=FALSE)
pmhc_overlap <- intersect(ones@misc$pmhc$pmhc,unique(expected_r$pMHC_classification))
stopifnot(inherits(ones,'Seurat'),inherits(tenx,'Seurat'),
  !anyDuplicated(expected_r[c('BC','pMHC_classification')]))
for(o in list(ones,tenx)) stopifnot(all(c('clone_id','clone_size','pMHC_classification',
  'pMHC_pvalues','pMHC_wclone_pvalues') %in% names(o@meta.data)),
  all(c('Barcode','pmhc') %in% names(o@misc$pmhc)),
  !anyDuplicated(o@misc$pmhc$Barcode), !anyDuplicated(o@misc$pmhc$pmhc))
rm(o)
RNGkind('Mersenne-Twister','Inversion','Rejection')
sup3_seed <- 100L
sup3_n_permutations <- 1000L
sup3_p_offset <- .001
sup3_theme <- theme_classic(base_size=10) + theme(plot.title=element_text(size=10),
  strip.background=element_blank(),strip.text=element_text(face='bold'))
sup3_hla_gene <- c(A='#0072B2',B='#E69F00',C='#009E73')
sup3_hla <- c(A0101='#D55E00',A0201='#0072B2',A0301='#E69F00',A1101='#000000',
  A2402='#009E73',B0702='#F0E442',B0801='#CC79A7',B1501='#999933',B3501='#56B4E9',
  B4001='#882255',C0702='#44AA99')
sup3_tables <- list(); sup3_descriptions <- sup3_panels <- character()
sup3_batch_device <- !interactive() && grDevices::dev.cur()==1L
if(sup3_batch_device) grDevices::pdf(file.path(sup3_output,'SupplementaryFigure3_panels.pdf'),width=10,height=8)

## a: Mean smoothed signal across pMHCs for the four labelled example clones ##
# Use four selected clone-pMHC examples and their saved smoothed signals.
# The GEV curve uses fitted location, scale and shape parameters.
sup3_a_examples <- data.frame(clone_id=c('1475_627','3550_558','3228_1291','2369_218'),
  target_pmhc=c('A0101_VTEHDTLLY','C0702_FRCPRRFCF','B0702_YPRNPTEQGNI','B0801_ELKRKMIYM'))
sup3_a_signal <- sup3_a_curves <- sup3_a_parameters <- list()
sup3_a_plots <- lapply(seq_len(nrow(sup3_a_examples)),function(i) {
  id <- sup3_a_examples$clone_id[i]; target <- sup3_a_examples$target_pmhc[i]
  ix <- which(as.character(ones$clone_id)==id)
  if(!length(ix)) stop('Missing example clone ',id)
  m <- SeuratObject::GetAssayData(ones,assay='pMHC',layer='scale.data')[,ix,drop=FALSE]
  x <- rowMeans(m)
  ann <- setNames(ones@misc$pmhc$pmhc,ones@misc$pmhc$Barcode)
  dat <- data.frame(clone_id=id,n_gems=length(ix),Barcode=names(x),pmhc=unname(ann[names(x)]),
    mean_smoothed_signal=as.numeric(x),target_pmhc=target,is_target=unname(ann[names(x)])==target)
  stopifnot(sum(dat$is_target)==1L,all(is.finite(x)))
  fit <- extRemes::fevd(as.numeric(x))
  par <- fit$results$par
  stopifnot(is.finite(par['scale']),par['scale']>0)
  curve <- data.frame(clone_id=id,x=seq(min(x),max(x),length.out=10000))
  curve$density <- extRemes::devd(curve$x,loc=par['location'],scale=par['scale'],shape=par['shape'],type='GEV')
  curve$count_scale <- curve$density * length(x) * .5
  sup3_a_signal[[i]] <<- dat; sup3_a_curves[[i]] <<- curve
  sup3_a_parameters[[i]] <<- data.frame(clone_id=id,n_gems=length(ix),n_pmhcs=length(x),
    target_pmhc=target,location=unname(par['location']),scale=unname(par['scale']),
    shape=unname(par['shape']),binwidth=.5,convergence=fit$results$convergence)
  ggplot(dat,aes(mean_smoothed_signal)) + geom_histogram(binwidth=.5,fill='lightblue',colour='black') +
    geom_line(data=curve,aes(x,count_scale),inherit.aes=FALSE,colour='red',linewidth=.65) +
    geom_vline(xintercept=dat$mean_smoothed_signal[dat$is_target],colour='red',linetype='dashed') +
    labs(x='Mean smoothed pMHC signal',y='Count',title=paste0('Clone ',id,'; ',length(ix),' GEMs'),subtitle=target) +
    sup3_theme + theme(plot.subtitle=element_text(colour='red',size=9))
})
SupplementaryFigure3_a <- patchwork::wrap_plots(sup3_a_plots,ncol=2)
print(SupplementaryFigure3_a);sup3_save(SupplementaryFigure3_a,'a',7,5)
sup3_add_table('a_signal',bind_rows(sup3_a_signal),'Mean saved scale.data signal across every pMHC for four example clones; is_target gives the red-line position.','a')
sup3_add_table('a_density',bind_rows(sup3_a_curves),'GEV density curve using the fitted scale; count_scale equals density times number of pMHCs times histogram bin width.','a')
sup3_add_table('a_parameters',bind_rows(sup3_a_parameters),'GEV fitted parameters, optimizer convergence, clone sizes and histogram bin width.','a')

## b: Donor-pMHC reference agreement through processing stages ##
# Sparse counts use the first GEM per clone; data/scale.data use clone means.
# Evaluate agreement against bulk donor-pMHC responses.

sup3_b_layers <- c('counts','data','scale.data')
sup3_b_pb <- setNames(lapply(sup3_b_layers,function(layer) sup3_pseudobulk(ones,layer)),sup3_b_layers)
sup3_b_assignments <- list();sup3_b_fit_notes <- list()
for(method in c('Extreme_dist','Rosner')) for(layer in sup3_b_layers) {
  message('Supplementary Figure 3b: ',method,' / ',layer)
  tab <- sup3_assign_pairs(ones,sup3_b_pb[[layer]],
    method=if(method=='Rosner') 'rosner' else 'extreme',
    min_size=if(method=='Rosner') 4L else 3L,remove_for_params=2L,
    rosner_alpha=.001,rosner_pval_dist='t',extreme_alpha=.01,
    double_loc_scale=TRUE,adjust_within=FALSE)
  excluded <- attr(tab,'test_failures')
  if(nrow(excluded)>0L) sup3_b_fit_notes[[paste(method,layer,sep='_')]] <-
    cbind(Method=method,State=layer,excluded)
  tab$Method <- method;tab$State <- layer
  sup3_b_assignments[[paste(method,layer,sep='_')]] <- tab
}
sup3_b_smoothed <- bind_rows(sup3_b_assignments) %>% filter(State=='scale.data')
sup3_b_candidates <- distinct(sup3_b_smoothed,clone_id,Barcode,.keep_all=TRUE)
# Use all-GEM observed stability, as in main Figure4;
# displayed d below instead illustrates the clone-specific observed quantity.
sup3_b_permutations <- sup3_permutation_pairs(ones,sup3_b_candidates,
  seed=sup3_seed,n_permutations=sup3_n_permutations,stability_reference='all_gems')
for(method in c('Extreme_dist','Rosner')) {
  tab <- filter(sup3_b_smoothed,Method==method) %>%
    left_join(sup3_b_permutations,by=c('clone_id','Barcode'),relationship='many-to-one') %>%
    filter(pMHC_pvalues<.05) %>% mutate(State='smoothed + permutation')
  sup3_b_assignments[[paste0(method,'_permutation')]] <- tab
}
sup3_b_metrics <- bind_rows(lapply(sup3_b_assignments,function(tab) {
  cbind(Method=unique(tab$Method),State=unique(tab$State),sup3_pair_qc(tab))
}))
sup3_b_plot_data <- sup3_b_metrics %>% pivot_longer(c(F1,Precision,Sensitivity),names_to='Metric',values_to='Value') %>%
  mutate(State=factor(State,levels=c(sup3_b_layers,'smoothed + permutation')),
         Method=factor(Method,levels=c('Extreme_dist','Rosner')),
         Metric=factor(Metric,levels=c('F1','Precision','Sensitivity')))
stopifnot(all(is.finite(sup3_b_plot_data$Value)),all(sup3_b_plot_data$Value>=0 & sup3_b_plot_data$Value<=1))
SupplementaryFigure3_b <- ggplot(sup3_b_plot_data,aes(State,Value,fill=State)) +
  geom_col(width=.9) + facet_grid(Metric~Method) +
  scale_x_discrete(labels=c(counts='raw',data='scaled',scale.data='smoothed',
    'smoothed + permutation'='smoothed\n+permutation')) +
  scale_fill_manual(values=c('#F8766D','#000080','#00BFC4','#C77CFF')) +
  scale_y_continuous(limits=c(0,max(.6,ceiling(max(sup3_b_plot_data$Value)*10)/10)),expand=expansion(mult=c(0,.02))) +
  labs(x=NULL,y=NULL) + sup3_theme + theme(legend.position='none',axis.text.x=element_text(angle=50,hjust=1))
print(SupplementaryFigure3_b);sup3_save(SupplementaryFigure3_b,'b',6,6)
sup3_add_table('b_metrics',sup3_b_metrics,'Donor-pMHC TP/FP/FN and unshifted F1, precision and sensitivity for two methods and four processing stages.','b')
sup3_add_table('b_assignments',bind_rows(sup3_b_assignments),'All candidate clone-pMHC assignments entering each method and processing stage; filtered stage retains p < 0.05.','b')
sup3_add_table('b_permutations',sup3_b_permutations,'Fixed-seed 1000-permutation combined p-values for the union of smoothed candidates, with all-GEM observed stability.','b')
sup3_add_table('b_bulk_reference',expected_r,'Existing positive donor-pMHC bulk reference, identical to Figure4cde_bulk_reference.csv; absent donors are excluded.','b')
sup3_add_table('b_donor_clone_map',distinct(ones@meta.data,clone_id,BC),'Saved donor membership for clones; required to reconstruct donor-pMHC QC from the assignment table.','b')
sup3_add_table('b_fit_notes',bind_rows(sup3_b_fit_notes,
  data.frame(Method=character(),State=character(),clone_id=character(),reason=character())),
  'Constant-score exclusions where the extreme-value distribution fit is undefined.','b')
sup3_add_table('b_settings',data.frame(method=c('Rosner','Extreme_dist'),min_clone_size=c(4L,3L),
  alpha=c(.001,.01),remove_for_params=c(2L,NA_integer_),pvalue_distribution=c('t','Gumbel'),
  within_clone_BH=FALSE,raw_aggregation='first GEM when counts layer is sparse',dense_aggregation='mean',
  permutation_seed=sup3_seed,n_permutations=sup3_n_permutations,permutation_threshold=.05,
  permutation_stability_reference='all_gems'), 'Assignment and permutation settings for panel b.','b')

## c: Saved entropy and permutation p-values by HLA allele ##
sup3_c_pairs <- bind_rows(sup3_expand_pairs(ones,'in_house'),sup3_expand_pairs(tenx,'tenx'))
sup3_c_entropy <- bind_rows(sup3_noise(ones,'in_house'),sup3_noise(tenx,'tenx'))
sup3_c_mean_entropy <- sup3_c_entropy %>% group_by(dataset,HLA) %>%
  summarise(mean_entropy=mean(entropy),n_pmhcs=n(),.groups='drop') %>% mutate(HLA_gene=gsub('[0-9]','',HLA))
sup3_c_plots <- lapply(c('in_house','tenx'),function(ds) {
  levels <- sort(unique(sup3_c_mean_entropy$HLA[sup3_c_mean_entropy$dataset==ds]))
  points <- filter(sup3_c_pairs,dataset==ds,used_in_panel_c) %>% mutate(HLA=factor(HLA,levels=levels))
  ent <- filter(sup3_c_mean_entropy,dataset==ds) %>% mutate(HLA=factor(HLA,levels=levels))
  bar <- ggplot(ent,aes(HLA,mean_entropy,colour=HLA_gene)) +
    geom_col(fill='lightblue',alpha=.5) + scale_colour_manual(values=sup3_hla_gene) +
    scale_x_discrete(drop=FALSE) + labs(x=NULL,y='Mean entropy',title=if(ds=='in_house') 'In-house dataset' else '10x dataset') +
    sup3_theme + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),legend.position='none')
  box <- ggplot(points,aes(HLA,minus_log10_p,colour=HLA_gene)) +
    geom_boxplot(outlier.shape=NA) + geom_point(alpha=.12,size=.9,
      position=position_jitter(width=.2,height=0,seed=sup3_seed)) +
    scale_colour_manual(values=sup3_hla_gene) + scale_x_discrete(drop=FALSE) +
    labs(x=NULL,y='-log10(p + 0.001)',colour='HLA gene') + sup3_theme +
    theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5))
  cowplot::plot_grid(bar,box,ncol=1,align='v',axis='lr',rel_heights=c(1,4))
})
SupplementaryFigure3_c <- cowplot::plot_grid(plotlist=sup3_c_plots,ncol=1)
print(SupplementaryFigure3_c);sup3_save(SupplementaryFigure3_c,'c',7,9)
sup3_add_table('c_pairs',sup3_c_pairs,'Saved assignment pairs, p-values, pre-expansion selection flags, HLA and plotted -log10(p +0.001).','c')
sup3_add_table('c_pmhc_entropy',sup3_c_entropy,'Individual saved pMHC entropy values; no entropy recomputation or downsampling.','c')
sup3_add_table('c_mean_entropy',sup3_c_mean_entropy,'Mean saved pMHC entropy and number of pMHCs per HLA allele.','c')

## d: Illustrative null distributions for the labelled clone ##
sup3_d_clone <- '3487_2473'
sup3_d_targets <- c('B0801_ELKRKMMYM','B0801_ELRRKMMYM')
sup3_d_bc <- ones@misc$pmhc$Barcode[match(sup3_d_targets,ones@misc$pmhc$pmhc)]
stopifnot(!anyNA(sup3_d_bc))
sup3_d_ix <- which(as.character(ones$clone_id)==sup3_d_clone)
sup3_d_m <- as.matrix(SeuratObject::GetAssayData(ones,assay='pMHC',layer='data')[sup3_d_bc,,drop=FALSE])
stopifnot(length(sup3_d_ix)>0L)
set.seed(sup3_seed)
sup3_d_draws <- bind_rows(lapply(seq_len(sup3_n_permutations),function(i) {
  ix <- sample(ncol(sup3_d_m),length(sup3_d_ix),replace=FALSE)
  data.frame(replicate=i,clone_id=sup3_d_clone,pmhc=sup3_d_targets,Barcode=sup3_d_bc,
    mean_scaled_signal=rowMeans(sup3_d_m[,ix,drop=FALSE]),positive_gem_fraction=rowMeans(sup3_d_m[,ix,drop=FALSE]>1))
}))
sup3_d_observed <- data.frame(clone_id=sup3_d_clone,pmhc=sup3_d_targets,Barcode=sup3_d_bc,
  n_gems=length(sup3_d_ix),mean_scaled_signal=rowMeans(sup3_d_m[,sup3_d_ix,drop=FALSE]),
  positive_gem_fraction=rowMeans(sup3_d_m[,sup3_d_ix,drop=FALSE]>1)) %>%
  left_join(sup3_c_pairs %>% filter(dataset=='in_house',clone_id==sup3_d_clone) %>%
    distinct(pmhc,pMHC_pvalues),by='pmhc',relationship='one-to-one') %>%
  rename(stored_permutation_pvalue=pMHC_pvalues)
stopifnot(!anyNA(sup3_d_observed$stored_permutation_pvalue))
sup3_d_plots <- lapply(sup3_d_targets,function(p) {
  sim <- filter(sup3_d_draws,pmhc==p);obs <- filter(sup3_d_observed,pmhc==p)
  meanplot <- ggplot(sim,aes(mean_scaled_signal)) + geom_histogram(binwidth=.1,colour='black',fill='grey') +
    geom_vline(xintercept=obs$mean_scaled_signal,linetype='dashed',colour='red') +
    labs(x='Mean scaled signal',y='Count',title=paste0(p,'\nSimulated means')) + sup3_theme
  stabplot <- ggplot(sim,aes(positive_gem_fraction)) + geom_histogram(binwidth=.01,colour='black',fill='blue') +
    geom_vline(xintercept=obs$positive_gem_fraction,linetype='dashed',colour='green3') +
    labs(x='Fraction with scaled signal > 1',y='Count',title=paste0('Clone ',sup3_d_clone,'; stored p = ',
      obs$stored_permutation_pvalue,'\nSimulated positive-GEM fractions')) + sup3_theme
  meanplot+stabplot
})
SupplementaryFigure3_d <- patchwork::wrap_plots(sup3_d_plots,ncol=1)
print(SupplementaryFigure3_d);sup3_save(SupplementaryFigure3_d,'d',8,5)
sup3_add_table('d_null_draws',sup3_d_draws,'1000 clone-size-matched random GEM groups, sampled from all in-house GEMs; means and positive-GEM fractions.','d')
sup3_add_table('d_observed',sup3_d_observed,'Observed clone-specific means and fractions; displayed p-values are saved assignments, not recomputed from these illustrative histograms.','d')

## e: Best saved permutation p-value per clone versus clone size ##
sup3_e_pairs <- bind_rows(lapply(c('in_house','tenx'),function(ds) {
  object <- if(ds=='in_house') ones else tenx
  tab <- ITRAP2::extract_pairs(object) %>%
    mutate(dataset=ds,pMHC_pvalues=as.numeric(pMHC_pvalues),clone_size=as.numeric(clone_size))
  tab %>% select(dataset,clone_id,clone_size,pMHC_classification,pMHC_pvalues,HLA) %>%
    group_by(dataset,clone_id) %>% slice_min(pMHC_pvalues,n=1,with_ties=FALSE) %>% ungroup() %>%
    mutate(minus_log10_p=-log10(pMHC_pvalues+sup3_p_offset))
}))
stopifnot(!anyDuplicated(sup3_e_pairs[c('dataset','clone_id')]),all(sup3_e_pairs$clone_size>0),
  all(is.finite(sup3_e_pairs$minus_log10_p)))
sup3_e_plots <- lapply(c('in_house','tenx'),function(ds) {
  dat <- filter(sup3_e_pairs,dataset==ds)
  ggplot(dat,aes(clone_size,minus_log10_p,colour=HLA)) +
    geom_point(alpha=if(ds=='in_house') .7 else .5,size=1,
      position=position_jitter(width=.1,height=.1,seed=sup3_seed)) +
    geom_hline(yintercept=-log10(.05),colour='red',linetype='dashed') +
    scale_x_log10() + coord_cartesian(ylim=c(-.12,3.2)) +
    scale_colour_manual(values=sup3_hla,limits=names(sup3_hla),drop=FALSE) +
    guides(colour=guide_legend(override.aes=list(alpha=1,size=2))) +
    geom_text(data=filter(dat,clone_size>if(ds=='in_house') 10 else 100),
      aes(label=HLA),size=2,check_overlap=TRUE,vjust=-.5,show.legend=FALSE) +
    labs(x='Clone size',y='-log10(p + 0.001)',title=if(ds=='in_house') 'In-house dataset' else '10x dataset') + sup3_theme
})
# Use one shared legend for both datasets.
sup3_e_plots[[1]] <- sup3_e_plots[[1]] + theme(legend.position='none')
SupplementaryFigure3_e <- patchwork::wrap_plots(sup3_e_plots,ncol=2,guides='collect')
print(SupplementaryFigure3_e);sup3_save(SupplementaryFigure3_e,'e',8.5,4)
sup3_add_table('e_pairs',sup3_e_pairs,'One saved assigned pMHC with smallest permutation p-value per clone after extract_pairs productive-chain filtering; ties retain source order.','e')

## Export plotting data ##
SupplementaryFigure3_panels <- list(a=SupplementaryFigure3_a,b=SupplementaryFigure3_b,
  c=SupplementaryFigure3_c,d=SupplementaryFigure3_d,e=SupplementaryFigure3_e)
sup3_add_table('_inputs',data.frame(input=names(sup3_files),path=unname(sup3_files),md5=unname(sup3_input_md5)),
  'Input paths and checksums recorded before loading.','all')
sup3_add_table('_packages',data.frame(package=sup3_packages,
  version=vapply(sup3_packages,function(p) as.character(packageVersion(p)),character(1))),
  'Package versions for the executed reconstruction.','all')
sup3_notes <- c(
  'Panels use the saved ones and tenx objects. Entropy is read from misc$noise_score.',
  'Panel a shows four selected clone-pMHC examples. The GEV density uses fitted location, scale and shape.',
  'Panel b uses the first GEM per clone for sparse raw counts and clone means for data/scale.data.',
  'Panel b Rosner settings: alpha 0.001, minimum 4 GEMs, remove_topx 2, t distribution. Extreme settings: regular Gumbel, alpha 0.01, minimum 3 GEMs, double_loc_scale TRUE. No additional within-clone p filter is applied.',
  'Panel b uses seed 100 and 1000 permutations, mean clone signal and all-GEM observed stability, Fisher df 4, no adjustment and 3-digit rounding.',
  'Panel b bulk reference contains positive donor-pMHC responses. Only represented donors and reference-positive panel antigens enter QC; these are donor-response comparisons rather than individual knock-in labels.',
  'Panel c uses separated within-clone p+0.001<0.1 for in-house and encoded within-clone-p string<0.05 before expansion for tenx. Source-table flags identify selected records.',
  'Panels c/e display -log10(p+0.001); the panel-e line is -log10(0.05). Boxplots show median, IQR and 1.5 IQR whiskers; jitter seeds are fixed.',
  'Panel d illustrates random clone-sized groups from all GEMs, with clone-specific observed means and stability. Titles display the saved assignment p-values.',
  'Panel e applies extract_pairs productive-chain filtering and picks the first minimum-p assignment per clone.'
)
source(file.path(sup3_repo,'export_supplementary_source_data.R'), local = TRUE)
sup3_source_index <- write_supplementary_source_tables(3,sup3_tables,sup3_descriptions,sup3_panels,
  project_root=project_root,notes=sup3_notes)
writeLines(capture.output(sessionInfo()),file.path(sup3_output,'sessionInfo.txt'))
stopifnot(identical(unname(tools::md5sum(sup3_files)),unname(sup3_input_md5)))
if(sup3_batch_device) grDevices::dev.off()
message('SUPPLEMENTARY_FIGURE3_COMPLETE: five panels; ',length(sup3_tables),' source tables; inputs unchanged.')
