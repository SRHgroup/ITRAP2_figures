# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 6: in-house panel-size analysis (four printed panels, a-d).
# From the repository directory in RStudio:
# source('Figure6.R')
# Or set ITRAP2_PROJECT_ROOT. Batch runs must open a graphics device first.
# Reads saved ones, the Figure5 supplementary tables and the combined validation CSV.
# Panels a/b remove background pMHCs sequentially; c/d repeat target-preserving
# panel-composition sampling. CSV source tables are written to supplementary_tables.
# Default: 200 draws per target; the Rosner alpha is set in panel c below.
# options(ITRAP2_FIGURE6_REPETITIONS=20L) provides a shorter exploratory run.
# This is conditional detection on frozen signals, not prospective biological power.

## Setup ##
if(!interactive() && grDevices::dev.cur()==1L) stop('Open a graphics device before batch sourcing (pdf(NULL) is enough for CSV-only output).')
project_root<-Sys.getenv('ITRAP2_PROJECT_ROOT',unset='.')
fig6_packages<-c('Seurat','SeuratObject','ITRAP2','readr','dplyr','tidyr','tibble',
  'ggplot2','patchwork','scales')
missing_packages<-fig6_packages[!vapply(fig6_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages)) stop('Missing packages: ',paste(missing_packages,collapse=', '))
suppressPackageStartupMessages({library(Seurat);library(ITRAP2);library(dplyr);library(tidyr);library(tibble);library(ggplot2)})
source(file.path(project_root, "Figure6_helper.R"), local = TRUE)

fig6_tables_dir<-file.path(project_root,'supplementary_tables')
# Edit this path if the combined validation table downloaded from Zenodo is saved elsewhere.
# Download: https://doi.org/10.5281/zenodo.24969090
fig6_validation_path <- file.path(project_root, 'input_data', 'experimental', 'ITRAP2_TCR-PMHC_validation.csv')
fig6_inputs<-c(ones=file.path(project_root,'input_data/saved_objects','ones.Rds'),
  validation_summary=file.path(fig6_tables_dir,'Figure5_validation_summary.csv'),
  validation_cohort=file.path(fig6_tables_dir,'Figure5_pair_cohort.csv'),
  validation=fig6_validation_path)
if(!all(file.exists(fig6_inputs))) stop('Missing Figure6 inputs: ',paste(fig6_inputs[!file.exists(fig6_inputs)],collapse=', '))
fig6_input_md5<-tools::md5sum(fig6_inputs)
fig6_package_versions<-vapply(fig6_packages,function(p) as.character(utils::packageVersion(p)),character(1))
fig6_session_info<-utils::sessionInfo()
fig6_repetitions<-as.integer(getOption('ITRAP2_FIGURE6_REPETITIONS',200L))
if(length(fig6_repetitions)!=1L || !is.finite(fig6_repetitions) || fig6_repetitions<2L) stop('Repetitions must be one integer >=2.')
if(fig6_repetitions<200L) warning('Pilot run: fewer than 200 draws per pair; treat m90 and probabilities as preliminary.')
fig6_workers<-as.integer(getOption('ITRAP2_FIGURE6_WORKERS',4L))
if(length(fig6_workers)!=1L || !is.finite(fig6_workers) || fig6_workers<1L) stop('Workers must be one integer >=1.')
fig6_panel_sizes<-c(3L,5L,8L,10L,12L,15L,20L,25L,30L,40L,50L,75L,100L)
fig6_legacy_seed<-100L
fig6_sampling_seed<-61001L
ones<-readRDS(fig6_inputs[['ones']])

## Cohorts and frozen in-house signals ##
fig6_data<-fig6_prepare_data(ones,fig6_inputs[['validation_summary']],
  fig6_inputs[['validation_cohort']],fig6_inputs[['validation']])
message('Figure6: ',nrow(fig6_data$reference_pairs),' reference targets; ',
  nrow(fig6_data$validation_pairs),' experimentally tested targets; ',
  nrow(fig6_data$pairs),' distinct targets in the union.')

## a: First loss of target detection during panel reduction ##
fig6_ab<-fig6_make_legacy_inhouse_ab(ones,seed=fig6_legacy_seed,legacy_scores_length=0L)
fig6_a<-fig6_ab$a
print(fig6_a)

## b: Number of detected pairs during panel reduction ##
fig6_b<-fig6_ab$b
print(fig6_b)

## c: Detection probability across panel compositions ##
# Test all sampled features with the fixed Rosner rule; no additional p-value filter.
fig6_engine<-fig6_make_subset_engine(kmax=10L,rosner_alpha=.01,
  remove_for_params=2L,zero_handling='keep_panel')
fig6_sampling<-fig6_run_subsampling_parallel(fig6_data$pairs,fig6_data$pseudobulk,fig6_engine,
  panel_sizes=fig6_panel_sizes,repetitions=fig6_repetitions,seed=fig6_sampling_seed,workers=fig6_workers)
fig6_minima<-fig6_minimum_sizes(fig6_sampling$probabilities,required_probability=.90)
fig6_cd<-fig6_make_panels_cd(fig6_data,fig6_sampling,fig6_minima)
fig6_c<-fig6_cd$c
print(fig6_c)

## d: Panel-size detection probability by staining outcome ##
# Include all stained pairs and keep unresolved outcomes separate.
# Staining labels and fitted F2 cutoffs do not enter the Rosner calls.
fig6_d<-fig6_cd$d
print(fig6_d)

## Reusable results and supplementary CSV source data ##
figure6_panels<-list(a=fig6_a,b=fig6_b,c=fig6_c,d=fig6_d)
fig6_full_baseline<-dplyr::left_join(fig6_sampling$full_panel,fig6_data$pairs,by='pair_id')
fig6_full_baseline$reference_not_assigned<-fig6_full_baseline$is_reference &
  fig6_full_baseline$supported & !fig6_full_baseline$detected
fig6_settings<-rbind(
  data.frame(stage='cohort',fig6_data$settings),
  flatten_settings(attr(fig6_engine,'settings'),'controlled_calling'),
  flatten_settings(fig6_sampling$settings,'sampling'),
  data.frame(stage='minimum_size',setting=c('required_probability','rule','interpretation'),
    value=c('0.90','smallest tested size above the target at every larger tested size',
      'descriptive discrete-grid estimate; no simultaneous confidence guarantee')))
fig6_matrix<-fig6_data$pseudobulk
fig6_frozen_scores<-data.frame(feature_barcode=rep(rownames(fig6_matrix),ncol(fig6_matrix)),
  clone_key=rep(colnames(fig6_matrix),each=nrow(fig6_matrix)),
  feature_order=rep(seq_len(nrow(fig6_matrix)),ncol(fig6_matrix)),
  clone_order=rep(seq_len(ncol(fig6_matrix)),each=nrow(fig6_matrix)),
  smoothed_median=as.vector(fig6_matrix),stringsAsFactors=FALSE)
fig6_tables<-c(fig6_ab$tables,list(
  Figure6_inhouse_target_pairs=as.data.frame(fig6_data$pairs),
  Figure6_inhouse_feature_annotation=as.data.frame(fig6_data$annotation),
  Figure6_inhouse_clones=as.data.frame(fig6_data$clone_table),
  Figure6_inhouse_GEMs=as.data.frame(fig6_data$cell_table),
  Figure6_inhouse_shared_clone_audit=as.data.frame(fig6_data$collision_audit),
  Figure6_inhouse_frozen_pseudobulk=fig6_frozen_scores,
  Figure6c_inhouse_detection_probabilities=as.data.frame(fig6_sampling$probabilities),
  Figure6c_inhouse_minimum_sizes=as.data.frame(fig6_cd$minimum_sizes),
  Figure6c_inhouse_curve_summary=as.data.frame(fig6_cd$c_curve),
  Figure6c_inhouse_minimum_size_points=as.data.frame(fig6_cd$c_scatter),
  Figure6cd_inhouse_full_panel_baseline=as.data.frame(fig6_full_baseline),
  Figure6cd_inhouse_calling_status_counts=as.data.frame(fig6_sampling$status_counts),
  Figure6d_inhouse_validation_draws=as.data.frame(fig6_cd$validation_draws),
  Figure6d_inhouse_draw_summary=as.data.frame(fig6_cd$d_draw_summary),
  Figure6d_inhouse_label_summary=as.data.frame(fig6_cd$d_summary),
  Figure6d_inhouse_donor_summary=as.data.frame(fig6_cd$d_by_donor),
  Figure6_analysis_settings=fig6_settings,
  Figure6_inputs=data.frame(input=names(fig6_inputs),path=unname(fig6_inputs),md5=unname(fig6_input_md5)),
  Figure6_package_versions=data.frame(package=names(fig6_package_versions),version=unname(fig6_package_versions))))
fig6_descriptions<-c(fig6_ab$descriptions,
  Figure6_inhouse_target_pairs='Union of stored reference and all stained targets, with donor-qualified clone keys, frozen stored metrics and explicit cohort flags.',
  Figure6_inhouse_feature_annotation='All measured in-house pMHC features and original annotations.',
  Figure6_inhouse_clones='Frozen donor-qualified clone metadata and actual GEM counts for controlled C/D.',
  Figure6_inhouse_GEMs='GEM membership used in the fixed donor-qualified pseudobulk; no original object is edited.',
  Figure6_inhouse_shared_clone_audit='Original clone IDs shared across donors; inherited pooled metrics explicitly flagged.',
  Figure6_inhouse_frozen_pseudobulk='Every input median smoothed value, before negative clipping, with original feature/clone order.',
  Figure6c_inhouse_detection_probabilities='Per-target and per-size Rosner configured-alpha assignment counts, probabilities, numerical coverage and pointwise Monte Carlo uncertainty; no additional p-value filter.',
  Figure6c_inhouse_minimum_sizes='Descriptive minimum size sustaining >=90% detection at all larger tested sizes; not reached and calibration warnings explicit.',
  Figure6c_inhouse_curve_summary='Mean lower/upper detection bounds, zero-background-SD selected-call fractions and between-pair percentiles for fully evaluated reference targets in panel C.',
  Figure6c_inhouse_minimum_size_points='Exact panel C scatter rows and display y mapping for not-reached pairs; x is inherited full-panel delta.',
  Figure6cd_inhouse_full_panel_baseline='Fresh controlled full-panel calls contrasted with saved assignments; baseline differences are not attributed to panel reduction.',
  Figure6cd_inhouse_calling_status_counts='Status counts for every target/size; unsupported cases are not silently turned into nonsignificant biological outcomes.',
  Figure6d_inhouse_validation_draws='Every composition-draw result for all92 tested pairs, with status diagnostics and Rosner configured-alpha selected membership; no additional p-value filter.',
  Figure6d_inhouse_draw_summary='Per-composition-draw assigned fractions within each staining-label group; explicit denominators.',
  Figure6d_inhouse_label_summary='Pooled label-group means and central90% composition-draw ranges displayed in panel D; not biological confidence intervals.',
  Figure6d_inhouse_donor_summary='Donor-specific assignment fractions within staining-label groups displayed in panel D.',
  Figure6_analysis_settings='Controlled analysis, sampling, cohort and m90 definitions fixed for this analysis; not fitted to staining labels.',
  Figure6_inputs='Runtime input paths and checksums; no tenx input or previous analysis workspace.',
  Figure6_package_versions='Required package versions for this Figure6 run.')
fig6_panel_map<-c(fig6_ab$panels,
  Figure6_inhouse_target_pairs='c,d',Figure6_inhouse_feature_annotation='c,d',
  Figure6_inhouse_clones='c,d',Figure6_inhouse_GEMs='c,d',Figure6_inhouse_shared_clone_audit='c,d',
  Figure6_inhouse_frozen_pseudobulk='c,d',Figure6c_inhouse_detection_probabilities='c',
  Figure6c_inhouse_minimum_sizes='c',Figure6c_inhouse_curve_summary='c',
  Figure6c_inhouse_minimum_size_points='c',Figure6cd_inhouse_full_panel_baseline='c,d',
  Figure6cd_inhouse_calling_status_counts='c,d',Figure6d_inhouse_validation_draws='d',
  Figure6d_inhouse_draw_summary='d',Figure6d_inhouse_label_summary='d',
  Figure6d_inhouse_donor_summary='d',Figure6_analysis_settings='all',Figure6_inputs='all',Figure6_package_versions='all')
fig6_notes<-c(fig6_ab$notes,
  'Panels a/b set the zero-handling branch to retain zeros (legacy_scores_length=0).',
  'Panels a/b use one removal ordering per clone; c/d repeat panel-composition sampling. Their baseline counts and stopping criteria are defined separately.',
  'C/D use all100 measured pMHCs as the background pool. Every sampled panel includes its tested target; other members are sampled without knowing staining outcomes. Members are not presumed to be true nonbinders.',
  'C/D freeze observed median smoothed signals, sort and clip negatives to zero, and keep every retained feature. Every sampled feature is retained, including zeros.',
  'C/D retain Rosner-selected candidates at the configured alpha with k=min(10,m-2) and remove_topx2 (the actual helper removes one highest value). The assignment wrapper selects every signal at or above the smallest flagged outlier. No derived p-value, rounding, BH adjustment, permutation threshold or other additional filter enters the call.',
  'Full-panel calls are evaluated with the same median-signal rule as the subsampled panels. Their agreement with saved reference assignments is recorded separately from panel-size effects.',
  'C/D probabilities are conditional on these observed signals and the specified panel-composition sampling scheme; they do not model new donors, cell sampling, staining competition, capture chemistry or sequencing-depth changes.',
  'Below12 features, k is clamped to m-2. The number of candidate outliers and their Rosner critical values therefore depend on panel size; transitions reflect this algorithmic adaptation as well as sampled background.',
  'Small panels are computationally evaluated when possible; namespace n/k calibration-warning conditions remain explicit and must not be read as a guarantee of nominal false-positive control.',
  'Repeated draws are independently target-conditioned compositions, not one common physical panel across all targets, and not independent biological replicates. Pointwise probability intervals and group draw ranges quantify composition uncertainty only.',
  'Small-panel assignment often uses the current helper zero-background-SD behavior: a nonzero selected signal gives an infinite statistic. Panel C separately displays that selected-call fraction; it is not evidence of calibrated power. No derived p-value is used in the alpha-only rule.',
  'Panel C retains all reference pairs. Lower/upper probability bounds and incomplete-evaluation flags are available for unsupported numerical states; m90 requires full evaluability at every size from the candidate minimum upwards. Tied signals do not create missing alpha-only candidate calls.',
  'Unsupported numerical states remain explicit; primary per-pair probability is missing if any draw is unsupported. Finite-case probabilities and worst-case bounds are provided. p_mapping_ambiguous records a p-value-vector length diagnostic; candidate membership remains defined and these alpha-only calls are retained.',
  'm90 is descriptive on the tested size grid and requires sustained >=90% estimated detection at every larger tested size. It is not a universal minimum or a confidence-qualified optimum.',
  'Panel D includes all92 stained pairs (22yes,65no,5Unresolved), including the2 targets lacking saved assignment metrics. The five unresolved labels are displayed separately and are not relabelled negative.',
  'High assignment probability is desirable for positive stains; for negative stains it reflects persistent erroneous calling in this selected candidate cohort. No population-wide sensitivity/specificity is inferred.',
  'Original in-house clone_id769_2600 spans two donors; C/D use separate donor-qualified medians and flag inherited pooled metrics. Panels a/b use pooled clone groups. No original clone labels or matrices are changed.',
  'Panel C includes a tiny seeded horizontal jitter for overlapping points; all true values and the display mapping are exported. No vertical jitter changes minimum sizes.',
  'No structural scores, F2-optimized gates, decision-tree fitting or threshold optimization enter C/D.',
  'No HLA-balanced sampling or independently defined negative-control pool is tested here. This experiment cannot establish a benefit of HLA diversity or a universal20-antigen requirement.')
figure6_source_data<-fig6_tables
figure6_provenance<-list(input_md5=fig6_input_md5,package_versions=fig6_package_versions,
  settings=fig6_settings,notes=fig6_notes,session_info=fig6_session_info)
stopifnot(identical(unname(tools::md5sum(fig6_inputs)),unname(fig6_input_md5)))
source(file.path(project_root,'export_figure_source_data.R'))
figure6_csv_index<-write_figure_source_tables(6L,fig6_tables,fig6_descriptions,fig6_panel_map,
  project_root=project_root,notes=fig6_notes)
message('Figure6 complete: four in-house plots printed; source tables in supplementary_tables/Figure6_source_data_index.csv.')
