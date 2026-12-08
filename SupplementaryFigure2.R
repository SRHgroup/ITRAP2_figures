# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Supplementary Figure 2: iterative scaling, smoothing and pMHC entropy.
# Run from this repository directory: source("SupplementaryFigure2.R").
# ITRAP2_PROJECT_ROOT can specify the repository directory when running elsewhere.
# Panel a uses the whole in-house dataset; panels c/d use donor BC390 and
# show iterations 0-5. Panel b calculates entropy from each saved pMHC layer.

## Setup ##
project_root <- Sys.getenv('ITRAP2_PROJECT_ROOT', unset='.')
source(file.path(project_root, "SupplementaryFigure2_helper.R"), local = TRUE)
project_root <- normalizePath(project_root, mustWork=TRUE)
repo <- project_root
output_dir <- Sys.getenv('ITRAP2_SUPP2_OUTPUT_DIR', unset=file.path(project_root,
  'figures', 'supplementary_reproduced', 'SupplementaryFigure2'))
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
required <- c('Seurat','ITRAP2','dplyr','tidyr','tibble','ggplot2','ComplexHeatmap',
              'circlize','cowplot','patchwork','svglite','readr')
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop('Missing packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({
  library(Seurat);library(ITRAP2);library(dplyr);library(tidyr);library(tibble)
  library(ggplot2);library(ComplexHeatmap);library(circlize);library(cowplot)
  library(patchwork)
})
source(file.path(repo,'export_supplementary_source_data.R'), local = TRUE)
input_files <- c(in_house=file.path(project_root,'input_data/saved_objects','ones.Rds'),
                tenx=file.path(project_root,'input_data/saved_objects','10x_Dataset_NOGEX_.Rds'))
stopifnot(all(file.exists(input_files)))
input_md5 <- tools::md5sum(input_files)
ones <- readRDS(input_files[['in_house']])
tenx <- readRDS(input_files[['tenx']])
for(object in list(ones,tenx)) stopifnot(inherits(object,'Seurat'),
  all(c('clone_id','clone_size') %in% names(object@meta.data)),
  all(c('Barcode','pmhc') %in% names(object@misc$pmhc)))
# Set the default assay to pMHC for scaling, smoothing and entropy calculations.
DefaultAssay(ones) <- DefaultAssay(tenx) <- 'pMHC'
seed <- 100L
set.seed(seed)
slots <- c('counts','data','scale.data')
state_labels <- c(counts='Raw',data='Scaled',scale.data='Smoothed')
iterations <- 0:5
annotation <- as.data.frame(ones@misc$pmhc)
bc_to_pmhc <- setNames(annotation$pmhc,annotation$Barcode)
pmhc_to_bc <- setNames(annotation$Barcode,annotation$pmhc)
stopifnot(!anyDuplicated(annotation$Barcode),!anyDuplicated(annotation$pmhc))
opened_device <- !interactive() && grDevices::dev.cur()==1L
if(opened_device) grDevices::pdf(file.path(output_dir,'SupplementaryFigure2_panels.pdf'),
                                width=11,height=10,onefile=TRUE)
tables <- list()
descriptions <- panel_ids <- character()

## a: Scaling parameters across the in-house dataset ##
# Estimate means and SDs after each removal of observations with |z|>3.
message('Supplementary Figure 2a: whole-dataset scaling parameters')
params_all <- ITRAP2::ScaleDataNoOutliers(ones,slot='counts',assay='pMHC',
  outlier=3,return_params=TRUE,verbose=FALSE)
means_all <- params_all$means
sds_all <- params_all$sds
stopifnot(all(paste0('iteration=',iterations) %in% colnames(means_all)))
row_order <- names(sort(rowMeans(means_all),decreasing=TRUE))
entropy <- noise_match(ones)[unname(bc_to_pmhc[row_order])]
a_means <- means_all[row_order,paste0('iteration=',iterations),drop=FALSE]
a_sds <- sds_all[row_order,paste0('iteration=',iterations),drop=FALSE]
rownames(a_means) <- rownames(a_sds) <- unname(bc_to_pmhc[row_order])
colour_means <- circlize::colorRamp2(c(0,1,2,3,4,5,10,20),
  c('black','darkblue','blue','lightblue','lightblue4','white','red','brown'))
colour_sds <- circlize::colorRamp2(c(0,1,2,3,5,6.5,8.6,12),
  c('black','darkblue','blue','lightblue','lightblue4','white','red','brown'))
fig2s_a <- cowplot::ggdraw() + cowplot::draw_grob(grid::grid.grabExpr(a_draw(),width=8,height=10))
save_panel(fig2s_a,'a',8,10)
a_values <- rbind(transform(long_matrix(a_means),metric='mean'),
                  transform(long_matrix(a_sds),metric='sd'))
names(a_values)[names(a_values)=='row_id'] <- 'pmhc'
names(a_values)[names(a_values)=='column_id'] <- 'iteration_label'
a_values$Barcode <- unname(pmhc_to_bc[a_values$pmhc])
add_table('a_scaling_parameters','a','Whole-in-house means and SDs by displayed outlier-removal iteration, with explicit heatmap order.',a_values)
add_table('a_entropy_annotation','a','Saved in-house entropy scores aligned to panel-a heatmap rows.',
  data.frame(row_order=seq_along(row_order),Barcode=row_order,
    pmhc=unname(bc_to_pmhc[row_order]),entropy=unname(entropy)))
rm(params_all)

## b: Entropy across raw, scaled and smoothed layers ##
# Calculate entropy for each saved layer using clone downsampling.
# Seurat subsetting resets the random seed to 1, giving the same clone sequence
# across layers. The installed helper returns the final sampled clone entropy;
# it does not average across sampled clones. Export the contributing clone IDs.
message('Supplementary Figure 2b: entropy calculation for each saved layer')
b_values <- b_sampling <- list()
for(dataset in c('in_house','tenx')) {
  object <- if(dataset=='in_house') ones else tenx
  rate <- if(dataset=='in_house') .5 else .02
  for(j in seq_along(slots)) {
    slot <- slots[j]; this_seed <- seed + if(dataset=='in_house') j else 10L+j
    message('  ',dataset,': ',slot,' (seed ',this_seed,')')
    set.seed(this_seed)
    # Mirror the helper's initial Seurat subset as well as its sampling:
    # subset() calls WhichCells(seed=1), resetting the RNG. Sampling metadata
    # directly would record a different sequence despite the same initial seed.
    sampling_object <- subset(object,cells=Cells(object)[!is.na(object$clone_id)])
    md <- sampling_object@meta.data
    candidates <- unique(as.character(md$clone_id[which(md$clone_size>1)]))
    sampled <- sample(candidates,round(length(candidates)*rate))
    biggest <- md |> dplyr::select(clone_id,clone_size) |> dplyr::distinct() |>
      dplyr::slice_max(order_by=clone_size,n=20) |> dplyr::pull(clone_id)
    sampled <- unique(c(sampled,as.character(biggest)))
    rm(sampling_object)
    set.seed(this_seed)
    scored <- ITRAP2::score_pmhc_noise(object,how='per_clone',downsample_rate=rate,
      slot=slot,probs=c(.2,.4,.6,.8,1),with_weights=FALSE,verbose=FALSE)
    vec <- scored@misc$noise_score$entropy
    names(vec) <- rownames(scored@misc$noise_score)
    ann <- as.data.frame(object@misc$pmhc)
    stopifnot(all(ann$Barcode %in% names(vec)))
    b_values[[paste(dataset,slot)]] <- data.frame(dataset=dataset,layer=slot,
      state=state_labels[[slot]],Barcode=ann$Barcode,pmhc=ann$pmhc,
      HLA=sub('_.+','',ann$pmhc),entropy=unname(vec[ann$Barcode]),
      seed=this_seed,downsample_rate=rate)
    b_sampling[[paste(dataset,slot)]] <- data.frame(dataset=dataset,layer=slot,
      sample_order=seq_along(sampled),clone_id=sampled,
      is_final_clone=seq_along(sampled)==length(sampled),seed=this_seed,
      downsample_rate=rate)
    rm(scored)
  }
}
b_values <- dplyr::bind_rows(b_values)
b_values$displayed <- b_values$HLA %in% c('A0101','A1101','A0301')
b_plot_values <- b_values[b_values$displayed,]
b_plot_values$HLA <- factor(b_plot_values$HLA,levels=c('A0101','A1101','A0301'))
b_plot_values$state <- factor(b_plot_values$state,levels=unname(state_labels))
b_plot_values$dataset <- factor(b_plot_values$dataset,levels=c('in_house','tenx'))
fig2s_b <- ggplot(b_plot_values,aes(HLA,entropy,fill=state))+
  geom_boxplot(outlier.shape=NA,alpha=.7,position=position_dodge(width=.75))+
  geom_point(aes(colour=state),size=1.5,
    position=position_jitterdodge(jitter.width=.2,dodge.width=.75,seed=seed))+
  facet_wrap(~dataset,nrow=1,labeller=as_labeller(c(in_house='in-house dataset',tenx='10x dataset')))+
  scale_x_discrete(labels=c(A0101='A*01:01',A1101='A*11:01',A0301='A*03:01'))+
  scale_fill_manual(values=c(Raw='red',Scaled='green',Smoothed='blue'))+
  scale_colour_manual(values=c(Raw='red',Scaled='green',Smoothed='blue'))+
  labs(x='HLA allele',y='Entropy for pMHC',fill='Data type',colour='Data type')+
  theme_classic()+theme(strip.background=element_blank(),strip.text=element_text(face='bold'))
save_panel(fig2s_b,'b',8,4)
add_table('b_entropy_values','b','Entropy returned by the ITRAP2 helper for all pMHCs/layers; displayed marks the plotted HLA groups.',b_values)
add_table('b_clone_sampling','b','Sampled clone sequence, seeds and final-clone indicator for the entropy calculation.',bind_rows(b_sampling))

## c: Signal trajectories for an example clone ##
# Scale against the donor-level parameter sequence.
# The six displayed iterations are 0--5 even if parameter estimation continues.
# Use the last nonzero parameter where an iteration-specific value is zero.
message('Supplementary Figure 2c/d: BC390 scaling iterations')
cells_bc <- rownames(ones@meta.data)[which(as.character(ones$BC)=='BC390')]
obj_sub <- subset(ones,cells=cells_bc)
params_bc <- ITRAP2::ScaleDataNoOutliers(obj_sub,slot='counts',assay='pMHC',
  outlier=3,return_params=TRUE,verbose=FALSE)
means_bc <- params_bc$means; sds_bc <- params_bc$sds
last_mean <- apply(means_bc,1,last_nonzero); last_sd <- apply(sds_bc,1,last_nonzero)
raw_bc <- as.matrix(GetAssayData(obj_sub,assay='pMHC',layer='counts'))
scaled_iterations <- c_data <- replacement_records <- list()
example_clone <- '3487_2473'; example_pmhc <- 'B0801_ELKRKMMYM'
example_bc <- unname(pmhc_to_bc[example_pmhc])
example_cells <- cells_bc[as.character(obj_sub$clone_id)==example_clone & !is.na(obj_sub$clone_id)]
stopifnot(length(example_cells)==38L)
for(i in iterations) {
  column <- paste0('iteration=',i)
  stopifnot(column %in% colnames(means_bc))
  mu <- means_bc[,column]; sigma <- sds_bc[,column]
  mu_used <- mu; sd_used <- sigma
  mu_used[mu==0] <- last_mean[mu==0]
  sd_used[sigma==0] <- last_sd[sigma==0]
  scaled <- (raw_bc-mu_used)/sd_used
  scaled_iterations[[column]] <- scaled
  replacement_records[[column]] <- data.frame(Barcode=rownames(raw_bc),
    pmhc=unname(bc_to_pmhc[rownames(raw_bc)]),iteration=i,mean=mu,sd=sigma,
    mean_used=mu_used,sd_used=sd_used,replaced_mean=mu==0,replaced_sd=sigma==0)
  # Smoothing is clone-local, so evaluating only this example clone is identical
  # to evaluating every donor clone and then selecting the example.
  ex <- subset(obj_sub,cells=example_cells)
  ex@assays$pMHC@data <- scaled[,example_cells,drop=FALSE]
  ex@commands$ScaleDataNoOutliers <- TRUE
  ex <- ITRAP2::smooth_pmhc(ex,cap_upper_quantiles=TRUE,cl_size_thresh=3,
    normalise=FALSE,span_val=1,replace_ones=FALSE,degree_val=1,
    family_val='symmetric',replacement_q=.85,verbose=FALSE)
  vals <- list(counts=raw_bc[example_bc,example_cells],
    data=scaled[example_bc,example_cells],
    scale.data=GetAssayData(ex,assay='pMHC',layer='scale.data')[example_bc,example_cells])
  c_data[[column]] <- bind_rows(lapply(slots,function(slot) data.frame(iteration=i,
    clone_id=example_clone,pmhc=example_pmhc,Barcode=example_bc,
    GEM=example_cells,GEM_order=seq_along(example_cells),layer=slot,
    state=state_labels[[slot]],value=as.numeric(vals[[slot]]))))
}
c_data <- bind_rows(c_data)
c_data$state <- factor(c_data$state,levels=unname(state_labels))
c_points <- c_data |> group_by(iteration,state,value) |> mutate(count=n()) |> ungroup()
fig2s_c <- ggplot(c_data,aes(state,value,group=GEM,colour=factor(GEM_order)))+
  geom_line(show.legend=FALSE)+geom_point(data=c_points,aes(size=count),show.legend=FALSE)+
  facet_wrap(~iteration,ncol=2,labeller=labeller(iteration=function(x)paste0('iteration=',x)))+
  coord_cartesian(ylim=c(-5,50))+labs(x=NULL,y='Value',
    title=paste0('Scaling and smoothing of\n',example_pmhc,'\nfor clone ',example_clone))+
  theme_classic()+theme(strip.background=element_blank(),strip.text=element_text(face='bold'),
    plot.title=element_text(hjust=.5))
save_panel(fig2s_c,'c',8,7)
add_table('c_GEM_trajectories','c','Per-GEM raw/scaled/smoothed values for each displayed iteration, using BC390 scaling parameters and explicit smoothing settings.',c_data)
add_table('c_overlap_counts','c','Point sizes are the number of GEMs sharing the same iteration, state and value.',
  c_points |> select(iteration,state,value,count) |> distinct())
add_table('cd_scaling_parameters','c,d','BC390 per-feature mean/SD and actual last-nonzero replacements used in each displayed iteration.',bind_rows(replacement_records))
all_bc_params <- rbind(transform(long_matrix(means_bc),metric='mean'),
                       transform(long_matrix(sds_bc),metric='sd'))
add_table('cd_all_scaling_iterations','c,d','Complete donor-level parameter sequence, including undisplayed iterations supplying last-nonzero fallback values.',all_bc_params)

## d: Heatmaps across scaling iterations ##
# Same 24 display rows and 23 BC390 clones (>5 GEMs) as main Figure 2a.
# All 100 pMHCs still entered scaling above.
rows_d <- c('A0101_VTEHDTLLY','A0101_FTDALGIDEY','A0101_CTELKLSDY',
 'A0101_YSEHPTFTSQY','A0101_SALPTNADLY','A0101_TSDACMMTMY',
 'A0101_ATSRTLSYY','A0101_CTDDNALAYY','A0101_PTDNYITTY',
 'A0101_TIEVNSFSGY','A0101_TTDPSFLGRYM','A0101_VDDPCPIHFY',
 'A0301_RLRAEAQVK','A0301_KLGGALQAK','A0301_RVRAYTYSK',
 'B0702_TPRVTGGGAM','B0702_TPSVSSSISSL','B0702_PAWSRRTLL',
 'B0801_ELKRKMMYM','B0801_ELRRKMMYM','B0801_FLRGRAYGL',
 'B0801_ELKRKMIYM','C0702_FRCPRRFCF','C0702_CRVLCCYVL')
clones_d <- obj_sub@meta.data |> select(clone_id,clone_size) |>
  filter(!is.na(clone_id),clone_size>5) |> distinct() |> arrange(desc(clone_size))
stopifnot(nrow(clones_d)==23L,all(rows_d %in% annotation$pmhc))
d_heatmaps <- d_parts <- d_values <- list()
for(k in c('raw',paste0('iteration=',iterations))) {
  o <- obj_sub
  o$pmhc <- as.character(o$pMHC_classification)
  slot <- if(k=='raw') 'counts' else 'data'
  if(k!='raw') o@assays$pMHC@data <- scaled_iterations[[k]]
  set.seed(seed)
  hm <- ITRAP2::pmhc_heatmap(o,slot=slot,
    hm_breaks=if(k=='raw') c(0,5,10) else c(-5,0,10),
    hm_palette=c('blue','white','red'),pmhc_order=rows_d,
    clones_order=as.character(clones_d$clone_id),clones=as.character(clones_d$clone_id),
    conditions=NULL,column_split_var=NULL,highlight_pmhc.tcr=FALSE,
    custom_annotations='pmhc',
    show_legend_ann=FALSE,show_heatmap_legend=TRUE,show_row_names=FALSE,
    clean_mat=FALSE,verbose=FALSE)
  hm@matrix_legend_param$title <- if(k=='raw') 'Raw UMI' else 'Scaled'
  d_heatmaps[[k]] <- hm
  g <- grid::grid.grabExpr(draw(hm,padding=grid::unit(c(2,2,2,12),'mm')),width=4,height=3)
  d_parts[[k]] <- cowplot::plot_grid(
    cowplot::ggdraw()+cowplot::draw_label(k,fontface='bold',size=11),
    cowplot::ggdraw()+cowplot::draw_grob(g),ncol=1,rel_heights=c(.08,.92))
  m <- hm@matrix
  expected <- if(k=='raw') raw_bc else scaled_iterations[[k]]
  stopifnot(isTRUE(all.equal(as.vector(m),as.vector(expected[
    unname(pmhc_to_bc[rownames(m)]),colnames(m),drop=FALSE]),check.attributes=FALSE)))
  tab <- long_matrix(m); names(tab)[3:4] <- c('pmhc','GEM')
  tab$state <- k;tab$Barcode <- unname(pmhc_to_bc[tab$pmhc])
  tab$clone_id <- as.character(obj_sub@meta.data[tab$GEM,'clone_id'])
  d_values[[k]] <- tab
}
fig2s_d <- cowplot::plot_grid(plotlist=d_parts,ncol=3)
save_panel(fig2s_d,'d',12,10)
# Individual views keep every GEM strip readable and are also printed.
for(k in names(d_parts)) {
  print(d_parts[[k]])
  stem <- paste0('d_',gsub('=','_',k))
  for(ext in c('png','svg')) ggplot2::ggsave(file.path(output_dir,
    paste0('SupplementaryFigure2',stem,'.',ext)),plot=d_parts[[k]],
    width=4,height=3,dpi=300,bg='white')
}
add_table('d_heatmap_values','d','Exact unclipped plotted values for raw and six donor-scaled heatmaps; row/column indices preserve display order.',bind_rows(d_values))
gems_d <- colnames(d_heatmaps[[1]]@matrix)
add_table('d_GEM_annotations','d','Heatmap GEM order, donor, saved clone and pMHC classifications; categorical colours are display-only.',
  data.frame(column_order=seq_along(gems_d),GEM=gems_d,donor='BC390',
    clone_id=as.character(obj_sub@meta.data[gems_d,'clone_id']),
    clone_size=obj_sub@meta.data[gems_d,'clone_size'],
    pMHC_classification=as.character(obj_sub@meta.data[gems_d,'pMHC_classification'])))
add_table('d_row_order','d','Top-to-bottom pMHC order used for every panel-d heatmap.',
  data.frame(row_order=seq_along(rows_d),pmhc=rows_d,Barcode=unname(pmhc_to_bc[rows_d])))

## Export plotting data ##
add_table('_input_files','all','Read-only saved input files and their MD5 identifiers.',
  data.frame(dataset=names(input_files),path=unname(input_files),md5=unname(input_md5)))
add_table('_settings','all','Scaling, smoothing, sampling and display parameters.',
  data.frame(setting=c('seed','outlier_z','display_iterations','in_house_downsample_rate',
    'tenx_downsample_rate','BC_for_c_d','example_clone','example_pmhc','smooth_span',
    'smooth_degree','smooth_family','smooth_upper_quantile','d_clone_minimum'),
    value=c(as.character(seed),'3','0:5','0.5','0.02','BC390',example_clone,example_pmhc,
      '1','1','symmetric','0.85','>5 GEMs')))
notes <- c(
  'Panel a estimates scaling parameters across all in-house GEMs. Panels c/d estimate them within BC390; only iterations 0-5 are displayed. All 100 pMHCs enter both scaling calculations.',
  'Panel b uses score_pmhc_noise with per_clone sampling. Its returned entropy comes from the final sampled clone, not the mean over sampled clones. Sampling order and the contributing clone are exported.',
  'Initial entropy seeds are 100+j for in-house and 110+j for 10x, j=1,2,3 for counts,data,scale.data. Downsample rates are 0.5 and 0.02. Seurat subset calls WhichCells(seed=1), resetting the random-number state before sampling; the three layers therefore use the same clone sequence within each dataset.',
  'Panel-a entropy annotations use the saved noise_score table.',
  'Panel c/d zero iteration-specific means or SDs are replaced with the final nonzero value from the complete donor-level parameter sequence. Exported tables identify each replacement.',
  'Panel c smoothing is evaluated for the example clone with the saved cell order, clipping at the 0.85 quantile and span 1 symmetric degree 1 LOESS.',
  'Panel d uses the 24 selected pMHC rows and 441 ordered BC390 GEMs. The row and GEM order are exported.',
  '__MISSING__ represents absent values; identifiers and unrounded values are exported.'
)
index <- write_supplementary_source_tables(2,tables,descriptions,panel_ids,
  project_root=project_root,notes=notes)
writeLines(capture.output(sessionInfo()),file.path(output_dir,'sessionInfo.txt'))
writeLines(c('ScaleDataNoOutliers',deparse(ITRAP2::ScaleDataNoOutliers),
 'smooth_pmhc',deparse(ITRAP2::smooth_pmhc),'score_pmhc_noise',deparse(ITRAP2::score_pmhc_noise)),
 file.path(output_dir,'ITRAP2_function_snapshot.txt'))
writeLines(notes,file.path(output_dir,'reproduction_notes.txt'))
stopifnot(identical(unname(tools::md5sum(input_files)),unname(input_md5)))
if(opened_device) grDevices::dev.off()
supplementary_figure2_panels <- list(a=fig2s_a,b=fig2s_b,c=fig2s_c,d=fig2s_d)
supplementary_figure2_source_data <- tables
message('Supplementary Figure2 complete: panels a--d printed/exported; ',nrow(index),
        ' source tables verified; input files unchanged.')
