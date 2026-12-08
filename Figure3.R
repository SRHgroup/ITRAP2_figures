# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Figure 3: permutation filtering of TCR-pMHC assignments.
# From the repository directory in RStudio:
#   source("Figure3.R")
# Set ITRAP2_PROJECT_ROOT when running from another directory.
# Reads the saved ones and tenx objects; prints computational panels a,c,d.
# Panel b is the separately prepared BioRender schematic.
# Batch use: open an explicit graphics device before sourcing.
# Tested with R 4.3.1, Seurat 4.4.0, SeuratObject 5.0.1, ITRAP2 0.1.0.
# Exact package versions and input checksums are retained below.

## Setup ##
if (!interactive() && grDevices::dev.cur() == 1L) {
  stop("Source Figure3.R in RStudio, or open a graphics device before sourcing ",
       "it in a batch run. No default Rplots.pdf will be overwritten.")
}
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".")
required_packages <- c("Seurat", "SeuratObject", "ITRAP2", "dplyr", "tidyr",
                       "tibble", "ggplot2", "ComplexHeatmap", "circlize",
                       "cowplot", "patchwork", "Matrix", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(Seurat)
  library(ITRAP2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(cowplot)
  library(patchwork)
})
source(file.path(project_root, "Figure3_helper.R"), local = TRUE)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(100)
fig3_input_files <- c(
  ones = file.path(project_root, "input_data/saved_objects", "ones.Rds"),
  tenx = file.path(project_root, "input_data/saved_objects", "10x_Dataset_NOGEX_.Rds"))
if (!all(file.exists(fig3_input_files))) {
  stop("Missing Figure 3 inputs: ",
       paste(fig3_input_files[!file.exists(fig3_input_files)], collapse = ", "))
}
ones <- readRDS(fig3_input_files[["ones"]])
tenx <- readRDS(fig3_input_files[["tenx"]])
fig3_check_input(ones, "In-house")
fig3_check_input(tenx, "10x")
fig3_input_md5 <- tools::md5sum(fig3_input_files)
fig3_session_info <- utils::sessionInfo()
fig3_package_versions <- vapply(required_packages, function(p)
  as.character(utils::packageVersion(p)), character(1))
fig3_itrap2_description <- utils::packageDescription("ITRAP2")

# Panels a/c display saved per-GEM assignments within 10x donor 1 clonotypes.

## a: Assignments before permutation filtering ##
fig3_ac_donor <- "ds1" # 10x donor 1.
# Display 20 selected pMHC rows in annotation order.
fig3_ac_rows <- c("A0201_ELAGIGILTV", "A0201_LLDFVRFMGV", "A0201_CLGGLLTMV",
  "A0201_FLYALALLL", "A0201_GILGFVFTL", "A0201_GLCTLVAML", "A2402_CYTWNQMNL",
  "A0201_KLQCVDLHV", "A0301_KLGGALQAK", "A0301_RLRAEAQVK", "A0301_RIAAWMATY",
  "A1101_IVTDFSVIK", "A1101_AVFDRKSDAK", "A2402_QYDPVAALF", "B0702_QPRAPIRPI",
  "B0702_RPHERNGFTVL", "B0801_RAKFKQLL", "B0801_FLRGRAYGL", "A2402_AYSSAGASI",
  "B0801_AAKGRGAAL")
fig3_ac_md <- tenx@meta.data
fig3_ac_md$cell_id <- rownames(fig3_ac_md)
fig3_ac_md <- fig3_ac_md[as.character(fig3_ac_md$donor) == fig3_ac_donor, , drop = FALSE]
fig3_ac_clone_table <- fig3_ac_md |>
  dplyr::select(clone_id, clone_size) |>
  dplyr::filter(!is.na(clone_id), clone_size > 5) |>
  dplyr::arrange(dplyr::desc(clone_size)) |>
  dplyr::distinct()
fig3_ac_clones <- as.character(fig3_ac_clone_table$clone_id)
stopifnot(!anyDuplicated(fig3_ac_clones), length(fig3_ac_clones) > 0)
fig3_ac_md <- fig3_ac_md[fig3_ac_md$clone_id %in% fig3_ac_clones, , drop = FALSE]
# Retain saved GEM order within each clone.
fig3_ac_md <- fig3_ac_md[order(match(fig3_ac_md$clone_id, fig3_ac_clones)), , drop = FALSE]
fig3_ac_cells <- fig3_ac_md$cell_id
fig3_ac_clone_sizes <- as.integer(table(factor(fig3_ac_md$clone_id, levels = fig3_ac_clones)))
stopifnot(identical(fig3_ac_clone_sizes, as.integer(fig3_ac_clone_table$clone_size)))
fig3_ac_clone_table$first_column <- c(1L, head(cumsum(fig3_ac_clone_sizes), -1L) + 1L)
fig3_ac_clone_table$last_column <- cumsum(fig3_ac_clone_sizes)
fig3_ac_barcode_map <- setNames(tenx@misc$pmhc$Barcode, tenx@misc$pmhc$pmhc)
stopifnot(all(vapply(fig3_ac_rows, function(x) sum(tenx@misc$pmhc$pmhc == x, na.rm = TRUE), integer(1)) == 1L))
fig3_ac_matrix <- as.matrix(SeuratObject::GetAssayData(tenx, assay = "pMHC", layer = "counts")
  [unname(fig3_ac_barcode_map[fig3_ac_rows]), fig3_ac_cells, drop = FALSE])
rownames(fig3_ac_matrix) <- fig3_ac_rows
stopifnot(identical(colnames(fig3_ac_matrix), fig3_ac_cells))

# A passing per-GEM assignment gives a frame spanning its clone.
# Supporting-cell counts and fractions distinguish partial from unanimous support.
fig3_ac_saved_pairs <- fig3_ac_md |>
  dplyr::select(cell_id, clone_id, pMHC_classification, pMHC_pvalues, pMHC_wclone_pvalues) |>
  dplyr::filter(!is.na(pMHC_classification), pMHC_classification != "Negative") |>
  tidyr::separate_rows(pMHC_classification, pMHC_pvalues, pMHC_wclone_pvalues, sep = ":") |>
  dplyr::mutate(pMHC_pvalues = as.numeric(pMHC_pvalues),
                pMHC_wclone_pvalues = as.numeric(pMHC_wclone_pvalues))
fig3_ac_current_feature_union <- tenx@misc$pmhc$pmhc[
  tenx@misc$pmhc$pmhc %in% unique(fig3_ac_saved_pairs$pMHC_classification)]
fig3_a_frames <- fig3_ac_frame_table(dplyr::filter(fig3_ac_saved_pairs, pMHC_wclone_pvalues < .01))
fig3_c_frames <- fig3_ac_frame_table(dplyr::filter(fig3_ac_saved_pairs,
  pMHC_pvalues < .05, pMHC_wclone_pvalues < .001))

fig3_ac_palette <- fig3_ac_make_palette(fig3_ac_clones)
fig3_ac_colour_fun <- circlize::colorRamp2(c(0, 5, 10), c("blue", "white", "red"))
fig3_a_heatmap <- fig3_ac_make_heatmap(TRUE)
fig3_c_heatmap <- fig3_ac_make_heatmap(FALSE) # Share row labels with panel a.
fig3_a <- grid::grid.grabExpr(fig3_a_draw(), width = 7.6, height = 5)
grid::grid.newpage(); grid::grid.draw(fig3_a)

## b: Permutation-test schematic ##
message("Figure3b uses the separately prepared BioRender schematic; no data calculation is required.")

## c: Assignments after permutation and within-clone filtering ##
# Require permutation p < 0.05 and within-clone p < 0.001 here; panel a
# requires within-clone p < 0.01. Both filters change between the panels.
fig3_c <- grid::grid.grabExpr(fig3_c_draw(), width = 7.6, height = 5)
grid::grid.newpage(); grid::grid.draw(fig3_c)
fig3_ac_provenance <- list(
  donor = fig3_ac_donor, selection = "clone_size>5; descending size; all member GEMs",
  assay = "pMHC", layer = "counts", colour_breaks = c(0, 5, 10),
  displayed_features = fig3_ac_rows,
  full_current_assignment_feature_union = fig3_ac_current_feature_union,
  current = c(clones = length(fig3_ac_clones), gems = length(fig3_ac_cells),
    displayed_features = length(fig3_ac_rows), full_assignment_features = length(fig3_ac_current_feature_union),
    a_frames = nrow(fig3_a_frames), c_frames = nrow(fig3_c_frames)),
  stale_group_gems = sum(fig3_ac_md$clonal_metrics_stale),
  stale_groups = dplyr::n_distinct(fig3_ac_md$clone_id[fig3_ac_md$clonal_metrics_stale]),
  a_filter = "saved within-clone p<.01",
  c_filter = "saved permutation p<.05 AND saved within-clone p<.001",
  frame_interpretation = "Any passing saved per-GEM assignment gives a frame spanning its clone.",
  legend_note = "A/C raw-count scale0/5/10 differs from the transformed-value legend in panel d.")
fig3_ac_source_data <- list(matrix = fig3_ac_matrix, clones = fig3_ac_clone_table,
  cell_order = fig3_ac_cells, a_frames = fig3_a_frames, c_frames = fig3_c_frames,
  full_current_assignment_features = fig3_ac_current_feature_union)

## d: Clone signal, concordance and permutation statistics ##
# Display the saved SMOOTHED layer; the permutation test independently uses
# SCALED values from all GEMs. Retain features with summed RAW clone UMIs >10.
fig3_d_settings <- list(clone='3487_2473', display_layer='scale.data',
  permutation_layer='data', raw_sum_threshold=10, npos_threshold=2,
  concordance_z=1.2, concordance_fraction=.5, exclude_top_pmhc=TRUE,
  permutation_seed=100L, jitter_seed=101L, n_permutations=1000L,
  stability_threshold=1, observed_stability='all GEMs', fisher_df=4,
  adjustment='none', p_digits=3L, display_offset=.0001)
fig3_d_cells <- which(ones$clone_id == fig3_d_settings$clone)
fig3_d_raw <- SeuratObject::GetAssayData(ones,assay='pMHC',layer='counts')
fig3_d_features <- rownames(fig3_d_raw)[
  rowSums(fig3_d_raw[,fig3_d_cells,drop=FALSE]) > fig3_d_settings$raw_sum_threshold]
fig3_d_labels <- unname(setNames(ones@misc$pmhc$pmhc,
  ones@misc$pmhc$Barcode)[fig3_d_features])
stopifnot(length(fig3_d_cells)==38L,length(fig3_d_features)==28L,
          !anyNA(fig3_d_labels),!anyDuplicated(fig3_d_labels))
fig3_d_matrix <- as.matrix(SeuratObject::GetAssayData(ones,assay='pMHC',
  layer=fig3_d_settings$display_layer)[fig3_d_features,fig3_d_cells,drop=FALSE])
fig3_d_scaled <- as.matrix(SeuratObject::GetAssayData(ones,assay='pMHC',
  layer=fig3_d_settings$permutation_layer)[fig3_d_features,,drop=FALSE])
stopifnot(all(is.finite(fig3_d_matrix)),all(is.finite(fig3_d_scaled)))
fig3_d_npos <- rowSums(fig3_d_matrix > fig3_d_settings$npos_threshold)
fig3_d_clone_object <- subset(ones,cells=colnames(ones)[fig3_d_cells])
fig3_d_concordance <- getFromNamespace('calculate_pmhc_concordance','ITRAP2')(
  clone_obj=fig3_d_clone_object,slot=fig3_d_settings$display_layer,
  preserve_pmhc=fig3_d_features,z_score_c=fig3_d_settings$concordance_z,
  fraction_c=fig3_d_settings$concordance_fraction,
  exclude_top_pmhc=fig3_d_settings$exclude_top_pmhc)

# Calculate stability over all GEMs and apply no multiplicity adjustment.
# Each draw samples the target clone size without replacement; all features
# and statistics use the same sampled GEMs.
fig3_d_observed_mean <- rowMeans(fig3_d_scaled[,fig3_d_cells,drop=FALSE])
fig3_d_observed_stability <- rowMeans(fig3_d_scaled > fig3_d_settings$stability_threshold)
fig3_d_clone_stability <- rowMeans(
  fig3_d_scaled[,fig3_d_cells,drop=FALSE] > fig3_d_settings$stability_threshold)
fig3_d_mean_exceedances <- fig3_d_stability_exceedances <- numeric(length(fig3_d_features))
set.seed(fig3_d_settings$permutation_seed)
for (i in seq_len(fig3_d_settings$n_permutations)) {
  sampled <- fig3_d_scaled[,sample(ncol(fig3_d_scaled),length(fig3_d_cells),
                                   replace=FALSE),drop=FALSE]
  fig3_d_mean_exceedances <- fig3_d_mean_exceedances +
    (rowMeans(sampled) >= fig3_d_observed_mean)
  fig3_d_stability_exceedances <- fig3_d_stability_exceedances +
    (rowMeans(sampled > fig3_d_settings$stability_threshold) >= fig3_d_observed_stability)
}
fig3_d_p_mean <- fig3_d_mean_exceedances/fig3_d_settings$n_permutations
fig3_d_p_stability <- fig3_d_stability_exceedances/fig3_d_settings$n_permutations
fig3_d_p_combined <- stats::pchisq(-2*(log(fig3_d_p_mean)+log(fig3_d_p_stability)),
  df=fig3_d_settings$fisher_df,lower.tail=FALSE)
fig3_d_p_rounded <- round(fig3_d_p_combined,fig3_d_settings$p_digits)
fig3_d_stats <- data.frame(Barcode=fig3_d_features,pmhc=fig3_d_labels,
  n_GEMs=length(fig3_d_cells),
  raw_sum=as.numeric(rowSums(fig3_d_raw[fig3_d_features,fig3_d_cells,drop=FALSE])),
  npos=as.integer(fig3_d_npos),concordance=as.numeric(fig3_d_concordance[fig3_d_features]),
  observed_clone_mean=as.numeric(fig3_d_observed_mean),
  observed_global_stability=as.numeric(fig3_d_observed_stability),
  observed_clone_stability=as.numeric(fig3_d_clone_stability),
  mean_exceedances=fig3_d_mean_exceedances,
  stability_exceedances=fig3_d_stability_exceedances,
  p_mean=fig3_d_p_mean,p_stability=fig3_d_p_stability,
  p_combined=as.numeric(fig3_d_p_combined),p_value=as.numeric(fig3_d_p_rounded),
  displayed_neg_log10=-log10(fig3_d_p_rounded+fig3_d_settings$display_offset))
stopifnot(all(is.finite(fig3_d_stats$p_value)),
          all(fig3_d_stats$p_value>=0 & fig3_d_stats$p_value<=1))

fig3_d_dot_data <- data.frame(
  Barcode=rep(fig3_d_features,times=length(fig3_d_cells)),
  pmhc=factor(rep(fig3_d_labels,times=length(fig3_d_cells)),levels=rev(fig3_d_labels)),
  GEM=rep(colnames(ones)[fig3_d_cells],each=length(fig3_d_features)),
  value=as.numeric(fig3_d_matrix))
fig3_d_stats$pmhc <- factor(fig3_d_stats$pmhc,levels=rev(fig3_d_labels))
fig3_d_row_lines <- seq(.5,length(fig3_d_features)+.5)
fig3_d_theme <- ggplot2::theme_classic(base_size=10) +
  ggplot2::theme(legend.position='none',axis.text.y=ggplot2::element_text(size=8),
                 plot.margin=ggplot2::margin(4,4,4,4))
fig3_d_dots <- ggplot2::ggplot(fig3_d_dot_data,ggplot2::aes(value,pmhc,colour=pmhc)) +
  ggplot2::geom_hline(yintercept=fig3_d_row_lines,linetype='dashed',colour='grey75',linewidth=.35) +
  # Only the categorical y position is jittered; measured x values stay exact.
  ggplot2::geom_point(position=ggplot2::position_jitter(width=0,height=.3,
    seed=fig3_d_settings$jitter_seed),size=.85) +
  ggplot2::labs(x='Smoothed scaled\npMHC signal',y=NULL) +
  ggplot2::guides(colour='none') + fig3_d_theme
fig3_d_concordance_plot <- ggplot2::ggplot(fig3_d_stats,ggplot2::aes(concordance,pmhc)) +
  ggplot2::geom_hline(yintercept=fig3_d_row_lines,linetype='dashed',colour='grey75',linewidth=.35) +
  ggplot2::geom_col(fill='steelblue',width=.9) +
  ggplot2::scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1)) +
  ggplot2::labs(x='Concordance',y=NULL) + fig3_d_theme +
  ggplot2::theme(axis.text.y=ggplot2::element_blank(),axis.ticks.y=ggplot2::element_blank())
fig3_d_p_plot <- ggplot2::ggplot(fig3_d_stats,ggplot2::aes(displayed_neg_log10,pmhc)) +
  ggplot2::geom_hline(yintercept=fig3_d_row_lines,linetype='dashed',colour='grey75',linewidth=.35) +
  ggplot2::geom_col(fill='steelblue',width=.9) +
  ggplot2::geom_vline(xintercept=-log10(.05),colour='red',linewidth=.4) +
  ggplot2::scale_x_continuous(breaks=0:4) + ggplot2::coord_cartesian(xlim=c(0,4)) +
  ggplot2::labs(x='-log10(p + 0.0001)',y=NULL) + fig3_d_theme +
  ggplot2::theme(axis.text.y=ggplot2::element_blank(),axis.ticks.y=ggplot2::element_blank())

# Resolve the same automatic palette as clonal_pmhc_heatmap(), then display
# its matrix as tiles with shared categorical row geometry. This keeps the
# 28 heatmap rows aligned exactly with the three numerical plots.
fig3_d_heatmap_matrix <- fig3_d_matrix
rownames(fig3_d_heatmap_matrix) <- paste0('npos=',fig3_d_npos)
fig3_d_heatmap <- ComplexHeatmap::Heatmap(fig3_d_heatmap_matrix,
  cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=TRUE,row_names_side='left',
  show_column_names=FALSE,row_names_gp=grid::gpar(fontsize=8),
  rect_gp=grid::gpar(col='grey',lwd=.2),
  heatmap_legend_param=list(title='Smoothed scaled signal',direction='horizontal',
    legend_width=grid::unit(3.2,'cm'),title_gp=grid::gpar(fontsize=8),
    labels_gp=grid::gpar(fontsize=8)))
fig3_d_colour_function <- fig3_d_heatmap@matrix_color_mapping@col_fun
fig3_d_colour_breaks <- attr(fig3_d_colour_function,'breaks')
fig3_d_legend_ticks <- pretty(range(fig3_d_colour_breaks),n=4)
fig3_d_colour_limits <- range(fig3_d_legend_ticks,fig3_d_colour_breaks)
fig3_d_colour_anchors <- sort(unique(c(fig3_d_colour_limits,fig3_d_colour_breaks)))
fig3_d_heatmap_data <- fig3_d_dot_data
fig3_d_heatmap_data$cell_index <- rep(seq_along(fig3_d_cells),each=length(fig3_d_features))
fig3_d_heatmap_plot <- ggplot2::ggplot(fig3_d_heatmap_data,
  ggplot2::aes(cell_index,pmhc,fill=value)) +
  ggplot2::geom_tile(width=1,height=1,colour='grey75',linewidth=.08) +
  ggplot2::scale_x_continuous(limits=c(.5,length(fig3_d_cells)+.5),
    expand=ggplot2::expansion(mult=0),breaks=NULL) +
  ggplot2::scale_y_discrete(labels=setNames(paste0('npos=',fig3_d_npos),fig3_d_labels)) +
  ggplot2::scale_fill_gradientn(
    colours=unname(fig3_d_colour_function(fig3_d_colour_anchors)),
    values=scales::rescale(fig3_d_colour_anchors,from=fig3_d_colour_limits),
    limits=fig3_d_colour_limits,breaks=fig3_d_legend_ticks,oob=scales::squish,
    name='Smoothed scaled signal',
    guide=ggplot2::guide_colourbar(direction='horizontal',title.position='top',
      barwidth=grid::unit(4,'cm'),barheight=grid::unit(.3,'cm'))) +
  ggplot2::labs(x=NULL,y=NULL) + fig3_d_theme +
  ggplot2::theme(axis.line=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),
                 legend.position='bottom')
fig3_d <- patchwork::wrap_plots(fig3_d_heatmap_plot,fig3_d_dots,
  fig3_d_concordance_plot,fig3_d_p_plot,nrow=1,widths=c(2.6,5.6,1.5,1.8),
  guides='collect') & ggplot2::theme(legend.position='bottom',
    plot.background=ggplot2::element_rect(fill='white',colour=NA))
fig3_d_source_data <- list(settings=fig3_d_settings,
  GEMs=data.frame(GEM=colnames(ones)[fig3_d_cells],donor=ones$BC[fig3_d_cells]),
  smoothed_matrix=fig3_d_matrix,points=fig3_d_dot_data,feature_statistics=fig3_d_stats)
print(fig3_d)

## Panel objects ##
figure3_panels <- list(a = fig3_a, b = NULL, c = fig3_c, d = fig3_d)
figure3_source_data <- list(ac = fig3_ac_source_data, d = fig3_d_source_data)
figure3_provenance <- list(
  input_md5 = fig3_input_md5, package_versions = fig3_package_versions,
  itrap2_description = fig3_itrap2_description, session_info = fig3_session_info,
  ac = fig3_ac_provenance, d = fig3_d_settings,
  schematic_b = "Prepared separately in BioRender.",
  d_method_note = "Permutation statistics use all-GEM observed stability, 1000 draws, seed 100 and no multiplicity adjustment.")
message("Figure 3 panels a, c and d are available in figure3_panels; ",
        "source values and settings are in figure3_source_data and figure3_provenance.")

## Export panel values and annotations ##
# Export the already calculated values, retaining zero-valued matrix entries.
# Matrix indices are 1-based; row order is top-to-bottom, GEM order left-to-right.
source(file.path(project_root, "export_figure_source_data.R"))
fig3_csv_ac_rows <- data.frame(
  row_index = seq_along(fig3_ac_rows), pmhc = fig3_ac_rows,
  Barcode = unname(fig3_ac_barcode_map[fig3_ac_rows]))
fig3_csv_ac_gems <- data.frame(gem_index = seq_along(fig3_ac_cells),
  GEM = fig3_ac_cells, fig3_ac_md[, intersect(c("donor", "clone_id", "clone_size",
    "clone_id_old", "clone_size_old", "clonal_metrics_stale", "clone_membership_changed",
    "tcr_call_changed", "sequence_annotations_stale", "clone_contains_unresolved_namespace"),
    names(fig3_ac_md)), drop = FALSE], row.names = NULL)
fig3_csv_ac_clones <- data.frame(clone_index = seq_along(fig3_ac_clones),
  fig3_ac_clone_table, colour = unname(fig3_ac_palette[fig3_ac_clones]), row.names = NULL)
fig3_csv_ac_pairs <- as.data.frame(fig3_ac_saved_pairs)
fig3_csv_ac_pairs$gem_index <- match(fig3_csv_ac_pairs$cell_id, fig3_ac_cells)
fig3_csv_ac_pairs$row_index <- match(fig3_csv_ac_pairs$pMHC_classification, fig3_ac_rows)
fig3_csv_ac_pairs$displayed_feature <- !is.na(fig3_csv_ac_pairs$row_index)
fig3_csv_ac_pairs$passes_a <- !is.na(fig3_csv_ac_pairs$pMHC_wclone_pvalues) &
  fig3_csv_ac_pairs$pMHC_wclone_pvalues < .01
fig3_csv_ac_pairs$passes_c <- !is.na(fig3_csv_ac_pairs$pMHC_pvalues) &
  !is.na(fig3_csv_ac_pairs$pMHC_wclone_pvalues) &
  fig3_csv_ac_pairs$pMHC_pvalues < .05 & fig3_csv_ac_pairs$pMHC_wclone_pvalues < .001
fig3_csv_d_values <- as.data.frame(fig3_d_dot_data)
fig3_csv_d_values$pmhc <- as.character(fig3_csv_d_values$pmhc)
fig3_csv_d_values$row_index <- match(fig3_csv_d_values$Barcode, fig3_d_features)
fig3_csv_d_values$gem_index <- match(fig3_csv_d_values$GEM, colnames(fig3_d_matrix))
fig3_csv_d_values$raw_count <- as.numeric(
  fig3_d_raw[fig3_d_features, fig3_d_cells, drop = FALSE])
fig3_csv_d_values$scaled_value <- as.numeric(fig3_d_scaled[, fig3_d_cells, drop = FALSE])
fig3_csv_d_stats <- as.data.frame(fig3_d_stats)
fig3_csv_d_stats$pmhc <- as.character(fig3_csv_d_stats$pmhc)
fig3_csv_d_stats$row_index <- match(fig3_csv_d_stats$Barcode, fig3_d_features)
fig3_csv_d_gems <- data.frame(gem_index = seq_along(fig3_d_cells),
  fig3_d_source_data$GEMs, clone_id = fig3_d_settings$clone)
fig3_csv_d_pool <- data.frame(gem_index = seq_len(ncol(fig3_d_scaled)),
  GEM = colnames(fig3_d_scaled),
  donor = ones$BC[match(colnames(fig3_d_scaled), colnames(ones))],
  target_clone_member = colnames(fig3_d_scaled) %in% colnames(fig3_d_matrix))
figure3_csv_tables <- list(
  Figure3ac_tenx_heatmap_values = data.frame(
    row_index = rep(seq_len(nrow(fig3_ac_matrix)), times = ncol(fig3_ac_matrix)),
    gem_index = rep(seq_len(ncol(fig3_ac_matrix)), each = nrow(fig3_ac_matrix)),
    raw_count = as.numeric(fig3_ac_matrix)),
  Figure3ac_tenx_heatmap_rows = fig3_csv_ac_rows,
  Figure3ac_tenx_heatmap_gems = fig3_csv_ac_gems,
  Figure3ac_tenx_heatmap_clones = fig3_csv_ac_clones,
  Figure3ac_saved_assignments = fig3_csv_ac_pairs,
  Figure3a_assignment_frames = as.data.frame(fig3_a_frames),
  Figure3c_assignment_frames = as.data.frame(fig3_c_frames),
  Figure3ac_current_feature_union = data.frame(
    annotation_order = seq_along(fig3_ac_current_feature_union),
    pmhc = fig3_ac_current_feature_union,
    displayed = fig3_ac_current_feature_union %in% fig3_ac_rows),
  Figure3ac_settings = fig3_csv_settings(fig3_ac_provenance),
  Figure3b_schematic_note = data.frame(note = figure3_provenance$schematic_b,
    numerical_data = "None: conceptual schematic, not an experimental measurement."),
  Figure3d_clone_values = fig3_csv_d_values,
  Figure3d_feature_statistics = fig3_csv_d_stats,
  Figure3d_clone_gems = fig3_csv_d_gems,
  Figure3d_permutation_reference_values = data.frame(
    row_index = rep(seq_len(nrow(fig3_d_scaled)), times = ncol(fig3_d_scaled)),
    gem_index = rep(seq_len(ncol(fig3_d_scaled)), each = nrow(fig3_d_scaled)),
    scaled_value = as.numeric(fig3_d_scaled)),
  Figure3d_permutation_reference_gems = fig3_csv_d_pool,
  Figure3d_settings = fig3_csv_settings(c(fig3_d_settings, list(
    RNG_kind = "Mersenne-Twister", RNG_normal_kind = "Inversion", RNG_sample_kind = "Rejection",
    permutation_reference_GEMs = ncol(fig3_d_scaled), sampling_replacement = FALSE,
    significance_line_p = .05, significance_line_x = -log10(.05),
    row_order = "row_index 1 is the top plotted feature"))),
  Figure3_inputs = data.frame(input = names(fig3_input_files),
    path = unname(fig3_input_files), md5 = unname(fig3_input_md5)),
  Figure3_package_versions = data.frame(package = names(fig3_package_versions),
    version = unname(fig3_package_versions)))
figure3_csv_descriptions <- c(
  "Shared A/C raw-count matrix, including zeros; join row_index and gem_index to the row and GEM tables.",
  "Displayed top-to-bottom pMHC order and unique assay barcode mapping for both heatmaps.",
  "Displayed left-to-right GEM order, clone membership and stored metadata flags.",
  "Displayed current clone order, sizes, inclusive matrix column bounds and annotation colours.",
  "Saved per-GEM assignments and p-values before display filtering, with A/C eligibility and displayed-row indicators.",
  "Panel A green frames: current clone bounds, pMHC row and supporting-GEM counts/fractions.",
  "Panel C green frames: current clone bounds, pMHC row and supporting-GEM counts/fractions.",
  "Full current union of saved assignment labels in annotation order; only the marked 20 rows are displayed.",
  "Heatmap selection, layer, thresholds, displayed counts and saved-metric definitions.",
  "Panel B is a separately prepared conceptual BioRender schematic and has no numerical source data.",
  "Exact D heatmap/scatter measurements, including display signal, raw count and scaled target-clone signal; y jitter changes no measured value.",
  "D feature order, npos, concordance, permutation observed statistics, exceedances, component/combined p-values and plotted bar values.",
  "D target-clone GEM display order, donor and clone identifier.",
  "Full scaled reference matrix used by D permutations; row_index joins feature_statistics and gem_index joins permutation_reference_gems.",
  "D permutation reference GEM order and target-clone membership, retaining the original sampling population.",
  "D filtering, concordance, permutation/RNG, rounding and display settings.",
  "Saved input object paths and MD5 checksums taken by this run.",
  "Versions of the packages used by this run.")
names(figure3_csv_descriptions) <- names(figure3_csv_tables)
figure3_csv_panels <- setNames(c(rep("a,c", 5), "a", "c", "a,c", "a,c", "b",
  rep("d", 6), "a,c,d", "a,c,d"), names(figure3_csv_tables))
figure3_csv_export <- write_figure_source_tables(figure = 3L,
  tables = figure3_csv_tables, descriptions = figure3_csv_descriptions,
  panels = figure3_csv_panels, project_root = project_root,
  notes = c(
    "Figure3 is the permutation figure. Panel b is a BioRender schematic with no numerical observations.",
    "A/C group cells by saved clone membership and display their stored per-GEM predictions and p-values.",
    "A/C display the same 20 manuscript rows and exact GEM order. The full current saved-label union has 49 features; the remaining rows are not plotted.",
    "A frames require saved within-clone p<.01. C adds saved permutation p<.05 AND tightens within-clone p to<.001, so C is not a permutation-only contrast.",
    "A/C supporting fractions quantify the proportion of clone members with a passing saved assignment.",
    "D displays the saved smoothed layer but calculates permutations from the saved scaled layer; concordance retains the original tie/exclude-top-feature rules.",
    figure3_provenance$d_method_note,
    "D uses all-GEM observed stability, no multiplicity adjustment, 1000 draws and seed 100.",
    "Every matrix entry is exported, including zeros. Missing table values are not evidence of absent biological response."))
