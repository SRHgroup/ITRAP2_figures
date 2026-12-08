# Functions for Supplementary Figure 1.
# Loaded by SupplementaryFigure1.R into the same environment as the panel code.

supp1_build <- function(object, dataset, donor, panel, within_cutoff) {
  stopifnot(inherits(object,"Seurat"),all(c("clone_id","clone_size","pMHC_classification",
    "pMHC_pvalues","pMHC_wclone_pvalues") %in% names(object@meta.data)))
  md <- object@meta.data
  md$cell_id <- rownames(md)
  donor_column <- if(dataset=="in_house") "BC" else "donor"
  md <- md[!is.na(md[[donor_column]]) & as.character(md[[donor_column]])==donor, ,drop=FALSE]
  clones <- md |> dplyr::filter(!is.na(clone_id),clone_size>5) |>
    dplyr::select(clone_id,clone_size) |> dplyr::distinct() |>
    dplyr::arrange(dplyr::desc(clone_size))
  stopifnot(nrow(clones)>0,!anyDuplicated(clones$clone_id))
  clones$clone_id <- as.character(clones$clone_id)
  candidates <- md[md$clone_id %in% clones$clone_id,,drop=FALSE]
  # Sample at most 16,000 GEMs with seed 123, then arrange by clone size.
  max_gems <- 16000L
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(123)
  sampled_ids <- if(nrow(candidates)>max_gems) sample(candidates$cell_id,max_gems) else candidates$cell_id
  plotted <- candidates[match(sampled_ids,candidates$cell_id),,drop=FALSE]
  plotted <- plotted[order(match(plotted$clone_id,clones$clone_id)),,drop=FALSE]
  plotted$gem_index <- seq_len(nrow(plotted))
  clones$n_donor_gems <- as.integer(table(factor(candidates$clone_id,levels=clones$clone_id)))
  clones$n_plotted_gems <- as.integer(table(factor(plotted$clone_id,levels=clones$clone_id)))
  clones$last_column <- cumsum(clones$n_plotted_gems)
  clones$first_column <- clones$last_column-clones$n_plotted_gems+1L
  clones$first_column[clones$n_plotted_gems==0] <- NA_integer_
  clones$last_column[clones$n_plotted_gems==0] <- NA_integer_
  palette <- setNames(getFromNamespace("get_random_grid_colors","ITRAP2")(nrow(clones),seed=3),sort(clones$clone_id))
  clones$colour <- unname(palette[clones$clone_id])
  rows <- as.data.frame(object@misc$pmhc,stringsAsFactors=FALSE)
  rows <- rows[!is.na(rows$Sequence),,drop=FALSE]
  counts <- SeuratObject::GetAssayData(object,assay="pMHC",layer="counts")
  smoothed <- SeuratObject::GetAssayData(object,assay="pMHC",layer="scale.data")
  rows <- rows[rows$Barcode %in% rownames(counts),,drop=FALSE]
  stopifnot(!anyDuplicated(rows$Barcode),!anyDuplicated(rows$pmhc),all(rows$Barcode %in% rownames(smoothed)))
  rows$row_index <- seq_len(nrow(rows))
  raw <- as.matrix(counts[rows$Barcode,plotted$cell_id,drop=FALSE])
  smooth <- as.matrix(smoothed[rows$Barcode,plotted$cell_id,drop=FALSE])
  rownames(raw) <- rownames(smooth) <- rows$pmhc
  stopifnot(identical(dim(raw),dim(smooth)),all(is.finite(raw)),all(is.finite(smooth)))
  # Frame each clone-pMHC combination supported by at least one passing member
  # assignment. Count supporting GEMs before display downsampling.
  pairs <- candidates |> dplyr::select(cell_id,clone_id,pMHC_classification,pMHC_pvalues,pMHC_wclone_pvalues) |>
    dplyr::filter(!is.na(pMHC_classification),pMHC_classification!="Negative") |>
    tidyr::separate_rows(pMHC_classification,pMHC_pvalues,pMHC_wclone_pvalues,sep=":") |>
    dplyr::mutate(pMHC_pvalues=as.numeric(pMHC_pvalues),pMHC_wclone_pvalues=as.numeric(pMHC_wclone_pvalues),
                  passes_filter=!is.na(pMHC_pvalues)&!is.na(pMHC_wclone_pvalues)&pMHC_pvalues<.05&pMHC_wclone_pvalues<within_cutoff)
  frames <- pairs |> dplyr::filter(passes_filter,pMHC_classification %in% rows$pmhc) |>
    dplyr::group_by(clone_id,pMHC_classification) |>
    dplyr::summarise(n_supporting_gems=dplyr::n_distinct(cell_id),.groups="drop") |>
    dplyr::left_join(clones,by="clone_id",relationship="many-to-one") |>
    dplyr::filter(n_plotted_gems>0) |>
    dplyr::mutate(row_index=match(pMHC_classification,rows$pmhc),supporting_fraction=n_supporting_gems/n_donor_gems)
  gems <- plotted[,intersect(c("gem_index","cell_id","clone_id","clone_size",donor_column,
    "clone_id_old","clone_id_original","clonal_metrics_stale"),names(plotted)),drop=FALSE]
  candidates_out <- candidates[,intersect(c("cell_id","clone_id","clone_size",donor_column,
    "clone_id_old","clone_id_original","clonal_metrics_stale"),names(candidates)),drop=FALSE]
  candidates_out$displayed <- candidates_out$cell_id %in% plotted$cell_id
  settings <- data.frame(setting=c("dataset","donor","assay","left_layer","right_layer","clone_selection",
    "within_clone_p_cutoff","permutation_p_cutoff","maximum_display_GEMs","display_sampling_seed","colour_seed","raw_breaks","smoothed_breaks","source"),
    value=c(dataset,donor,"pMHC","counts","scale.data","stored clone_size > 5",
      as.character(within_cutoff),"0.05","16000","123","3","0,5,10","-5,0,10","SupplementaryFigure1.R"))
  list(panel=panel,dataset=dataset,donor=donor,raw=raw,smoothed=smooth,rows=rows,gems=gems,
       candidates=candidates_out,clones=clones,pairs=pairs,frames=frames,palette=palette,settings=settings)
}

supp1_draw <- function(x) {
  ann <- function(show_name=TRUE) ComplexHeatmap::HeatmapAnnotation(clone_id=factor(x$gems$clone_id,levels=x$clones$clone_id),
    col=list(clone_id=x$palette),show_legend=FALSE,show_annotation_name=show_name,annotation_name_gp=grid::gpar(fontsize=7))
  common <- list(cluster_rows=FALSE,cluster_columns=FALSE,show_column_names=FALSE,
    row_names_gp=grid::gpar(fontsize=7),use_raster=TRUE,raster_device="png",
    raster_device_param=list(type="cairo"),column_title_gp=grid::gpar(fontsize=9))
  left <- do.call(ComplexHeatmap::Heatmap,c(list(matrix=x$raw,name="Raw_UMI",col=circlize::colorRamp2(c(0,5,10),c("blue","white","red")),
    top_annotation=ann(FALSE),show_row_names=FALSE,column_title=paste0(x$panel,"  ",x$dataset," ",x$donor," - raw"),
    heatmap_legend_param=list(title="Raw UMI",at=c(0,5,10))),common))
  right <- do.call(ComplexHeatmap::Heatmap,c(list(matrix=x$smoothed,name="Smoothed",col=circlize::colorRamp2(c(-5,0,10),c("blue","white","red")),
    top_annotation=ann(TRUE),show_row_names=TRUE,column_title="Smoothed; filtered assignments",
    heatmap_legend_param=list(title="Smoothed",at=c(-5,0,10))),common))
  ComplexHeatmap::draw(left+right,ht_gap=grid::unit(7,"mm"))
  if(nrow(x$frames)) for(i in seq_len(nrow(x$frames))) {
    f <- x$frames[i,]
    ComplexHeatmap::decorate_heatmap_body("Smoothed",{
      grid::grid.rect(x=((f$first_column+f$last_column)/2-.5)/ncol(x$smoothed),y=1-(f$row_index-.5)/nrow(x$smoothed),
        width=(f$last_column-f$first_column+1)/ncol(x$smoothed),height=1/nrow(x$smoothed),gp=grid::gpar(col="green",fill=NA,lwd=1))
    })
  }
  invisible(x)
}

supp1_print_export <- function(x) {
  supp1_draw(x)
  height <- if(nrow(x$raw)>50) 11.5 else 7
  stem <- file.path(supp1_output_dir,paste0("SupplementaryFigure1",x$panel))
  svglite::svglite(paste0(stem,".svg"),width=14,height=height);supp1_draw(x);grDevices::dev.off()
  grDevices::png(paste0(stem,".png"),width=14,height=height,units="in",res=300,type="cairo");supp1_draw(x);grDevices::dev.off()
  message("SupplementaryFigure1",x$panel,": ",x$donor,", ",nrow(x$raw)," pMHCs, ",ncol(x$raw)," displayed GEMs, ",nrow(x$frames)," frames.")
  invisible(x)
}

