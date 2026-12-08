# Functions for Supplementary Figure 2.
# Loaded by SupplementaryFigure2.R into the same environment as the panel code.

add_table <- function(suffix,panel,description,x) {
  nm <- paste0('SupplementaryFigure2',suffix)
  tables[[nm]] <<- as.data.frame(x,stringsAsFactors=FALSE)
  descriptions[[nm]] <<- description; panel_ids[[nm]] <<- panel
}

save_panel <- function(plot,panel,width,height) {
  print(plot)
  for(ext in c('png','svg')) ggplot2::ggsave(file.path(output_dir,
    paste0('SupplementaryFigure2',panel,'.',ext)),plot=plot,width=width,height=height,
    units='in',dpi=300,bg='white')
}

long_matrix <- function(m) data.frame(row_order=rep(seq_len(nrow(m)),ncol(m)),
  column_order=rep(seq_len(ncol(m)),each=nrow(m)),row_id=rep(rownames(m),ncol(m)),
  column_id=rep(colnames(m),each=nrow(m)),value=as.vector(as.matrix(m)))

noise_match <- function(object) {
  x <- object@misc$noise_score
  ids <- rownames(x)
  k <- match(object@misc$pmhc$Barcode,ids)
  if(anyNA(k)) k <- match(object@misc$pmhc$pmhc,ids)
  stopifnot(!anyNA(k)); setNames(x$entropy[k],object@misc$pmhc$pmhc)
}

a_draw <- function() {
  ha <- rowAnnotation(entropy=anno_barplot(entropy,width=grid::unit(1,'cm'),
    gp=grid::gpar(fill='blue'),axis_param=list(direction='reverse')))
  hm1 <- Heatmap(a_means,name='Mean',col=colour_means,cluster_rows=FALSE,
    cluster_columns=FALSE,row_names_gp=grid::gpar(fontsize=6),
    column_names_gp=grid::gpar(fontsize=9))
  hm2 <- Heatmap(a_sds,name='SD',col=colour_sds,cluster_rows=FALSE,
    cluster_columns=FALSE,row_names_gp=grid::gpar(fontsize=6),
    column_names_gp=grid::gpar(fontsize=9))
  draw(ha+hm1+hm2,merge_legend=FALSE,
       padding=grid::unit(c(16,12,4,12),'mm'))
}

last_nonzero <- function(x) {
  y <- x[is.finite(x)&x!=0]
  if(length(y)) tail(y,1) else 0
}

