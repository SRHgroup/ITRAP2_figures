# DATA ACCESS: see README.md, Get the data (saved objects and original datasets).
# Zenodo data deposit (reserved DOI): https://doi.org/10.5281/zenodo.24969090
# The record remains a draft; the DOI will become active on publication, planned at manuscript submission.
# Frozen manuscript objects: input_data/saved_objects/; builders use input_data/in_house and input_data/tenx.

# Supplementary Figure 1: raw and smoothed pMHC signals in four donors.
# Run from this repository directory: source("SupplementaryFigure1.R").
# ITRAP2_PROJECT_ROOT can specify the repository directory when running elsewhere.
# Panels a-d show 10x ds1, 10x ds2, BC360 and BC311, respectively.
# Heatmaps use saved pMHC signals, clone membership and per-GEM assignments.

## Setup ##
project_root <- Sys.getenv("ITRAP2_PROJECT_ROOT", unset = ".")
source(file.path(project_root, "SupplementaryFigure1_helper.R"), local = TRUE)
supp1_packages <- c("Seurat", "SeuratObject", "ITRAP2", "dplyr", "tidyr",
                    "ComplexHeatmap", "circlize", "readr", "svglite")
supp1_missing <- supp1_packages[!vapply(supp1_packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(supp1_missing)) stop("Missing packages: ", paste(supp1_missing, collapse=", "))
suppressPackageStartupMessages({library(Seurat);library(dplyr);library(tidyr)})
supp1_input_files <- c(ones=file.path(project_root,"input_data/saved_objects/ones.Rds"),
                      tenx=file.path(project_root,"input_data/saved_objects/10x_Dataset_NOGEX_.Rds"))
stopifnot(all(file.exists(supp1_input_files)))
supp1_input_md5 <- tools::md5sum(supp1_input_files)
ones <- readRDS(supp1_input_files[["ones"]])
tenx <- readRDS(supp1_input_files[["tenx"]])
supp1_output_dir <- file.path(project_root,"figures/supplementary_reproduced/SupplementaryFigure1")
dir.create(supp1_output_dir, recursive=TRUE, showWarnings=FALSE)
supp1_opened_device <- !interactive() && grDevices::dev.cur()==1L
if(supp1_opened_device) grDevices::pdf(file.path(supp1_output_dir,"SupplementaryFigure1_all_panels.pdf"), width=14,height=11.5,onefile=TRUE)
source(file.path(project_root,"export_supplementary_source_data.R"),local=TRUE)

## a: 10x donor 1: raw and smoothed signals ##
supplementary_figure1_a <- supp1_build(tenx,"tenx","ds1","a",.001)
supp1_print_export(supplementary_figure1_a)

## b: 10x donor 2: raw and smoothed signals ##
supplementary_figure1_b <- supp1_build(tenx,"tenx","ds2","b",.001)
supp1_print_export(supplementary_figure1_b)

## c: In-house donor BC360: raw and smoothed signals ##
supplementary_figure1_c <- supp1_build(ones,"in_house","BC360","c",.2)
supp1_print_export(supplementary_figure1_c)

## d: In-house donor BC311: raw and smoothed signals ##
supplementary_figure1_d <- supp1_build(ones,"in_house","BC311","d",.2)
supp1_print_export(supplementary_figure1_d)

## Export plotting data ##
supplementary_figure1_panels <- list(a=supplementary_figure1_a,b=supplementary_figure1_b,c=supplementary_figure1_c,d=supplementary_figure1_d)
supp1_tables <- supp1_descriptions <- supp1_panels <- list()
for(panel in names(supplementary_figure1_panels)) {
  x <- supplementary_figure1_panels[[panel]]
  tt <- list(values=data.frame(row_index=rep(seq_len(nrow(x$raw)),times=ncol(x$raw)),gem_index=rep(seq_len(ncol(x$raw)),each=nrow(x$raw)),raw_umi=as.numeric(x$raw),smoothed_value=as.numeric(x$smoothed)),
    rows=x$rows,gems=x$gems,clones=x$clones,saved_assignments=as.data.frame(x$pairs),assignment_frames=as.data.frame(x$frames),eligible_gems=x$candidates,settings=x$settings)
  descriptions <- c("All matrix entries, including zeros; row_index and gem_index join the row and GEM order tables.",
    "Displayed pMHC rows in saved annotation order, with assay barcode and biological annotations.",
    "Displayed GEM order, clone membership and saved metadata flags.",
    "Clone order, stored size, full donor membership, sampled display membership, inclusive column bounds and colours.",
    "Saved per-GEM assignments and p-values for all eligible clone members, with explicit pass/fail status.",
    "Green frames: clone bounds and counts/fractions of members with passing saved assignments.",
    "All eligible donor GEMs before the 16,000-GEM display cap, with displayed flags.",
    "Donor, layers, filters, ordering and fixed display-sampling settings.")
  for(j in seq_along(tt)) {
    name <- paste0("SupplementaryFigure1",panel,"_",names(tt)[j])
    supp1_tables[[name]] <- tt[[j]];supp1_descriptions[[name]]<-descriptions[j];supp1_panels[[name]]<-panel
  }
}
supp1_tables$SupplementaryFigure1_inputs <- data.frame(input=names(supp1_input_files),path=unname(supp1_input_files),md5=unname(supp1_input_md5))
supp1_tables$SupplementaryFigure1_packages <- data.frame(package=supp1_packages,version=vapply(supp1_packages,function(p)as.character(utils::packageVersion(p)),character(1)))
supp1_descriptions$SupplementaryFigure1_inputs <- "Input RDS paths and checksums from this run."
supp1_descriptions$SupplementaryFigure1_packages <- "Package versions used in this run."
supp1_panels$SupplementaryFigure1_inputs <- supp1_panels$SupplementaryFigure1_packages <- "a,b,c,d"
supp1_csv_index <- write_supplementary_source_tables(1L,supp1_tables,unlist(supp1_descriptions),unlist(supp1_panels),project_root,
  notes=c("Panel a=ds1, b=ds2, c=BC360 and d=BC311.",
    "Selection: stored clone_size>5; descending size with ties in saved metadata order. All annotated pMHCs with nonmissing sequence are displayed.",
    "Displays with more than 16,000 eligible GEMs are sampled without replacement with seed 123, then ordered by clone. Eligible and displayed GEMs are both exported.",
    "Frames show a passing saved assignment among clone members. Supporting GEM counts and fractions are exported.",
    "Smoothed frames require permutation p<0.05 plus within-clone p<0.001 for 10x or p<0.2 for in-house.",
    "Raw colour breaks are 0,5,10; smoothed breaks are -5,0,10. Values outside those display limits remain untruncated in the CSVs."))
stopifnot(identical(unname(tools::md5sum(supp1_input_files)),unname(supp1_input_md5)))
writeLines(capture.output(sessionInfo()),file.path(supp1_output_dir,"sessionInfo.txt"))
write.csv(data.frame(panel=names(supplementary_figure1_panels),donor=vapply(supplementary_figure1_panels,`[[`,character(1),"donor"),
  rows=vapply(supplementary_figure1_panels,function(x)nrow(x$raw),integer(1)),gems=vapply(supplementary_figure1_panels,function(x)ncol(x$raw),integer(1)),
  frames=vapply(supplementary_figure1_panels,function(x)nrow(x$frames),integer(1))),file.path(supp1_output_dir,"panel_summary.csv"),row.names=FALSE)
if(supp1_opened_device) grDevices::dev.off()
message("Supplementary Figure 1 complete; input RDS checksums unchanged.")
