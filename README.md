# ITRAP2 figure reproduction

R scripts and plotting data for the ITRAP2 manuscript. The analysis uses the [ITRAP2 package](https://github.com/SRHgroup/ITRAP2). Each figure script reads the supplied data, calculates and prints its panels, and writes the plotting tables to `supplementary_tables/`.

Clone this repository or download and extract its ZIP from GitHub. Run the scripts from that directory in RStudio. Figure 6 is provisional; its current limitation is described below.

## Get the data

The saved analysis objects, reconstruction inputs and experimental tables are deposited at [Zenodo, 10.5281/zenodo.24969090](https://doi.org/10.5281/zenodo.24969090). **The record is currently an unpublished draft. The DOI and downloads will become publicly available when the record is published at manuscript submission.**

These downloads are stored separately from the GitHub repository. Create the destination folders if needed, then place the files as follows:

| Download | Destination in this repository | Used by |
| --- | --- | --- |
| `ones.Rds` | `input_data/saved_objects/ones.Rds` | In-house figure analyses |
| `10x_Dataset_NOGEX_.Rds` | `input_data/saved_objects/10x_Dataset_NOGEX_.Rds` | Public 10x figure analyses |
| `ITRAP2_bulk_validation.csv` | `input_data/experimental/ITRAP2_bulk_validation.csv` | Figure 4 |
| `ITRAP2_TCR-PMHC_validation.csv` | `input_data/experimental/ITRAP2_TCR-PMHC_validation.csv` | Figures 5 and 6 |
| `in_house_inputs.zip`, `tenx_inputs.zip` | Extract at the repository root, preserving the `input_data/` paths inside each ZIP | Optional object reconstruction |
| `README.txt`, `checksums.sha256` | Keep with the downloads | File descriptions, sources and integrity checks |

For figure reproduction, use the saved RDS objects and the experimental CSVs needed by the selected figure. The ZIP files are only needed to reconstruct the objects from processed inputs. HLA genotypes, pMHC annotations, comparison inputs and numerical source tables are already included in `supplementary_tables/`.

Figures 4–6 have editable file paths near the top if you store the experimental CSVs elsewhere. The combined validation CSV contains staining and structural-confidence records; rows without a staining result are untested, not negative.

The saved objects contain the analysis state used for plotting. The input archives start from processed Cell Ranger and Change-O/IgBlast outputs. Original study data are available from [ArrayExpress E-MTAB-13758](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13758) for the in-house dataset and 10x Genomics for [donor 1](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-1-1-standard-3-0-2), [donor 2](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-2-1-standard-3-0-2), [donor 3](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-3-1-standard-3-0-2) and [donor 4](https://www.10xgenomics.com/datasets/cd-8-plus-t-cells-of-healthy-donor-4-1-standard-3-0-2).

## Run a figure

The scripts were tested with R 4.3.1. Required R packages are listed in each script, and package-version tables are included in `supplementary_tables/`.

Set the R working directory to the downloaded repository, then source the required script:

```r
source("Figure1.R")
source("SupplementaryFigure1.R")
```

Replace the figure number as needed. Each entry script has a matching helper, such as `Figure1.R` and `Figure1_helper.R`. Source only the entry script; it loads its helper automatically. Keep both files in the repository directory.

Panels print to the current graphics device. For a non-interactive run, open a device before sourcing a main-figure script:

```r
pdf("Figure1_panels.pdf", width = 14, height = 12)
source("Figure1.R")
dev.off()
```

Supplementary scripts also save PNG/SVG/PDF outputs under `figures/supplementary_reproduced/`. Rerunning a figure replaces that figure's generated source tables in `supplementary_tables/`.

| Script | Content |
| --- | --- |
| `Figure1.R` | Raw pMHC signals, entropy and assignments |
| `Figure2.R` | Scaling and smoothing |
| `Figure3.R` | Assignment heatmaps and permutation-test examples |
| `Figure4.R` | Bulk-screen comparisons, assignment overlap and threshold profiles |
| `Figure5.R` | Knock-in/tetramer validation and metric thresholds |
| `Figure6.R` | In-house panel-size analysis; provisional |
| `SupplementaryFigure1.R`–`SupplementaryFigure5.R` | [Supplementary panel descriptions](SUPPLEMENTARY_FIGURES_README.md) |

Figure 6 is retained unchanged while its analysis is being finalized. The current C/D calculation uses Rosner α = 0.01, whereas its plotting check expects α = 0.001, so a full run stops before printing C/D and exporting the final tables.

Figure 1a, Figure 3b and Figure 5a are BioRender schematics. Their scripts identify those panels and print the computational panels. Figure assembly in Inkscape is separate from the calculations.

The previous four-set Figure 4d is optional. A normal `Figure4.R` run prints the manuscript panels, including the two-set overlap. To draw the old version after that run:

```r
figure4_d_old <- plot_figure4_d_old()
print(figure4_d_old)
```

## Reconstruct the objects

After extracting the two input ZIPs into the repository directory:

```r
source("Prepare_ones.R")
source("Prepare_tenx.R")
```

These scripts read `input_data/` and the HLA/pMHC annotations in `supplementary_tables/`. They save separate objects under `outputs/objects/`. See the [preparation steps](object_preparation/README.md) and [input inventory](input_data/README.md) for reconstruction details, including sampling-dependent quantities.

## Plotting data

Each figure has a `*_source_data_index.csv` listing its panel tables. The accompanying column schema and notes describe identifiers, units, settings and missing values. Heatmap tables include row and cell order. [Supplementary-table documentation](supplementary_tables/README.md) explains the formats and additional comparison inputs.

Figure 1 reads only the two saved Seurat objects. Panel d includes every nonmissing TCR clone ID in `tenx`, selects its first GEM in the object's column order and checks its size against the cell metadata. Entropy is calculated from that representative cell's raw pMHC counts; it is not an average across the clone. All clones are retained before grouping by size, with no random clone subsampling.

The 50-row [10x pMHC annotation](supplementary_tables/tenx_pmhc_annotation.csv) is also stored in `tenx@misc$pmhc` and included in `tenx_inputs.zip` from [Zenodo](https://doi.org/10.5281/zenodo.24969090). `Barcode` matches the pMHC assay rownames; `pmhc` gives the labels used in `pMHC_classification`. `Prepare_tenx.R` attaches this table when rebuilding the object.

Keep the helper scripts, `input_data/`, `object_preparation/` and `supplementary_tables/` with the figure scripts.
