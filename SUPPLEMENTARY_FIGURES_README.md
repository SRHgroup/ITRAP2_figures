# Supplementary Figures 1–5

Run each script from this repository directory in RStudio:

```r
source("SupplementaryFigure1.R")
```

Replace the figure number as needed. Each script loads its inputs and prints every panel. To run from another working directory, set `ITRAP2_PROJECT_ROOT` to the downloaded repository directory. The scripts also work with `Rscript SupplementaryFigure1.R`.

| Script | Panels |
| --- | --- |
| `SupplementaryFigure1.R` | a–d: raw and smoothed heatmaps for 10x ds1/ds2 and in-house BC360/BC311 |
| `SupplementaryFigure2.R` | a–d: scaling parameters, entropy, example-cell trajectories and iteration heatmaps |
| `SupplementaryFigure3.R` | a–e: example distributions, assignment metrics, entropy/p-values, permutation simulations and clone-size relationships |
| `SupplementaryFigure4.R` | a–e: method overlaps, donor heatmaps and entropy–agreement plots |
| `SupplementaryFigure5.R` | a–c: assignment yield/similarity, overlap and three peptide-specific heatmap comparisons |

## Inputs

The saved analysis objects are `input_data/saved_objects/ones.Rds` and `input_data/saved_objects/10x_Dataset_NOGEX_.Rds`. [Get the data](README.md#get-the-data) provides the reserved Zenodo DOI and original dataset links. Each `SupplementaryFigureN.R` loads its matching `SupplementaryFigureN_helper.R` automatically. Keep these pairs and the shared helpers, `export_supplementary_source_data.R` and `supplementary_figure45_helpers.R`, in the repository directory. Only the entry scripts need to be sourced.

Supplementary Figure 3b reads the included `supplementary_tables/Figure4cde_bulk_reference.csv` donor–pMHC reference table. Its classification metrics compare donor responses, rather than individual knock-in labels.

Supplementary Figures 4 and 5 read the included ICON, ITRAP1, ITRAP2 comparison and TCR-similarity tables. `supplementary_tables/tenx_comparison_input_manifest.csv` records paths, checksums and delimiters. The ITRAP2 comparison `.tsv` and TCR-similarity `.csv` inputs are space-delimited; the scripts specify this when reading them. These scripts plot supplied comparison results; upstream external-method and TCR-similarity analyses are separate calculations.

## Panel calculations

- **S1:** clones with more than five GEMs are ordered by stored size. Up to 16,000 GEMs are displayed per donor, sampled with seed 123. Green frames identify a passing saved assignment among clone members; supporting GEM counts and fractions are exported.
- **S2:** panel a calculates scaling parameters across the in-house dataset; c/d use BC390. Panel b uses clone downsampling. The installed entropy helper returns entropy from the final sampled clone, rather than a mean across clones. Sampling order and the contributing clone are exported. Seurat subsetting resets the random seed before sampling, so the three layers use the same clone sequence within each dataset.
- **S3:** panel a fits GEV distributions to four selected clone profiles. Panel b uses the first GEM per clone for sparse raw counts and clone means for transformed layers, followed by Rosner/Extreme assignment and permutation filtering. Panel d illustrates random clone-sized groups and shows saved assignment p-values.
- **S4:** overall Venns use the supplied ITRAP2 comparison table with HLA matching and permutation p≤0.05. Peptide Venns and entropy-overlap plots use saved assignments with within-clone p<0.01 and permutation p<0.05. Comparison joins use the saved sequence-key fields; heatmaps use clone membership from the saved object.
- **S5:** panel a combines assignment counts and supplied TCR similarity values. Filtered panel c uses within-clone p<0.001 and permutation p<0.05. TCR similarity delta is distinct from the pMHC signal-separation metric. Method overlap measures agreement between assignments, not experimental accuracy.

## Outputs

Panels print to the current graphics device. PNG/SVG files and batch PDFs are also written under `figures/supplementary_reproduced/SupplementaryFigureN/`; Figures 4/5 additionally save component PDFs. Running a script again replaces its generated files.

Plotting data are written to `supplementary_tables/`. Start with `SupplementaryFigureN_source_data_index.csv` for panel names, file descriptions, dimensions and checksums. The accompanying `_source_data_columns.csv` describes column types, and `_source_data_notes.csv` records settings and interpretation. `__MISSING__` denotes missing values. Heatmap tables include values, row/GEM order, annotations and assignment-frame coordinates. Source data are exported without display rounding.
