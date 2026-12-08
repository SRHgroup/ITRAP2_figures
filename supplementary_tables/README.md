# Supplementary tables

This folder contains experimental annotations, comparison inputs and numerical source data for main Figures 1–6 and Supplementary Figures 1–5. Figure 6 remains in development. Source-data files are identified by figure and panel; they are not automatically numbered Supplementary Tables.

## Experimental annotations

| File | Rows | Contents |
| --- | ---: | --- |
| `in_house_pmhc_annotation.csv` | 100 | pMHC annotations, including `Virus` |
| `in_house_HLA_genotypes.csv` | 11 | Donor HLA genotypes |
| `tenx_pmhc_annotation.csv` | 50 | pMHC annotations, including `peptide_virus` and `epitope_type` |
| `tenx_HLA_genotypes.csv` | 4 | Donor HLA genotypes |

These tables correspond to the pMHC and HLA tables in the saved objects and are read by both object-preparation scripts. Annotation columns are character strings: preserve HLA leading zeros and literal `NA` labels. Genuine missing annotation values are empty CSV fields. Dataset-specific column schemas are retained.

In `tenx_pmhc_annotation.csv`, `Barcode` matches the pMHC assay rownames and `pmhc` supplies the labels used in `pMHC_classification`. This same table is stored in `tenx@misc$pmhc` and included in `tenx_inputs.zip` from [Zenodo](https://doi.org/10.5281/zenodo.24969090).

## Finding panel data

Start with `FigureN_source_data_index.csv` or `SupplementaryFigureN_source_data_index.csv`. Each gives panel, filename, description, dimensions and checksum. The accompanying `_source_data_columns.csv` records column types and missing-value counts; `_source_data_notes.csv` describes calculation and display settings.

Figure source tables use `__MISSING__` for genuine missing values. Literal `NA` identifiers and empty text remain distinguishable. Numeric values retain their calculation precision. Heatmap tables include row and cell order, clone annotations and assignment-frame coordinates. Re-running a script replaces that figure's generated source tables; experimental annotations remain inputs.

| Script | Numerical panels |
| --- | --- |
| `Figure1.R` | b raw heatmap; c pMHC entropy; d representative-GEM entropy by clone size; e clone distribution; f raw-assignment heatmap |
| `Figure2.R` | a processing heatmaps; b cell trajectories; c clone distributions and concordance |
| `Figure3.R` | a/c assignment heatmaps; d clone values, concordance and permutation statistics |
| `Figure4.R` | a bulk correlation; b bulk frequencies; c processing metrics; d filtered-assignment overlap; e threshold profiles |
| `Figure5.R` | b validation heatmap; c metric thresholds; d delta/structural-confidence plots |
| `Figure6.R` | a/b sequential antigen removal; c detection probabilities and minimum sizes; d experimental-label comparison |

Figure 1a, Figure 3b and Figure 5a are schematics. Supplementary coverage is described in [Supplementary Figures 1–5](../SUPPLEMENTARY_FIGURES_README.md).

## Figure 5 validation data

`Figure5_validation_summary.csv` contains 92 tested TCR–pMHC pairs from 62 TCRs, including sequences, staining status, ITRAP2 metrics, supplied structural scores, donor and HLA information. Structural scores are stored as decimal text to preserve their supplied precision. The main plotted cohort contains 90 pairs: 22 positive, 63 negative and 5 unresolved. Two additional negative-staining pairs lack eligible stored assignment metrics and remain in the full summary. `Figure5_pair_cohort.csv` records cohort membership; `Figure5_staining_records.csv` contains the 97 staining records before repeat observations are combined.

Only definitive positive/negative labels enter precision, sensitivity and F2 calculations. Cutoffs are descriptive estimates fitted within this tested cohort. Panel c displays five of six calculated metric profiles. Its p-value display uses `-log10(p + 0.000001)`; threshold calculations use unmodified p-values.

## Figure 6 panel-size analysis

Panels a/b use sequential antigen removal with one sampled removal order per clone. Panels c/d sample target-containing subsets of the measured pMHC panel while holding the observed signals fixed. Their uncertainty describes sampled panel compositions, not independent biological replicates. The Rosner calling rule, panel sizes, seeds and repetition counts are stored in the analysis-settings table. Figure 6 remains in development, so use the settings recorded with each generated result.

The minimum-size summary is the smallest tested size retaining at least 90% estimated detection at every larger tested size. Numerical coverage and zero-background-standard-deviation calls are reported separately. The sampled backgrounds are not HLA-balanced or established negative controls; these experiments do not isolate the effect of adding such controls.

## Additional comparison inputs

Supplementary Figure 3 reads `Figure4cde_bulk_reference.csv`. Supplementary Figures 4 and 5 read `tenx_ICON_comparison_input.csv`, `tenx_ITRAP1_comparison_input.csv`, `tenx_ITRAP2_historical_comparison_input.tsv` and `tenx_TCR_similarity_input.csv`. Their manifest records checksums and delimiters. The last two files are space-delimited despite their extensions. The scripts reproduce plots from these supplied method-comparison and similarity results.
