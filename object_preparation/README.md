# Preparing the analysis objects

The input data are deposited under the reserved Zenodo DOI [10.5281/zenodo.24969090](https://doi.org/10.5281/zenodo.24969090), with public release planned at manuscript submission. See [Get the data](../README.md#get-the-data).

From the repository directory, run:

```r
source("Prepare_ones.R")
source("Prepare_tenx.R")
```

Both scripts locate their own repository and read the count/TCR files in `input_data/` and the annotation tables in `supplementary_tables/`. Their output objects are `outputs/objects/in_house/ones_reconstructed.Rds` and `outputs/objects/tenx/tenx_reconstructed.Rds`. They also save input fingerprints, settings and session information. Figure scripts continue to use the pre-made objects in `input_data/saved_objects/`.

The in-house script reads the filtered count matrix, demultiplexes hashing tags, applies cell QC, constructs alpha/beta clonotypes, adds donor and pMHC annotations and leader sequences, and calculates signal transformations and assignments.

The 10x script reads all four donors, applies cell QC, constructs TCR metadata using full cell barcodes and donor-specific clone IDs, adds annotations, and calculates transformations and assignments. Supplied metadata fields retain the identities used for method comparisons. The code defines which fields each calculation uses.

The builders check ITRAP2 revision `08843af42e32fd341c00698099d7b44c4c9f2f66`. The recorded environment uses R 4.3.1, Seurat 4.4.0 and SeuratObject 5.0.1; package requirements are listed in the scripts and helpers.

Entropy depends on clone downsampling, and fresh permutation draws can give values different from those in the pre-made objects. Seeds and settings are recorded. The reconstructed in-house SCT assay is approximate; dimensional reductions and manual cell labels are outside this reconstruction. Two cached pMHC count summaries in the pre-made in-house object differ slightly from recomputation; the builder calculates them from the supplied raw counts.

The default is 1,000 permutations. `ITRAP2_N_PERMUTATIONS` changes that number, and `ITRAP2_REBUILD_SCT=false` skips the in-house SCT step. These settings are saved with the output.
