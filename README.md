# ITRAP2 figure reproduction

R scripts and plotting data for the ITRAP2 manuscript. The analysis uses the [ITRAP2 package](https://github.com/SRHgroup/ITRAP2). 

## Get the data

The pre-made analysis objects, reconstruction inputs and experimental tables are deposited at [Zenodo, 10.5281/zenodo.24969090](https://doi.org/10.5281/zenodo.24969090). 

| Download | Destination in this repository | Description |
| --- | --- | --- |
| `ones.Rds` | `input_data/saved_objects/ones.Rds` | pre-made Seurat object for in-house dataset |
| `10x_Dataset_NOGEX_.Rds` | `input_data/saved_objects/10x_Dataset_NOGEX_.Rds` | pre-made Seurat object for 10x dataset, GEX assay removed to save the memory |
| `ITRAP2_bulk_validation.csv` | `input_data/experimental/ITRAP2_bulk_validation.csv` | bulk pMHC responses validation for Figure 4 |
| `ITRAP2_TCR-PMHC_validation.csv` | `input_data/experimental/ITRAP2_TCR-PMHC_validation.csv` | per TCR pMHC responces validation for Figures 5 |
| `in_house_inputs.zip`, `tenx_inputs.zip` | Extract at the repository root, preserving the `input_data/` paths inside each ZIP | Optional object reconstruction |
| `README.txt`, `checksums.sha256` | Keep with the downloads | File descriptions, sources and integrity checks |
