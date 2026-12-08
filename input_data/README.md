# Input data

Download data from the reserved Zenodo DOI [10.5281/zenodo.24969090](https://doi.org/10.5281/zenodo.24969090). The record remains a draft until manuscript submission. See [Get the data](../README.md#get-the-data) for file placement.

| Folder | Contents |
| --- | --- |
| `in_house/sample_filtered_feature_bc_matrix/` | Filtered RNA, pMHC and hashing counts, feature names and cell barcodes |
| `in_house/vdj-t/` | Change-O/IgBlast alpha and beta TCR annotation tables |
| `tenx/ds1/`–`tenx/ds4/` | Each donor's filtered feature-barcode matrix and Cell Ranger VDJ contig annotations |
| `reference/` | In-house RNA feature list and IMGT leader-sequence reference |
| `saved_objects/` | Pre-made Seurat objects for figure reproduction |
| `experimental/` | Default location for the two combined CSV downloads: bulk validation and TCR–pMHC staining/structural confidence |

The reconstruction inputs start at processed Cell Ranger/Change-O outputs; FASTQ alignment and VDJ assembly are upstream of these scripts. Donor HLA typings and pMHC barcode annotations are in `../supplementary_tables/`, with `in_house_` and `tenx_` prefixes. The 10x builder also uses the supplied ICON/ITRAP1 comparison tables.

`manifest.csv` identifies the 29 object-preparation inputs and two saved objects by relative path, size and SHA-256 checksum. The separate experimental downloads are described in the root README and are included in the download checksum file on Zenodo.

The in-house alpha-chain table includes a malformed row. The TCR reader records parsing problems and applies the filtering rule documented in the preparation code.
