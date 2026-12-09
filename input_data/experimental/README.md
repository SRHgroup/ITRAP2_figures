# Experimental figure inputs

Download these files from [Zenodo](https://doi.org/10.5281/zenodo.24969090) when the record is published:

- `ITRAP2_bulk_validation.csv`
- `ITRAP2_TCR-PMHC_validation.csv`

Place them here, or edit the input paths near the top of Figures 4–6 to point to your download directory. Keep their contents and formats unchanged.

The bulk CSV has one row per donor–pMHC combination (64 pMHCs × eight donors). Columns `barcode`, `Virus_short`, `HLA`, `Sequence` and `BC` identify each measurement. `bulk_frequency` retains the source frequency units; `bulk_estimated_cells` retains the estimated cell count. `NA` denotes a missing frequency and is distinct from a recorded zero. No values are recalculated or rounded.

The TCR–pMHC CSV combines 97 current staining records (92 pairs) with all 1,124 supplied structural-score records. Repeated stains remain separate, with matching `af_confidence` and `ipsae_d0dom` values on each row. The 1,032 structural-only records have no staining status; these are untested rows, not negative results. `staining_record_order` and `structural_record_order` identify each original source record and preserve its ordering; `NA` means that source record is absent. Both scripts select rows with a staining record before using labels. Figure 6 does not use structural confidence as a filter. Read the CSV as text, as the scripts do, to retain decimal precision and cytometry values containing decimal commas.

Restaining measurements supplied on 9 December 2026 supersede one earlier record for each of 17 pairs. The updated table adds `New_TCR_ID`, `CD3_freq_parent`, `CD3_count`, `Status_note` and `staining_update`. `Freq_event` is the APC+PE+ percentage; `CD3_freq_parent` and `CD3_count` are separate CD3 measurements. The earlier `Count` field denotes tetramer-positive events and is missing where no replacement count was supplied. Two low-CD3 results are labelled `Unresolved`; only yes/no labels enter binary performance metrics. One pair with two previous negative records retains its second negative replicate.
