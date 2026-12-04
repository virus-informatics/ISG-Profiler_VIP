Filtering of geNomad outputs

This directory contains the filtering script and viral taxonomy lists used for filtering geNomad outputs.

Files

genomad_filtering_261007.R
R script for filtering virus-like contigs based on geNomad scores and viral taxonomy.

taxon_all_250408.list
Original taxonomy list used in the analyses reported in this study. This file contains a known error in which the host and nucleotide columns are swapped in some rows, resulting in the unintended exclusion of certain viral taxa. This file is provided for reproducibility.

taxon_all_250408_corrected.list
Corrected version of the original taxonomy list, in which the column order (taxonomy, host, nucleotide) is consistent across all rows. This version is recommended for future analyses.
