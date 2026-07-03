README

Description

This script calculates expression thresholds for influenza A virus transcripts in single-cell RNA-seq data.

The input is a Seurat object containing raw RNA UMI counts. The script extracts counts for the ten PR8 viral genes: PB2, PB1, PA, HA, NP, NA, M1, M2, NS1, and NS2.

For each viral gene, transcript counts are transformed as:

log10(UMIs + 1)

A two-component Gaussian mixture model (GMM) is fitted independently to each gene. The expression threshold is defined as the local minimum between the two fitted Gaussian components, representing the transition between background signal and higher viral transcript abundance.

The same procedure is applied to the total number of viral transcripts per cell, total_IAV_UMIs, calculated as the sum of UMIs across all ten viral genes.

Output

The script generates a CSV file containing, for each viral feature:

- Feature name
- Threshold in log10-transformed space
- Threshold converted back to raw UMI counts

The output file is written as:

GMM_cutoffs_viral_genes_and_total_IAV_UMIs.csv
