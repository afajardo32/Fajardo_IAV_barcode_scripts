Sina plot of viral transcript levels by barcode number

Input:
An Excel file containing at least these columns:
- Num_Clusters
- Total_Transcripts_Deduped_logNorm

Run:
Rscript generate_sinaplot_viral_transcripts_by_barcodes.R source_data.xlsx

Optional output directory:
Rscript generate_sinaplot_viral_transcripts_by_barcodes.R source_data.xlsx output_directory

Output:
- PNG figure
- PDF figure

The script groups cells by Num_Clusters as 0, 1, 2, 3, 4, or 5+ barcodes, plots Total_Transcripts_Deduped_logNorm as a sina plot, overlays mean ± SD, and performs Wilcoxon tests between adjacent groups.
