Enriched barcode transition plot

This script generates a one-panel transition plot showing barcode clusters classified as enriched in at least one biological replicate.

Input files
1. Barcode dynamics Excel table with columns:
   Cluster
   Input_Freq
   Sup1-Replicate1_Freq to Sup1-Replicate4_Freq
   Sup1-Replicate1_log2FC to Sup1-Replicate4_log2FC

2. Single-cell metadata CSV with columns:
   sample
   Num_Clusters
   Cluster_1, Cluster_2, etc.

Usage
python3 plot_enriched_barcode_transition_onepanel.py \
  --barcode_xlsx barcode_dynamics.xlsx \
  --metadata_csv metadata.csv \
  --outdir output_folder

Default enrichment cutoff
log2FC > 0.5, with barcode present in Input and Sup1 for the replicate.

Output
The script saves PNG and PDF files showing the transition from Input to mean Sup1 frequency for the union of enriched barcode clusters across four biological replicates.
