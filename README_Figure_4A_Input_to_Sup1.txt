Figure 2A - Input to Sup1 barcode transition plot

Input:
An Excel source-data table with barcode/cluster-level frequencies and log2 enrichment values.

Required columns:
Input_Freq
Sup1-Replicate1_Freq to Sup1-Replicate4_Freq
Sup1-Replicate1_log2FC to Sup1-Replicate4_log2FC

Processing:
Barcodes are ordered by Input_Freq. Only barcodes with Input_Freq > 0 and Sup1 frequency > 0 in all four biological replicates are plotted. Frequencies are normalized to cumulative percentage. Colors represent Sup1 log2 enrichment using a fixed scale from -4 to +4.

Run:
python generate_Figure_2A_Input_to_Sup1.py --input source_data.xlsx --output-dir figures

Output:
Figure_2A_Input_to_Sup1_barcode_transition.png
Figure_2A_Input_to_Sup1_barcode_transition.pdf
