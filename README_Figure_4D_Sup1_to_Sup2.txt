Figure 2D - Sup1 to Sup2 barcode transition plot

Input:
An Excel source-data table with barcode/cluster-level frequencies, Sup2-vs-Sup1 log2 enrichment values, and Sup2-vs-Sup1 class calls.

Required columns:
Sup1-Replicate1_Freq to Sup1-Replicate4_Freq
Sup2-Replicate1_Freq to Sup2-Replicate4_Freq
Sup2-Replicate1_log2FC_Sup2vsSup1 to Sup2-Replicate4_log2FC_Sup2vsSup1
Sup2-Replicate1_Class_Sup2vsSup1 to Sup2-Replicate4_Class_Sup2vsSup1

Processing:
Only barcodes with Sup1 frequency > 0, Sup2 frequency > 0, and non-Undetermined Sup2-vs-Sup1 class in all four biological replicates are plotted. Frequencies are normalized to cumulative percentage. Colors represent Sup2-vs-Sup1 log2 enrichment using a fixed scale from -4 to +4.

Run:
python generate_Figure_2D_Sup1_to_Sup2.py --input source_data.xlsx --output-dir figures

Output:
Figure_2D_Sup1_to_Sup2_barcode_transition.png
Figure_2D_Sup1_to_Sup2_barcode_transition.pdf
