Figure EV5D scripts

Files:
export_EV5D_source_data.py
plot_EV5D_from_source_data.py

Input for export_EV5D_source_data.py:
Dataset EV3 Excel workbook containing the sheet Barcodes_in_Cells.

Output of export_EV5D_source_data.py:
EV5D source-data Excel workbook with raw barcode-cluster counts and complete-dataset classifications, classification-stability summary values, and per-iteration subsampling values.

Run:
python3 export_EV5D_source_data.py input_dataset_EV3.xlsx EV5D_source_data.xlsx 200 123
python3 plot_EV5D_from_source_data.py EV5D_source_data.xlsx Figure_EV5D

The panel reconstructs enrichment-classification stability after count-depth subsampling. Input and output barcode-cluster counts are subsampled, log2 fold changes and Enriched, Depleted, Neutral, and Lost classifications are recalculated, and subsampled classifications are compared with classifications from the complete dataset. Lines show the median across 200 iterations.
