Figure EV5C scripts

Input for export_EV5C_source_data.py:
Dataset EV3 Excel workbook containing the sheet Barcodes_in_Cells.

Output of export_EV5C_source_data.py:
EV5C source-data Excel workbook with raw barcode-cluster counts, top-50 stability summary values, and per-iteration subsampling values.

Run:
python3 export_EV5C_source_data.py input_dataset_EV3.xlsx EV5C_source_data.xlsx 200 123
python3 plot_EV5C_from_source_data.py EV5C_source_data.xlsx Figure_EV5C

The panel reconstructs the stability of dominant barcode identities after count-depth subsampling. For each sample, the top 50 barcode clusters recovered after subsampling are compared with the top 50 barcode clusters in the complete dataset. Lines show the median across 200 iterations.
