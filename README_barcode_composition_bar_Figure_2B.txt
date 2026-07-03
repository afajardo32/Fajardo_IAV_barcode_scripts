Barcode composition bar plot

This script generates horizontal stacked composition bar plots from Excel files containing precomputed barcode counts.

Input:
- One or more Excel files matching *_barcode_counts.xlsx
- Each file must contain a column named Count

Processing:
- Reads each Excel file
- Sorts barcode entries by Count in descending order
- Calculates the percentage abundance of each barcode
- Generates one 0–100% stacked horizontal bar per sample

Output:
For each input file, the script saves:
- <sample_name>_CompositionBar_Clean.png
- <sample_name>_CompositionBar_Clean.pdf

Usage:
python barcode_composition_bar.py --input-dir /path/to/barcode_count_tables

Optional arguments:
--output-dir      Folder for output figures
--pattern         Input filename pattern
--count-column    Name of the count column
--title           Figure title
--dpi             Output resolution

Dependencies:
pandas
numpy
matplotlib
openpyxl


