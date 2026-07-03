Figure 2C script README

Script:
Figure2C_barcode_AA_class_heatmap.py

Purpose:
This script generates a Fig. 2C-style heatmap showing the physicochemical class of each amino acid encoded by the most abundant barcode-derived nucleotide insertions.

Input:
A table in XLSX, XLS, CSV, TSV, or TXT format with at least these columns:
- Barcode: nucleotide barcode sequence
- Count: barcode count or abundance

Default behavior:
- Sorts barcodes by Count in descending order.
- Selects the top 100 barcodes.
- Translates the first 9 nucleotides as three codons using the standard genetic code.
- Excludes barcodes with incomplete codons, ambiguous codons, or stop codons within the analyzed insertion.
- Classifies each amino acid into one of five physicochemical classes:
  Nonpolar/aliphatic, aromatic, polar/uncharged, acidic, or basic.
- Generates a heatmap with barcode variants as columns and amino-acid positions as rows.

Example command:
python Figure2C_barcode_AA_class_heatmap.py --input barcode_counts.xlsx --sheet-name Sheet1 --output-dir results

Optional arguments:
--barcode-column    name of the barcode column; default: Barcode
--count-column      name of the count column; default: Count
--top-n             number of barcodes to plot; default: 100
--aa-length         number of encoded amino-acid positions to analyze; default: 3
--output-prefix     prefix for output files

Output:
- Figure2C_barcode_AA_class_heatmap.png
- Figure2C_barcode_AA_class_heatmap.pdf
- Figure2C_barcode_AA_class_heatmap_source_data.tsv

Dependencies:
Python 3, pandas, numpy, matplotlib, and openpyxl for Excel input.
