Figure 2D script README

Script:
Figure2D_AA_class_distribution.py

Purpose:
This script generates a Fig. 2D-style stacked bar plot comparing the observed physicochemical class distribution of amino acids encoded by recovered barcode insertions with the expected distribution based on sense-codon degeneracy in the standard genetic code.

Input:
A table in XLSX, XLS, CSV, TSV, or TXT format with at least these columns:
- Barcode: nucleotide barcode sequence
- Count: barcode count or abundance

Default behavior:
- Keeps barcodes with Count > 10.
- Translates the first 9 nucleotides as three codons using the standard genetic code.
- Excludes barcodes with incomplete codons, ambiguous codons, or stop codons within the analyzed insertion.
- Classifies each amino acid into one of five physicochemical classes:
  Nonpolar/aliphatic, aromatic, polar/uncharged, acidic, or basic.
- Calculates observed class frequencies separately for AA1, AA2, and AA3.
- Calculates the Expected bar from all 61 sense codons, so amino-acid classes are weighted by codon degeneracy.
- Performs a chi-square goodness-of-fit test comparing pooled observed class counts across AA1-AA3 with the codon-weighted expected distribution.

Example command:
python Figure2D_AA_class_distribution.py --input barcode_counts.xlsx --sheet-name Sheet1 --output-dir results

Optional arguments:
--barcode-column      name of the barcode column; default: Barcode
--count-column        name of the count column; default: Count
--count-threshold     only barcodes with Count greater than this value are analyzed; default: 10
--aa-length           number of encoded amino-acid positions to analyze; default: 3
--output-prefix       prefix for output files

Output:
- Figure2D_AA_class_distribution.png
- Figure2D_AA_class_distribution.pdf
- Figure2D_AA_class_distribution_frequencies.tsv
- Figure2D_AA_class_distribution_statistics.tsv

Dependencies:
Python 3, pandas, numpy, matplotlib, scipy, and openpyxl for Excel input.
