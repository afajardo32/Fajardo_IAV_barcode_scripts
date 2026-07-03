README — Figure 2A plot generation script

This script generates Figure 2A from a single source-data table containing insertion positions and read counts for three conditions.

Required input table:
- A CSV file with the following columns:
  - position
  - Input
  - S2
  - AF

Output:
- Figure_2A.png
- Figure_2A.pdf
- Figure_2A_sessionInfo.txt

The script plots insertion counts along influenza A virus segment 7, highlights packaging-signal regions, and includes a schematic of the M1 and M2 coding regions.

Before running:
1. Confirm that the input CSV contains the required columns.
2. Set the input file path.
3. Set the output directory.
4. Run the script in R.

Required R packages:
- ggplot2
- patchwork
- grid
- Cairo
- scales
