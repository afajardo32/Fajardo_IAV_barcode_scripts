README — NS insertion-screen plot script

This script generates the NS insertion-screen figure from a single source-data table.

Required input table:
- CSV file with the following columns:
  - position
  - Input
  - S2
  - AF

Output:
- NS_insertion_screen.png
- NS_insertion_screen.pdf
- NS_insertion_screen_sessionInfo.txt

The script plots insertion counts along influenza A virus segment 8, highlights packaging-signal regions, and includes a schematic of the NS1 and NS2 coding regions.

Before running:
1. Confirm that the source-data CSV contains the required columns.
2. Set source_file to the path of the source-data CSV.
3. Set output_dir to the desired output folder.
4. Run the script in R.

Required R packages:
- ggplot2
- patchwork
- grid
- Cairo
- scales
