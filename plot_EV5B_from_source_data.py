#!/usr/bin/env python3
import sys
import pandas as pd
import matplotlib.pyplot as plt

if len(sys.argv) < 3:
    raise SystemExit("Usage: python plot_EV5B_from_source_data.py EV5B_source_data.xlsx output_prefix")

source = sys.argv[1]
out = sys.argv[2]
df = pd.read_excel(source, sheet_name="Cell_Rarefaction_Summary")
fig, ax = plt.subplots(figsize=(4.2, 3.2))
for rep, d in df.groupby("Biological_Replicate", sort=False):
    ax.plot(d["Cells_subsampled_percent"], d["Barcode_clusters_recovered_percent_median"], linewidth=2, label=str(rep))
ax.set_xlabel("Profiled cells subsampled (%)")
ax.set_ylabel("Cell-associated barcode clusters recovered (%)")
ax.set_xlim(10, 100)
ax.set_ylim(0, 105)
ax.legend(frameon=False, fontsize=7)
fig.tight_layout()
fig.savefig(out + ".pdf")
fig.savefig(out + ".png", dpi=600)
