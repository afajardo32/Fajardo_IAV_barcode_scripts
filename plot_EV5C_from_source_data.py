#!/usr/bin/env python3
import sys
import pandas as pd
import matplotlib.pyplot as plt

if len(sys.argv) < 3:
    raise SystemExit("Usage: python plot_EV5C_from_source_data.py EV5C_source_data.xlsx output_prefix")

source = sys.argv[1]
out = sys.argv[2]
df = pd.read_excel(source, sheet_name="Top50_Stability_Summary")
fig, ax = plt.subplots(figsize=(4.2, 3.2))
for sample, d in df.groupby("Sample", sort=False):
    ax.plot(d["Depth_percent"], d["Top50_overlap_percent_median"], linewidth=2, label=sample)
ax.set_xlabel("Subsampled count depth (%)")
ax.set_ylabel("Top 50 barcode identity retained (%)")
ax.set_xlim(10, 100)
ax.set_ylim(0, 105)
ax.legend(frameon=False, fontsize=7)
fig.tight_layout()
fig.savefig(out + ".pdf")
fig.savefig(out + ".png", dpi=600)
