#!/usr/bin/env python3
import sys
import pandas as pd
import matplotlib.pyplot as plt

if len(sys.argv) < 3:
    raise SystemExit("Usage: python plot_EV5A_from_source_data.py EV5A_source_data.xlsx output_prefix")

source_xlsx = sys.argv[1]
out_prefix = sys.argv[2]

df = pd.read_excel(source_xlsx, sheet_name="Rarefaction_Summary")

order = ["Biological replicate 1", "Biological replicate 2", "Biological replicate 3", "Biological replicate 4", "Input"]
colors = {
    "Biological replicate 1": "#1f77b4",
    "Biological replicate 2": "#ff7f0e",
    "Biological replicate 3": "#2ca02c",
    "Biological replicate 4": "#d62728",
    "Input": "#9467bd",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 10,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, ax = plt.subplots(figsize=(5.2, 4.0))
for sample in order:
    sub = df[df["Sample"] == sample].sort_values("Subsampling_depth_percent")
    ax.plot(
        sub["Subsampling_depth_percent"],
        sub["Median_detected_barcode_clusters_percent"],
        marker="o",
        markersize=3.5,
        linewidth=1.4,
        color=colors[sample],
        label=sample,
    )

ax.set_xlim(8, 102)
ax.set_ylim(0, 105)
ax.set_xticks([20, 40, 60, 80, 100])
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("Subsampling depth (% of full dataset)")
ax.set_ylabel("Detected barcode clusters (% of full dataset)")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, loc="lower left", fontsize=8)
ax.text(-0.13, 1.04, "A", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top", ha="left")
fig.tight_layout()

fig.savefig(out_prefix + ".png", dpi=600)
fig.savefig(out_prefix + ".pdf")
fig.savefig(out_prefix + ".svg")
