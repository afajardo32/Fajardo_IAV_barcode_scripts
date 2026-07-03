#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("cairo")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "Helvetica",
    "font.size": 9,
    "font.weight": "bold",
    "axes.labelcolor": "#2E2E2E",
    "axes.edgecolor": "#2E2E2E",
    "axes.linewidth": 0.7,
    "xtick.color": "#2E2E2E",
    "ytick.color": "#2E2E2E",
    "text.color": "#2E2E2E",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})

PALETTE = [
    "#9d4e4d", "#6b939a", "#76a7a9", "#bc6854", "#8e8d68", "#5a6553", "#838284", "#c4c4c4",
    "#8a6c5f", "#af6f94", "#b880b4", "#7b6197", "#3a407c", "#485b99", "#6887bd", "#76b0de",
    "#79aca6", "#598a33", "#73a754", "#b2bf6e", "#edcf6b", "#e6ad68", "#e38d5d", "#dc684b",
    "#bb756f", "#638591", "#996a6d", "#985b59", "#56adb6", "#859a9a", "#bb573f"
]


def assign_colors(n):
    return (PALETTE * int(np.ceil(n / len(PALETTE))))[:n]


def as_percent_of_total(x):
    arr = np.asarray(x, float)
    if arr.size == 0:
        return arr
    return arr * 100.0 if np.nanmax(arr) <= 1.01 else arr


def stacked_bounds(freq):
    freq = np.asarray(freq, float)
    bottom = np.concatenate([[0], np.cumsum(freq[:-1])])
    top = np.cumsum(freq)
    return bottom, top


def main():
    parser = argparse.ArgumentParser(description="Plot one-panel enriched barcode transition from Input to mean Sup1.")
    parser.add_argument("--barcode_xlsx", required=True, help="Excel table with barcode frequencies and log2FC values.")
    parser.add_argument("--metadata_csv", required=True, help="Single-cell metadata CSV with sample, Num_Clusters and Cluster_* columns.")
    parser.add_argument("--outdir", default=None, help="Output directory. Default: directory of barcode_xlsx.")
    parser.add_argument("--cutoff", type=float, default=0.5, help="log2FC cutoff used to define enriched barcodes.")
    parser.add_argument("--prefix", default="TimmStyle_Input_to_Sup1_EnrichedOnly_ALLREPS_ONEPANEL", help="Output filename prefix.")
    args = parser.parse_args()

    outdir = args.outdir or os.path.dirname(os.path.abspath(args.barcode_xlsx))
    os.makedirs(outdir, exist_ok=True)

    df = pd.read_excel(args.barcode_xlsx)
    meta = pd.read_csv(args.metadata_csv, low_memory=False)

    cluster_cols = [c for c in meta.columns if c.startswith("Cluster_")]
    if not cluster_cols:
        raise SystemExit("No Cluster_* columns found in metadata CSV.")
    if "Num_Clusters" not in meta.columns or "sample" not in meta.columns:
        raise SystemExit("metadata_csv must contain sample and Num_Clusters columns.")

    required = {"Cluster", "Input_Freq"}
    for r in range(1, 5):
        required |= {f"Sup1-Replicate{r}_Freq", f"Sup1-Replicate{r}_log2FC"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise SystemExit("Missing columns in barcode_xlsx: " + ", ".join(missing))

    sample_to_rep = {"s1": 1, "s2": 1, "s3": 2, "s4": 2, "s5": 3, "s6": 3, "s7": 4, "s8": 4}
    meta["Biorep"] = meta["sample"].map(sample_to_rep)

    enriched_sets = {}
    for r in range(1, 5):
        cond = (
            (df["Input_Freq"] > 0) &
            (df[f"Sup1-Replicate{r}_Freq"] > 0) &
            (df[f"Sup1-Replicate{r}_log2FC"] > args.cutoff)
        )
        enriched_sets[r] = set(df.loc[cond, "Cluster"].astype(str))

    union_enriched = set().union(*enriched_sets.values())
    if not union_enriched:
        raise SystemExit("No enriched clusters found.")

    sub = df[df["Cluster"].astype(str).isin(union_enriched)].copy()
    sub["Cluster"] = sub["Cluster"].astype(str)
    sub["InputAbs"] = as_percent_of_total(sub["Input_Freq"].values)

    sup_cols = [f"Sup1-Replicate{r}_Freq" for r in range(1, 5)]
    sup_mat = as_percent_of_total(sub[sup_cols].astype(float).to_numpy())
    sub["Sup1AbsMean"] = np.nanmean(sup_mat, axis=1)

    sub = sub.sort_values("InputAbs", ascending=False).reset_index(drop=True)
    sub["Color"] = assign_colors(len(sub))

    input_abs = sub["InputAbs"].values
    sup1_abs = sub["Sup1AbsMean"].values
    input_sum = float(np.nansum(input_abs))
    sup1_sum = float(np.nansum(sup1_abs))

    lb, lt = stacked_bounds(input_abs)
    rb, rt = stacked_bounds(sup1_abs)

    meta2 = meta.copy()
    for c in cluster_cols:
        meta2[c] = meta2[c].astype(str)

    hits = meta2[cluster_cols].isin(union_enriched).any(axis=1)
    meta_hits = meta2.loc[hits]
    mono = int((meta_hits["Num_Clusters"] == 1).sum())
    co = int((meta_hits["Num_Clusters"] > 1).sum())
    total = mono + co
    mono_pct = mono / total * 100 if total else 0.0
    co_pct = co / total * 100 if total else 0.0

    fig, ax = plt.subplots(figsize=(6.8, 6.0), dpi=300)

    L0, L1 = 0.00, 0.36
    T0, T1 = L1, 0.48
    R0, R1 = T1, 0.84
    X_TEXT = 0.90
    X_LIM = 1.12

    for i, color in enumerate(sub["Color"]):
        ax.fill_betweenx([lb[i], lt[i]], L0, L1, color=color, lw=0)
        ax.fill_betweenx([rb[i], rt[i]], R0, R1, color=color, lw=0)
        ax.fill([T0, T1, T1, T0], [lb[i], rb[i], rt[i], lt[i]], color=color, lw=0)

    ymax = max(1.0, input_sum, sup1_sum)
    ax.set_ylim(0, ymax)
    ax.set_xlim(0, X_LIM)
    ax.set_xticks([(L0 + L1) / 2, (R0 + R1) / 2])
    ax.set_xticklabels(["Input", "Sup1 (mean of reps)"], fontweight="bold")
    ax.set_ylabel("Frequency (% of total library)", fontsize=10, fontweight="bold")
    ax.set_title(f"Enriched clusters (union across 4 biological replicates; log2FC > {args.cutoff})", fontsize=11, fontweight="bold")

    ann = (
        f"Enriched block\n"
        f"Input {input_sum:.1f}% → Sup1 {sup1_sum:.1f}%\n"
        f"Mono {mono_pct:.1f}% | Co {co_pct:.1f}%\n"
        f"Clusters: {len(union_enriched)}"
    )
    ax.text(X_TEXT, 0.50, ann, transform=ax.transAxes, ha="left", va="center", fontsize=9, fontweight="bold")
    ax.plot([X_TEXT - 0.03, X_TEXT - 0.03], [0.06, 0.94], transform=ax.transAxes, color="#2E2E2E", lw=0.8)

    plt.tight_layout()
    ts = time.strftime("%Y%m%d-%H%M%S")
    png = os.path.join(outdir, f"{args.prefix}_{ts}.png")
    pdf = os.path.join(outdir, f"{args.prefix}_{ts}.pdf")
    fig.savefig(png, dpi=900, bbox_inches="tight", pad_inches=0.08)
    fig.savefig(pdf, dpi=900, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)

    print(png)
    print(pdf)


if __name__ == "__main__":
    main()
