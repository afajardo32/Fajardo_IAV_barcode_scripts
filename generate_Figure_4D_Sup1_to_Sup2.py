#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

FONT_NAMES = {font.name for font in font_manager.fontManager.ttflist}
BASE_FONT = "Helvetica" if "Helvetica" in FONT_NAMES else "DejaVu Sans"

plt.rcParams.update({
    "font.family": BASE_FONT,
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
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def require_columns(df, columns):
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError("Missing required columns: " + ", ".join(missing))


def to_percent(values):
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        raise ValueError("No rows remain after filtering.")
    if np.nanmax(arr) <= 1.01:
        arr = arr * 100.0
    total = np.nansum(arr)
    if total <= 0:
        raise ValueError("Frequency values sum to zero after filtering.")
    return arr / total * 100.0


def stacked_bounds(freq):
    lower = np.concatenate([[0], np.cumsum(freq[:-1])])
    upper = np.cumsum(freq)
    return lower, upper


def make_cmap():
    return LinearSegmentedColormap.from_list(
        "BlueWhiteRed", ["#2C5AA0", "#FFFFFF", "#B40404"], N=256
    )


def colors_from(series, norm, cmap):
    values = (
        pd.to_numeric(series, errors="coerce")
        .replace([np.inf, -np.inf], np.nan)
        .fillna(0)
        .to_numpy()
    )
    return cmap(norm(values))


def draw_transition_panel(ax, left_freq, right_freq, colors, left_label, right_label, title):
    bar_width = 0.30
    gap_width = 0.025
    transition_width = 0.05

    left_x0, left_x1 = 0.0, bar_width
    transition_x0 = left_x1 + gap_width
    transition_x1 = transition_x0 + transition_width
    right_x0 = transition_x1 + gap_width
    right_x1 = right_x0 + bar_width

    left_bottom, left_top = stacked_bounds(left_freq)
    right_bottom, right_top = stacked_bounds(right_freq)

    for i in range(len(left_freq)):
        ax.fill_betweenx([left_bottom[i], left_top[i]], left_x0, left_x1, color=colors[i], lw=0)
        ax.fill_betweenx([right_bottom[i], right_top[i]], right_x0, right_x1, color=colors[i], lw=0)
        ax.fill(
            [transition_x0, transition_x1, transition_x1, transition_x0],
            [left_bottom[i], right_bottom[i], right_top[i], left_top[i]],
            color=colors[i],
            lw=0,
        )

    ax.set_xlim(0, right_x1)
    ax.set_ylim(0, 100)
    ax.set_xticks([0.5 * (left_x0 + left_x1), 0.5 * (right_x0 + right_x1)])
    ax.set_xticklabels([left_label, right_label], fontweight="bold")
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Cumulative Frequency (%)", fontsize=10, fontweight="bold")
    ax.tick_params(labelsize=8, width=0.7)
    ax.spines["left"].set_visible(True)
    ax.spines["bottom"].set_visible(True)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=6)


def generate_figure(input_file, output_dir, sheet, dpi):
    df = pd.read_excel(input_file, sheet_name=sheet)

    required = []
    for rep in range(1, 5):
        required.extend([
            f"Sup1-Replicate{rep}_Freq",
            f"Sup2-Replicate{rep}_Freq",
            f"Sup2-Replicate{rep}_log2FC_Sup2vsSup1",
            f"Sup2-Replicate{rep}_Class_Sup2vsSup1",
        ])
    require_columns(df, required)

    if "Input_Freq" in df.columns:
        plot_df = df.sort_values("Input_Freq", ascending=False).reset_index(drop=True)
    else:
        plot_df = df.reset_index(drop=True)

    mask = np.ones(len(plot_df), dtype=bool)
    for rep in range(1, 5):
        mask &= plot_df[f"Sup1-Replicate{rep}_Freq"] > 0
        mask &= plot_df[f"Sup2-Replicate{rep}_Freq"] > 0
        mask &= plot_df[f"Sup2-Replicate{rep}_Class_Sup2vsSup1"] != "Undetermined"
    plot_df = plot_df.loc[mask].reset_index(drop=True)

    cmap = make_cmap()
    norm = TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4)

    fig, axes = plt.subplots(1, 4, figsize=(10.2, 6.9), dpi=dpi, sharey=True)

    for rep in range(1, 5):
        ax = axes[rep - 1]
        sup1_freq = to_percent(plot_df[f"Sup1-Replicate{rep}_Freq"].values)
        sup2_freq = to_percent(plot_df[f"Sup2-Replicate{rep}_Freq"].values)
        colors = colors_from(plot_df[f"Sup2-Replicate{rep}_log2FC_Sup2vsSup1"], norm, cmap)
        draw_transition_panel(
            ax,
            sup1_freq,
            sup2_freq,
            colors,
            "",
            "Output (2nd infection)",
            f"Replicate {rep}",
        )
        if rep != 1:
            ax.set_ylabel("")

    fig.subplots_adjust(left=0.07, right=0.99, top=0.90, bottom=0.22, wspace=0.08)
    cax = fig.add_axes([0.11, 0.10, 0.84, 0.040])
    cbar = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, orientation="horizontal")
    cbar.set_label("Log2 Enrichment", fontsize=10, fontweight="bold")

    output_dir.mkdir(parents=True, exist_ok=True)
    png_file = output_dir / "Figure_2D_Sup1_to_Sup2_barcode_transition.png"
    pdf_file = output_dir / "Figure_2D_Sup1_to_Sup2_barcode_transition.pdf"
    fig.savefig(png_file, dpi=dpi)
    fig.savefig(pdf_file, dpi=dpi)
    plt.close(fig)
    return png_file, pdf_file


def main():
    parser = argparse.ArgumentParser(description="Generate Figure 2D barcode transition plot: Sup1 to Sup2.")
    parser.add_argument("-i", "--input", required=True, help="Input Excel source-data table.")
    parser.add_argument("-o", "--output-dir", default=None, help="Output directory. Default: input file directory.")
    parser.add_argument("--sheet", default="0", help="Excel sheet name or zero-based sheet index. Default: 0.")
    parser.add_argument("--dpi", type=int, default=1200, help="Export resolution. Default: 1200.")
    args = parser.parse_args()

    input_file = Path(args.input)
    output_dir = Path(args.output_dir) if args.output_dir else input_file.parent
    sheet = int(args.sheet) if str(args.sheet).isdigit() else args.sheet

    output_files = generate_figure(input_file, output_dir, sheet, args.dpi)
    for output_file in output_files:
        print(output_file)


if __name__ == "__main__":
    main()
