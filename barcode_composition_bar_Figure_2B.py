#!/usr/bin/env python3

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


PALETTE = [
    "#E64B35", "#F1873F", "#EFC94C", "#73AF48", "#3C8A2E",
    "#66B2CC", "#5DADE2", "#3B5BA6", "#24387D", "#7C5295",
    "#C76BAE", "#8C564B", "#BEBEBE", "#4D4D4D", "#7A8B5E",
    "#C4533D", "#1DAEB6", "#A63D3D", "#607D8B"
]


def set_plot_style():
    plt.rcParams.update({
        "font.family": "Helvetica",
        "font.size": 10,
        "axes.labelcolor": "#2E2E2E",
        "text.color": "#2E2E2E",
        "axes.edgecolor": "#2E2E2E",
        "xtick.color": "#2E2E2E",
        "ytick.color": "#2E2E2E",
        "axes.linewidth": 0.8
    })


def sample_name_from_file(path, suffix):
    name = path.stem
    if suffix and name.endswith(suffix):
        name = name[:-len(suffix)]
    return name


def plot_composition_bar(input_file, output_dir, count_column, title, dpi, suffix):
    df = pd.read_excel(input_file)

    if count_column not in df.columns:
        raise ValueError(f"Column '{count_column}' was not found in {input_file.name}")

    df = df.copy()
    df[count_column] = pd.to_numeric(df[count_column], errors="coerce")
    df = df.dropna(subset=[count_column])
    df = df[df[count_column] > 0]

    if df.empty:
        raise ValueError(f"No positive counts were found in {input_file.name}")

    df = df.sort_values(count_column, ascending=False).reset_index(drop=True)
    df["Percentage"] = df[count_column] / df[count_column].sum() * 100

    total_barcodes = df.shape[0]
    colors = (PALETTE * (len(df) // len(PALETTE) + 1))[:len(df)]

    fig = plt.figure(figsize=(8, 2.5))
    ax = fig.add_axes([0.07, 0.25, 0.86, 0.50])

    starts = np.concatenate(([0], np.cumsum(df["Percentage"].values[:-1])))
    widths = df["Percentage"].values

    for start, width, color in zip(starts, widths, colors):
        ax.barh(0, width, left=start, color=color, height=0.6)

    ax.set_xlim(0, 100)
    ax.set_yticks([])
    ax.set_xlabel("Percentage (%)", fontsize=10)

    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)

    fig.text(
        0.5, 0.92,
        title,
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold"
    )

    fig.text(
        0.5, 0.84,
        f"{total_barcodes} unique barcodes",
        ha="center",
        va="center",
        fontsize=9.2
    )

    sample_name = sample_name_from_file(input_file, suffix)
    png_path = output_dir / f"{sample_name}_CompositionBar_Clean.png"
    pdf_path = output_dir / f"{sample_name}_CompositionBar_Clean.pdf"

    fig.savefig(png_path, dpi=dpi, bbox_inches="tight")
    fig.savefig(pdf_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)

    return png_path, pdf_path


def main():
    parser = argparse.ArgumentParser(
        description="Generate barcode composition bar plots from Excel barcode count tables."
    )
    parser.add_argument(
        "--input-dir",
        required=True,
        help="Folder containing barcode count Excel files."
    )
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Folder where output figures will be saved. Defaults to the input folder."
    )
    parser.add_argument(
        "--pattern",
        default="*_barcode_counts.xlsx",
        help="File pattern used to select input Excel files."
    )
    parser.add_argument(
        "--count-column",
        default="Count",
        help="Name of the column containing barcode counts."
    )
    parser.add_argument(
        "--title",
        default="Barcode Library",
        help="Title shown above each composition bar."
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=600,
        help="Resolution used for PNG and PDF output."
    )
    parser.add_argument(
        "--sample-suffix",
        default="_barcode_counts",
        help="Suffix removed from each input filename to define the sample name."
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir else input_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    set_plot_style()

    input_files = sorted(input_dir.glob(args.pattern))

    if not input_files:
        raise FileNotFoundError(f"No files matching '{args.pattern}' were found in {input_dir}")

    print("Input directory:", input_dir)
    print("Output directory:", output_dir)
    print("Files found:", len(input_files))

    for input_file in input_files:
        png_path, pdf_path = plot_composition_bar(
            input_file=input_file,
            output_dir=output_dir,
            count_column=args.count_column,
            title=args.title,
            dpi=args.dpi,
            suffix=args.sample_suffix
        )

        print("Generated:")
        print(png_path)
        print(pdf_path)


if __name__ == "__main__":
    main()
