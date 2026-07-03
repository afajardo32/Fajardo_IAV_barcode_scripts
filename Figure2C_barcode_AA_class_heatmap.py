#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Generate Fig. 2C-style heatmap of amino-acid physicochemical classes encoded by barcode insertions.

Input table must contain at least two columns:
  Barcode   nucleotide barcode sequence
  Count     barcode count/abundance

Example:
  python Figure2C_barcode_AA_class_heatmap.py --input barcode_counts.xlsx --sheet-name Sheet1 --output-dir results
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_CLASS = {
    "Nonpolar, Aliphatic": set("AVLIMPG"),
    "Aromatic": set("FYW"),
    "Polar, Uncharged": set("STNQC"),
    "Acidic": set("DE"),
    "Basic": set("KRH"),
}

CLASS_ORDER = [
    "Nonpolar, Aliphatic",
    "Aromatic",
    "Polar, Uncharged",
    "Acidic",
    "Basic",
]

CLASS_COLORS = {
    "Nonpolar, Aliphatic": "#E64B35",
    "Aromatic": "#F1873F",
    "Polar, Uncharged": "#66B2CC",
    "Acidic": "#C4533D",
    "Basic": "#7C5295",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate a heatmap of amino-acid physicochemical classes encoded by the most abundant barcodes."
    )
    parser.add_argument("--input", required=True, help="Input .xlsx, .xls, .csv, or .tsv file.")
    parser.add_argument("--sheet-name", default=0, help="Excel sheet name or index. Ignored for CSV/TSV files. Default: first sheet.")
    parser.add_argument("--output-dir", default=None, help="Output directory. Default: same directory as input file.")
    parser.add_argument("--barcode-column", default="Barcode", help="Name of the barcode-sequence column. Default: Barcode.")
    parser.add_argument("--count-column", default="Count", help="Name of the count column. Default: Count.")
    parser.add_argument("--top-n", type=int, default=100, help="Number of most abundant barcodes to display. Default: 100.")
    parser.add_argument("--aa-length", type=int, default=3, help="Number of encoded amino-acid positions to plot. Default: 3.")
    parser.add_argument("--output-prefix", default="Figure2C_barcode_AA_class_heatmap", help="Output filename prefix.")
    return parser.parse_args()


def read_input_table(path, sheet_name):
    suffix = Path(path).suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        sheet = int(sheet_name) if str(sheet_name).isdigit() else sheet_name
        return pd.read_excel(path, sheet_name=sheet)
    if suffix == ".csv":
        return pd.read_csv(path)
    if suffix in {".tsv", ".txt"}:
        return pd.read_csv(path, sep="\t")
    raise ValueError("Input file must be .xlsx, .xls, .csv, .tsv, or .txt")


def normalize_barcode(sequence):
    return str(sequence).upper().replace("U", "T").strip()


def translate_first_codons(sequence, aa_length):
    sequence = normalize_barcode(sequence)
    required_nt = aa_length * 3
    if len(sequence) < required_nt:
        return None
    amino_acids = []
    for i in range(0, required_nt, 3):
        codon = sequence[i:i + 3]
        aa = CODON_TABLE.get(codon, "X")
        if aa in {"*", "X"}:
            return None
        amino_acids.append(aa)
    return "".join(amino_acids)


def classify_aa(amino_acid):
    for class_name, amino_acids in AA_CLASS.items():
        if amino_acid in amino_acids:
            return class_name
    raise ValueError(f"Cannot classify amino acid: {amino_acid}")


def main():
    args = parse_args()
    input_path = Path(args.input)
    output_dir = Path(args.output_dir) if args.output_dir else input_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    df = read_input_table(input_path, args.sheet_name)
    required_columns = {args.barcode_column, args.count_column}
    missing = required_columns.difference(df.columns)
    if missing:
        raise ValueError(f"Missing required column(s): {', '.join(sorted(missing))}")

    df = df[[args.barcode_column, args.count_column]].dropna().copy()
    df[args.count_column] = pd.to_numeric(df[args.count_column], errors="coerce")
    df = df.dropna(subset=[args.count_column])
    df = df[df[args.count_column] > 0]
    df["Translated_AA"] = df[args.barcode_column].apply(lambda x: translate_first_codons(x, args.aa_length))
    df = df.dropna(subset=["Translated_AA"])
    df = df.sort_values(args.count_column, ascending=False).head(args.top_n).reset_index(drop=True)

    if df.empty:
        raise ValueError("No valid barcode sequences remained after filtering incomplete, stop-containing, or ambiguous codons.")

    class_matrix = np.zeros((args.aa_length, len(df)), dtype=int)
    for column_index, aa_sequence in enumerate(df["Translated_AA"]):
        for position_index, amino_acid in enumerate(aa_sequence[:args.aa_length]):
            class_matrix[position_index, column_index] = CLASS_ORDER.index(classify_aa(amino_acid))

    plt.rcParams.update({
        "font.family": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 10,
        "axes.labelcolor": "#2E2E2E",
        "text.color": "#2E2E2E",
        "axes.edgecolor": "#2E2E2E",
        "xtick.color": "#2E2E2E",
        "ytick.color": "#2E2E2E",
        "axes.linewidth": 0.8,
    })

    cmap = ListedColormap([CLASS_COLORS[class_name] for class_name in CLASS_ORDER])
    legend_elements = [Patch(facecolor=CLASS_COLORS[class_name], label=class_name) for class_name in CLASS_ORDER]

    fig_width = max(8, len(df) * 0.12)
    fig_height = max(2.5, args.aa_length * 0.8)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    ax.imshow(class_matrix, aspect="auto", cmap=cmap, interpolation="nearest", vmin=0, vmax=len(CLASS_ORDER) - 1)
    ax.set_xticks(range(len(df)))
    ax.set_xticklabels(df[args.barcode_column].astype(str).tolist(), rotation=90, fontsize=5)
    ax.set_yticks(range(args.aa_length))
    ax.set_yticklabels([f"AA {i + 1}" for i in range(args.aa_length)])
    ax.set_title("Amino acid physicochemical classes encoded by the most abundant barcodes", fontsize=12, fontweight="bold")
    ax.legend(handles=legend_elements, bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=9, title="AA class", frameon=False)

    fig.tight_layout()
    fig.savefig(output_dir / f"{args.output_prefix}.png", dpi=1200, bbox_inches="tight")
    fig.savefig(output_dir / f"{args.output_prefix}.pdf", dpi=600, bbox_inches="tight")
    plt.close(fig)

    output_table = df[[args.barcode_column, args.count_column, "Translated_AA"]].copy()
    output_table.to_csv(output_dir / f"{args.output_prefix}_source_data.tsv", sep="\t", index=False)

    print(f"Saved: {output_dir / f'{args.output_prefix}.png'}")
    print(f"Saved: {output_dir / f'{args.output_prefix}.pdf'}")
    print(f"Saved: {output_dir / f'{args.output_prefix}_source_data.tsv'}")


if __name__ == "__main__":
    main()
