#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Generate Fig. 2D-style stacked bar plot comparing observed amino-acid class frequencies
with codon-weighted expected frequencies from the standard genetic code.

Input table must contain at least two columns:
  Barcode   nucleotide barcode sequence
  Count     barcode count/abundance

Example:
  python Figure2D_AA_class_distribution.py --input barcode_counts.xlsx --sheet-name Sheet1 --output-dir results
"""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import chisquare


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
        description="Generate observed versus codon-weighted expected amino-acid class distributions."
    )
    parser.add_argument("--input", required=True, help="Input .xlsx, .xls, .csv, or .tsv file.")
    parser.add_argument("--sheet-name", default=0, help="Excel sheet name or index. Ignored for CSV/TSV files. Default: first sheet.")
    parser.add_argument("--output-dir", default=None, help="Output directory. Default: same directory as input file.")
    parser.add_argument("--barcode-column", default="Barcode", help="Name of the barcode-sequence column. Default: Barcode.")
    parser.add_argument("--count-column", default="Count", help="Name of the count column. Default: Count.")
    parser.add_argument("--count-threshold", type=float, default=10, help="Keep barcodes with Count greater than this threshold. Default: 10.")
    parser.add_argument("--aa-length", type=int, default=3, help="Number of encoded amino-acid positions to analyze. Default: 3.")
    parser.add_argument("--output-prefix", default="Figure2D_AA_class_distribution", help="Output filename prefix.")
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


def codon_weighted_expected_frequencies():
    sense_codons = [codon for codon, amino_acid in CODON_TABLE.items() if amino_acid != "*"]
    expected_counts = Counter()
    for codon in sense_codons:
        expected_counts[classify_aa(CODON_TABLE[codon])] += 1
    return np.array([expected_counts[class_name] / len(sense_codons) for class_name in CLASS_ORDER])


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
    df = df[df[args.count_column] > args.count_threshold].copy()
    df["Translated_AA"] = df[args.barcode_column].apply(lambda x: translate_first_codons(x, args.aa_length))
    df = df.dropna(subset=["Translated_AA"])

    if df.empty:
        raise ValueError("No valid barcode sequences remained after applying the count threshold and filtering incomplete, stop-containing, or ambiguous codons.")

    observed_counts_by_position = np.zeros((args.aa_length, len(CLASS_ORDER)), dtype=float)
    pooled_observed_counts = np.zeros(len(CLASS_ORDER), dtype=float)

    for aa_sequence in df["Translated_AA"]:
        for position_index, amino_acid in enumerate(aa_sequence[:args.aa_length]):
            class_index = CLASS_ORDER.index(classify_aa(amino_acid))
            observed_counts_by_position[position_index, class_index] += 1
            pooled_observed_counts[class_index] += 1

    observed_frequencies_by_position = observed_counts_by_position / observed_counts_by_position.sum(axis=1, keepdims=True)
    expected_frequencies = codon_weighted_expected_frequencies()
    expected_counts = expected_frequencies * pooled_observed_counts.sum()
    chi2_statistic, p_value = chisquare(f_obs=pooled_observed_counts, f_exp=expected_counts)

    plot_matrix = np.vstack([expected_frequencies, observed_frequencies_by_position])
    labels = ["Expected"] + [f"AA {i + 1}" for i in range(args.aa_length)]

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

    fig, ax = plt.subplots(figsize=(5.5, 4.0))
    x = np.arange(len(labels))
    bottom = np.zeros(len(labels))

    for class_name in CLASS_ORDER:
        class_index = CLASS_ORDER.index(class_name)
        values = plot_matrix[:, class_index]
        ax.bar(x, values, bottom=bottom, color=CLASS_COLORS[class_name], width=0.7)
        bottom += values

    legend_elements = [Patch(facecolor=CLASS_COLORS[class_name], label=class_name) for class_name in CLASS_ORDER]
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Proportion")
    ax.set_title("Observed AA class distribution vs codon-weighted expectation", fontsize=11, fontweight="bold")
    ax.legend(handles=legend_elements, bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=9, frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_dir / f"{args.output_prefix}.png", dpi=1200, bbox_inches="tight")
    fig.savefig(output_dir / f"{args.output_prefix}.pdf", dpi=600, bbox_inches="tight")
    plt.close(fig)

    frequency_table = pd.DataFrame(plot_matrix, columns=CLASS_ORDER)
    frequency_table.insert(0, "Category", labels)
    frequency_table.to_csv(output_dir / f"{args.output_prefix}_frequencies.tsv", sep="\t", index=False)

    stats_table = pd.DataFrame({
        "test": ["Chi-square goodness-of-fit"],
        "comparison": ["Pooled observed AA classes across inserted positions vs codon-weighted sense-codon expectation"],
        "chi_square": [chi2_statistic],
        "degrees_of_freedom": [len(CLASS_ORDER) - 1],
        "p_value": [p_value],
        "n_barcodes_analyzed": [len(df)],
        "n_amino_acids_analyzed": [int(pooled_observed_counts.sum())],
        "count_threshold": [args.count_threshold],
    })
    stats_table.to_csv(output_dir / f"{args.output_prefix}_statistics.tsv", sep="\t", index=False)

    print(f"Saved: {output_dir / f'{args.output_prefix}.png'}")
    print(f"Saved: {output_dir / f'{args.output_prefix}.pdf'}")
    print(f"Saved: {output_dir / f'{args.output_prefix}_frequencies.tsv'}")
    print(f"Saved: {output_dir / f'{args.output_prefix}_statistics.tsv'}")
    print(f"Chi-square = {chi2_statistic:.6g}; p = {p_value:.6g}")


if __name__ == "__main__":
    main()
