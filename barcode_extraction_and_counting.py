#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Barcode extraction and counting from paired-end sequencing reads.

This script:
1. Finds paired-end FASTQ files in an input directory.
2. Builds a Bowtie2 index for the provided reference FASTA, if needed.
3. Aligns each read pair to the reference using Bowtie2.
4. Sorts and filters properly paired alignments using SAMtools.
5. Extracts the nucleotide sequence spanning a user-defined barcode interval.
6. Counts unique barcodes.
7. Exports per-sample TSV, Excel, BAM, BAM index, and a summary Excel file.

Coordinates are expected in 0-based reference coordinates, as used by pysam.
For example, barcode_start=785 and barcode_end=793 extracts positions
785 through 793 inclusive in 0-based coordinates, corresponding to
positions 786 through 794 in 1-based coordinates.
"""

import argparse
import subprocess
from pathlib import Path
from collections import Counter

import pysam
import pandas as pd


def run_command(command, stdin=None, stdout=None):
    """Run a shell command and raise an error if it fails."""
    subprocess.run(command, stdin=stdin, stdout=stdout, check=True)


def build_index(reference_fasta, reference_index):
    """Build a Bowtie2 index if it does not already exist."""
    expected_index = Path(str(reference_index) + ".1.bt2")

    if expected_index.exists():
        print(f"Bowtie2 index found: {reference_index}")
        return

    print(f"Building Bowtie2 index for: {reference_fasta}")
    run_command(["bowtie2-build", str(reference_fasta), str(reference_index)])


def find_fastq_pairs(input_dir, r1_suffix, r2_suffix):
    """
    Find paired-end FASTQ files.

    A sample is identified by removing r1_suffix from the R1 filename.
    The matching R2 file is expected to have the same sample prefix and r2_suffix.
    """
    input_dir = Path(input_dir)
    r1_files = sorted(input_dir.glob(f"*{r1_suffix}"))

    pairs = []

    for r1 in r1_files:
        sample_name = r1.name.replace(r1_suffix, "")
        r2 = input_dir / f"{sample_name}{r2_suffix}"

        if r2.exists():
            pairs.append((sample_name, r1, r2))
        else:
            print(f"WARNING: no matching R2 file found for {r1.name}")

    return pairs


def align_reads(reference_index, r1, r2, bam_file, threads):
    """
    Align paired-end reads to the reference and retain properly paired alignments.

    Output:
    - sorted and filtered BAM
    - BAM index
    """
    print(f"Aligning: {r1.name} and {r2.name}")

    align = subprocess.Popen(
        [
            "bowtie2",
            "-x", str(reference_index),
            "-1", str(r1),
            "-2", str(r2),
            "--np", "0.5",
            "-p", str(threads),
        ],
        stdout=subprocess.PIPE,
    )

    sort = subprocess.Popen(
        ["samtools", "sort", "-@", str(threads)],
        stdin=align.stdout,
        stdout=subprocess.PIPE,
    )

    with open(bam_file, "wb") as outbam:
        run_command(
            ["samtools", "view", "-@", str(threads), "-b", "-f", "2"],
            stdin=sort.stdout,
            stdout=outbam,
        )

    run_command(["samtools", "index", "-@", str(threads), str(bam_file)])


def extract_barcodes(bam_file, tsv_file, barcode_start, barcode_end):
    """
    Extract barcode sequences from reads covering the full barcode interval.

    Parameters
    ----------
    bam_file : Path
        Input BAM file.
    tsv_file : Path
        Output TSV file with read_id and viral_barcode.
    barcode_start : int
        Start coordinate of the barcode interval, 0-based, inclusive.
    barcode_end : int
        End coordinate of the barcode interval, 0-based, inclusive.

    Returns
    -------
    int
        Number of reads from which a barcode was extracted.
    """
    barcode_positions = list(range(barcode_start, barcode_end + 1))
    barcode_count = 0

    with pysam.AlignmentFile(bam_file, "rb") as samfile:
        if len(samfile.references) == 0:
            raise RuntimeError(f"No reference contigs found in BAM: {bam_file}")

        contig_name = samfile.references[0]
        reads = samfile.fetch(contig_name, barcode_start, barcode_end + 1)

        with open(tsv_file, "w") as outfile:
            outfile.write("read_id\tviral_barcode\n")

            for read in reads:
                aligned_pairs = read.get_aligned_pairs(matches_only=False)

                barcode_pairs = [
                    pair for pair in aligned_pairs
                    if pair[0] is not None and pair[1] in barcode_positions
                ]

                if len(barcode_pairs) != len(barcode_positions):
                    continue

                read_coordinates = [pair[0] for pair in barcode_pairs]

                expected_coordinates = list(
                    range(read_coordinates[0], read_coordinates[-1] + 1)
                )

                if read_coordinates != expected_coordinates:
                    continue

                barcode = read.query_sequence[
                    read_coordinates[0]:read_coordinates[-1] + 1
                ]

                if barcode:
                    outfile.write(f"{read.query_name}\t{barcode}\n")
                    barcode_count += 1

    return barcode_count


def count_barcodes(tsv_file, xlsx_file):
    """
    Count barcode occurrences from a TSV file and export an Excel table.

    Output Excel columns:
    - Barcode
    - Count
    """
    barcodes = []

    with open(tsv_file) as infile:
        next(infile)

        for line in infile:
            fields = line.rstrip("\n").split("\t")

            if len(fields) == 2:
                barcodes.append(fields[1])

    counts = Counter(barcodes)

    df = pd.DataFrame(counts.items(), columns=["Barcode", "Count"])
    df = df.sort_values("Count", ascending=False).reset_index(drop=True)
    df["Count"] = pd.to_numeric(df["Count"], errors="coerce").fillna(0).astype(int)

    df.to_excel(xlsx_file, index=False)

    return df


def main():
    parser = argparse.ArgumentParser(
        description="Extract and count viral barcodes from paired-end sequencing reads."
    )

    parser.add_argument(
        "--input-dir",
        required=True,
        help="Directory containing paired-end FASTQ files.",
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory where output files will be written.",
    )

    parser.add_argument(
        "--reference-fasta",
        required=True,
        help="Reference FASTA file used for Bowtie2 alignment.",
    )

    parser.add_argument(
        "--barcode-start",
        type=int,
        required=True,
        help="Barcode start coordinate, 0-based, inclusive.",
    )

    parser.add_argument(
        "--barcode-end",
        type=int,
        required=True,
        help="Barcode end coordinate, 0-based, inclusive.",
    )

    parser.add_argument(
        "--r1-suffix",
        default="_R1_001.fastq.gz",
        help="Suffix identifying R1 FASTQ files.",
    )

    parser.add_argument(
        "--r2-suffix",
        default="_R2_001.fastq.gz",
        help="Suffix identifying R2 FASTQ files.",
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Number of threads used by Bowtie2 and SAMtools.",
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    reference_fasta = Path(args.reference_fasta)

    output_dir.mkdir(parents=True, exist_ok=True)

    reference_index = output_dir / reference_fasta.stem

    build_index(reference_fasta, reference_index)

    fastq_pairs = find_fastq_pairs(
        input_dir=input_dir,
        r1_suffix=args.r1_suffix,
        r2_suffix=args.r2_suffix,
    )

    if len(fastq_pairs) == 0:
        raise RuntimeError("No paired-end FASTQ files were found.")

    summary = []

    for sample_name, r1, r2 in fastq_pairs:
        print(f"\nProcessing sample: {sample_name}")

        bam_file = output_dir / f"{sample_name}.bam"
        tsv_file = output_dir / f"{sample_name}.tsv"
        xlsx_file = output_dir / f"{sample_name}_barcode_counts.xlsx"

        align_reads(
            reference_index=reference_index,
            r1=r1,
            r2=r2,
            bam_file=bam_file,
            threads=args.threads,
        )

        barcode_count = extract_barcodes(
            bam_file=bam_file,
            tsv_file=tsv_file,
            barcode_start=args.barcode_start,
            barcode_end=args.barcode_end,
        )

        if barcode_count > 0:
            df = count_barcodes(tsv_file, xlsx_file)
            unique_barcodes = df.shape[0]
            barcode_counts_file = xlsx_file.name
        else:
            unique_barcodes = 0
            barcode_counts_file = ""

        summary.append(
            {
                "Sample": sample_name,
                "R1": r1.name,
                "R2": r2.name,
                "Extracted_reads": barcode_count,
                "Unique_barcodes": unique_barcodes,
                "BAM": bam_file.name,
                "TSV": tsv_file.name,
                "Barcode_counts": barcode_counts_file,
            }
        )

        print(f"Extracted barcode reads: {barcode_count}")
        print(f"Unique barcodes: {unique_barcodes}")

    summary_df = pd.DataFrame(summary)
    summary_file = output_dir / "barcode_extraction_summary.xlsx"
    summary_df.to_excel(summary_file, index=False)

    print("\nAnalysis completed.")
    print(f"Summary file: {summary_file}")


if __name__ == "__main__":
    main()
