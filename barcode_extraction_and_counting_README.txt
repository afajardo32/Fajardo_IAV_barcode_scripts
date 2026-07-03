Barcode extraction and counting
================================

This script extracts and counts viral barcodes from paired-end sequencing reads.

Overview
--------

For each sample, the script:

1. Finds matching paired-end FASTQ files.
2. Aligns reads to a user-provided reference FASTA using Bowtie2.
3. Sorts alignments with SAMtools.
4. Retains properly paired alignments.
5. Extracts the nucleotide sequence spanning a user-defined barcode interval.
6. Counts unique barcode sequences.
7. Exports per-sample output files and a summary table.

Requirements
------------

The following command-line tools must be installed and available in the system path:

- Bowtie2
- SAMtools

The following Python packages are required:

- pysam
- pandas
- openpyxl

Example installation using conda:

conda install -c bioconda bowtie2 samtools pysam
conda install -c conda-forge pandas openpyxl

Alternatively, Python packages can be installed with pip:

pip install pysam pandas openpyxl

Input files
-----------

The script expects paired-end FASTQ files in a single input directory.

By default, R1 and R2 files are detected using these suffixes:

_R1_001.fastq.gz
_R2_001.fastq.gz

For example:

SampleA_R1_001.fastq.gz
SampleA_R2_001.fastq.gz
SampleB_R1_001.fastq.gz
SampleB_R2_001.fastq.gz

The sample name is inferred by removing the R1 suffix from the R1 filename.

A reference FASTA file is also required. The Bowtie2 index is generated automatically in the output directory if it is not already present.

Barcode coordinates
-------------------

Barcode coordinates are provided as 0-based reference coordinates, inclusive.

For example:

--barcode-start 785 --barcode-end 793

extracts reference positions 785 through 793 inclusive in 0-based coordinates.

This corresponds to positions 786 through 794 in 1-based coordinates.

Usage
-----

python barcode_extraction_and_counting.py \
  --input-dir /path/to/fastq_folder \
  --output-dir /path/to/output_folder \
  --reference-fasta /path/to/reference.fa \
  --barcode-start 785 \
  --barcode-end 793

Optional arguments
------------------

--r1-suffix

Suffix used to identify R1 FASTQ files.

Default:

_R1_001.fastq.gz

--r2-suffix

Suffix used to identify R2 FASTQ files.

Default:

_R2_001.fastq.gz

--threads

Number of threads used by Bowtie2 and SAMtools.

Default:

4

Output files
------------

For each sample, the script generates:

<sample>.bam
<sample>.bam.bai
<sample>.tsv
<sample>_barcode_counts.xlsx

The TSV file contains:

read_id    viral_barcode

The Excel barcode count file contains:

Barcode    Count

The script also generates a summary file:

barcode_extraction_summary.xlsx

This file contains, for each processed sample:

Sample
R1
R2
Extracted_reads
Unique_barcodes
BAM
TSV
Barcode_counts

Notes
-----

Only reads that fully cover the barcode interval are used.

Reads with gaps or non-contiguous query coordinates across the barcode interval are excluded.

The BAM output is filtered to retain properly paired alignments using the SAM flag:

-f 2

The Bowtie2 parameter used for ambiguous or non-standard bases is:

--np 0.5

Example
-------

python barcode_extraction_and_counting.py \
  --input-dir ./fastq \
  --output-dir ./barcode_output \
  --reference-fasta ./ReferenceMBarcode.fa \
  --barcode-start 785 \
  --barcode-end 793 \
  --threads 4
