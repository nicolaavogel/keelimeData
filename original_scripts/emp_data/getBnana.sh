#!/bin/bash

# Usage: ./map_and_extract.sh <input_fastq> <output_bam> <reference_fasta> <subset_fastq>
# Example: ./map_and_extract.sh sample.fq sample.bam reference.fa subset.fq

# Input parameters
FASTQ=$1
OUTPUT_BAM=$2
REFERENCE=$3
SUBSET_FASTQ=$4

# Paths to tools
BWA="/home/ctools/bwa-0.7.17/bwa"
SAMTOOLS="/home/ctools/samtools-1.13/samtools"
SEQTK="seqtk"

# Step 1: Index reference genome if not already indexed
if [ ! -f "${REFERENCE}.bwt" ]; then
    echo "Indexing reference genome..."
    $BWA index "$REFERENCE"
fi

# Step 2: Mapping reads with bwa aln
echo "Mapping reads..."
$BWA aln -l 1024 -n 0.02 -o 2 -t 10 "$REFERENCE" "$FASTQ" | \
$BWA samse "$REFERENCE" - "$FASTQ" | \
$SAMTOOLS view -F 4 -q 25 -@ 10 -uS - | \
$SAMTOOLS sort -@ 10 -o "$OUTPUT_BAM"

# Step 3: Extract mapped read names
MAPPED_READS="mapped_reads.txt"
echo "Extracting mapped read names..."
$SAMTOOLS view -F 4 "$OUTPUT_BAM" | cut -f1 | sort | uniq > "$MAPPED_READS"

# Step 4: Subset original FASTQ file
echo "Extracting mapped reads from FASTQ..."
$SEQTK subseq "$FASTQ" "$MAPPED_READS" > "$SUBSET_FASTQ"

echo "Pipeline completed! Subsetted FASTQ file: $SUBSET_FASTQ"
