#!/bin/bash

# Check if the correct number of arguments is given
if [ "$#" -ne 4 ]; then
    echo "Usage: $0 <input_fastq> <output_bam> <reference_fasta> <output_prefix>"
    exit 1
fi

# Assign arguments to variables
input_fastq=$1
output_bam=$2
reference_fasta=$3
output_prefix=$4

samtools faidx $reference_fasta
# Variables for generated file names
sorted_bam="${output_bam%.*}.sort.bam"
bam_5p_prof="${output_prefix}_5p.prof"
bam_3p_prof="${output_prefix}_3p.prof"
log_file="${output_prefix}.log"

# Command 1: Map reads to the reference (assuming mapBWA.sh does that)
./mapBWA.sh $input_fastq $sorted_bam $reference_fasta

# Command 2: Generate profiles from BAM
/home/ctools/bam2prof/src/bam2prof -double -5p $bam_5p_prof -3p $bam_3p_prof $sorted_bam

# Command 3: Index the sorted BAM
samtools index $sorted_bam

# Command 4: Run endoCaller
/home/ctools/schmutzi-1.5.6/src/endoCaller -seq ${output_prefix}Cons.fa -log $log_file -name ${output_prefix}one -deam5p $bam_5p_prof -deam3p $bam_3p_prof $reference_fasta $sorted_bam

echo "Workflow completed."

