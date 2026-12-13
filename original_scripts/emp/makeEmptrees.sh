#!/bin/bash

# Define the list of specific FASTA files
fasta_files=(
    "empAreck.fa"
    "empAnorm.fa"
    "empAstrict.fa"
    "empBreck.fa"
    "empBstrict.fa"
    "empBnorm.fa"
)

# Loop through each specified FASTA file
for fasta in "${fasta_files[@]}"; do
    base=$(basename "$fasta" .fa)

    echo "Aligning $fasta with MAFFT..."
    mafft "$fasta" > "${base}_aln.fa"

    MSA_FILE="${base}_aln.fa"
    echo "Running RAxML on $MSA_FILE..."
    raxmlHPC-PTHREADS -s "$MSA_FILE" -m GTRCATX -n "${base}" -p 76 -T 20 -d --HKY85
done

