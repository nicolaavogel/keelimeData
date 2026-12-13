#!/bin/bash
#SBATCH --job-name=prank_raxml
#SBATCH --output=prank_raxml_%j.out
#SBATCH --error=prank_raxml_%j.err
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=10

#module load prank
#module load raxml

fasta_files=(
    "empAreck.fa"
    "empAnorm.fa"
    "empAstrict.fa"
    "empBreck.fa"
    "empBstrict.fa"
    "empBnorm.fa"
)

for fasta in "${fasta_files[@]}"; do
    base=$(basename "$fasta" .fa)

    echo "Aligning $fasta with PRANK..."
    /home/ctools/prank-msa/src/prank -d="$fasta" -o="${base}_prank" -DNA

    MSA_FILE="${base}_prank.best.fas"
    echo "Running RAxML on $MSA_FILE..."
    raxmlHPC-PTHREADS -s "$MSA_FILE" -m GTRCATX -n "${base}" -p 76 -T 10 -d --HKY85

done
