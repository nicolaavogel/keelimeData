#!/bin/bash
#SBATCH --job-name=mapping_betula
#SBATCH --output=mapping_%j.out
#SBATCH --error=mapping_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=16G
#SBATCH --array=1-5

# Load necessary modules (if applicable)
# module load bwa samtools seqtk

# Define variables
SCRIPT="./getBnana.sh"
DATA_DIR="empdata"
REFERENCE="Betula_nana.fa"

# Sample list (must match SLURM array indices)
SAMPLES=("B1_all_Betula.fq.gz" "B2_all_Betula.fq.gz" "B3_all_Betula.fq.gz" "sample_campC_old.Betula.fq.gz" "sample_campC_young.Betula.fq.gz")

# Get sample based on SLURM_ARRAY_TASK_ID
FASTQ="${SAMPLES[$SLURM_ARRAY_TASK_ID - 1]}"
OUTPUT_BAM="${FASTQ%.fq.gz}.bam"
SUBSET_FASTQ="${FASTQ%.fq.gz}_subset.fq"

# Run mapping script
bash "$SCRIPT" "$DATA_DIR/$FASTQ" "$OUTPUT_BAM" "$REFERENCE" "$SUBSET_FASTQ"

echo "Job for $FASTQ completed!"
