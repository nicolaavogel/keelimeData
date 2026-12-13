#!/bin/bash
#SBATCH --job-name=prank_align
#SBATCH --output=logs/prank_%A_%a.out
#SBATCH --error=logs/prank_%A_%a.err
#SBATCH --array=0-29
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=30:00:00
#SBATCH --mem=2G

# Create output and log directories if they don't exist
mkdir -p logs

# Define sample names
FILES=(Cb1kn.fa Cb1kr.fa Cb1ks.fa \
       Cb2_5kn.fa Cb2_5kr.fa Cb2_5ks.fa \
       Cb5kn.fa Cb5kr.fa Cb5ks.fa \
       Cb7_5kn.fa Cb7_5kr.fa Cb7_5ks.fa \
       Cb10kn.fa Cb10kr.fa Cb10ks.fa)

# Get the current file
FILE=${FILES[$SLURM_ARRAY_TASK_ID]}
BASENAME=$(basename "$FILE" .fa)
PREFIX=${BASENAME:0:2}     # Cb
DEPTH=${BASENAME:2:-1}     # e.g. 10k or 2_5k
MODE=${BASENAME: -1}       # n, r, or s

# Convert to actual values used in filenames
case "$DEPTH" in
    1k) READS=1000 ;;
    2_5k) READS=2500 ;;
    5k) READS=5000 ;;
    7_5k) READS=7500 ;;
    10k) READS=10000 ;;
    *) echo "Unknown depth: $DEPTH"; exit 1 ;;
esac

case "$MODE" in
    n) MODE_NAME="normal" ;;
    r) MODE_NAME="reckless" ;;
    s) MODE_NAME="strict" ;;
    *) echo "Unknown mode: $MODE"; exit 1 ;;
esac

# Construct the filename pattern
CONSENSUS_FILE="NC_003427.1_Ursus_arctos_mitochondrion_complete_genome_CaveBearHigh_fin_${READS}_${MODE_NAME}Consensus.fa"

# Check if the consensus file exists
if [[ ! -f "$CONSENSUS_FILE" ]]; then
    echo "Consensus file not found: $CONSENSUS_FILE"
    exit 1
fi

# Concatenate Cb.fa and the appropriate consensus file into the working file
cat Cb.fa "$CONSENSUS_FILE" > "$FILE"

# Run PRANK
/home/ctools/prank-msa/src/prank -d=/dev/stdin -o="${BASENAME}_prank" -DNA < "$FILE"

python editDist.py "${BASENAME}_prank.best.fas" 0 "${BASENAME}.kee"
