#!/usr/bin/env bash
set -euo pipefail

# --- CONFIGURATION ---
INPUT_DIR="/projects/wintherpedersen/people/bfj994/keelime/data"
REFERENCE_FASTA="PB.fa"   # <-- CHANGE THIS
SCRIPT="./makeCons.sh"
LOGFILE="makeCons_failures.log"

# Clear or create the failure log
> "$LOGFILE"

echo "[$(date)] Starting consensus generation..."

for FILEPATH in "$INPUT_DIR"/*.fq.gz; do
  FILENAME=$(basename "$FILEPATH")
  BASENAME="${FILENAME%.fq.gz}"
  OUTPUT_BAM="${BASENAME}.bam"
  OUTPUT_PREFIX="${BASENAME}_cons"

  echo "[$(date)] Processing $FILENAME -> $OUTPUT_PREFIX"

  if ! $SCRIPT "$FILEPATH" "$OUTPUT_BAM" "$REFERENCE_FASTA" "$OUTPUT_PREFIX"; then
    echo "[$(date)] ERROR processing $FILENAME" | tee -a "$LOGFILE"
    continue
  fi
done

echo "[$(date)] All fastq files processed (check $LOGFILE for any failures)."
