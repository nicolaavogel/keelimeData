#!/usr/bin/env bash
set -euo pipefail

# --- CONFIGURATION ---
VGAN="/projects/wintherpedersen/apps/vgan/bin/vgan"
INPUT_DIR="/projects/wintherpedersen/people/bfj994/keelime/data"
DBPREFIX="Ursidae"
REFSEQ="NC_003428.1_Ursus_maritimus_mitochondrion_complete_genome"
SENSFILE="Ursidae.sen"
PREFIXES=("PBNone" "PBHigh")

echo "[$(date)] Starting keelime batch..."

# Loop through all .fq.gz files in INPUT_DIR
for FILEPATH in "$INPUT_DIR"/*.fq.gz; do
  FILENAME=$(basename "$FILEPATH")

  # Check if filename starts with any of the allowed prefixes
  for PREFIX in "${PREFIXES[@]}"; do
    if [[ "$FILENAME" == "$PREFIX"* ]]; then
      BASENAME="${FILENAME%.fq.gz}"
      echo "[$(date)] Processing $FILENAME"

      for MODE in strict normal reckless; do
        OUTPUT="${BASENAME}${MODE}"
        echo "[$(date)]   Running mode: $MODE"
        "$VGAN" keelime -fq1 "$FILEPATH" --dbprefix "$DBPREFIX" -p "$REFSEQ" -o "$OUTPUT" -M "$SENSFILE" --mode "$MODE" -uR
      done

      echo "[$(date)] Done with $FILENAME"
      break  # No need to check other prefixes
    fi
  done
done

echo "[$(date)] All matching files processed."
