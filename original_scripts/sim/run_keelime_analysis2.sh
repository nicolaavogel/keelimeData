#!/usr/bin/env bash

# Exit on unset variables and pipe errors, but handle command errors ourselves
set -uo pipefail

# --- CONFIGURATION ---
VGAN="/projects/wintherpedersen/apps/vgan/bin/vgan"
INPUT_DIR="/projects/wintherpedersen/people/bfj994/keelime/data"
DBPREFIX="Ursidae"
REFSEQ="NC_003428.1_Ursus_maritimus_mitochondrion_complete_genome"
SENSFILE="Ursidae.sen"
LOGFILE="keelime_failures.log"

# Only use files with 25000, 5000, or 500 reads
READ_COUNTS=("25000" "5000" "500")

# Clear log file
> "$LOGFILE"

# --- MAIN LOOP ---
for COUNT in "${READ_COUNTS[@]}"; do
  for FILE in "$INPUT_DIR"/*fin_"$COUNT".fq.gz; do
    # Skip if no matching files
    [[ -e "$FILE" ]] || continue

    BASENAME=$(basename "$FILE" .fq.gz)
    echo "[$(date)] Processing $BASENAME (Read count: $COUNT)"

    for MODE in strict normal reckless; do
      OUTPUT="${BASENAME}${MODE}"
      echo "[$(date)]   Running mode: $MODE"
      
      if ! "$VGAN" keelime -fq1 "$FILE" --dbprefix "$DBPREFIX" -p "$REFSEQ" -o "$OUTPUT" -M "$SENSFILE" --mode "$MODE" -uR; then
        echo "[$(date)] ERROR: Failed $MODE mode on $FILE" | tee -a "$LOGFILE"
        continue
      fi
    done

    echo "[$(date)] Finished $BASENAME"
  done
done

echo "[$(date)] All files processed. Check $LOGFILE for any failures."
