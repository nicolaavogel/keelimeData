#!/bin/bash
# Build the keelime databases (vg 1.76 formats) from the family MSAs in db/msa/.
# Each DB = tree + ancestral sequences + graph + giraffe indexes, built by vgan's tools/soibeanHarvest.sh
# (also writes the <db>.sen.min k10/w3 minimizers used by the benchmark).
# Betula.fa / Betula_wo.fa = the chloroplast MSAs of the original analysis (sim/Betula/Betula_aligned.fa, and the same
# without NC_033978.1 B. nana); the chloroplast runs use the <db>.rec (k17/w8) minimizers.
# Output: $KEELIME_DIR/<DB>.{og,gbwt,giraffe.gbz,dist,min,sen.min,...} + keelime_db.clade ; logs in db/logs/
#
# The MSAs in db/msa/ were made from the 2026 mito_db family alignments with db/subset_msa.py
# (removed sequences listed in db/msa/*.removed.txt), e.g.
#   subset_msa.py Ursidae_all2.realigned.fa msa/UrsidaeWOcave.fa --drop Ursus_spelaeus
#   subset_msa.py Sciuridae_all2.realigned.fa msa/Xerinae.fa --keep-lineage Xerinae Sciuridae_lineage.txt --drop Marmota_baibacina
#
# Usage: HARVEST=/path/to/vgan/tools/soibeanHarvest.sh [KEELIME_DIR=dir] [T=threads] db/build_dbs.sh
# Needs vg and the soibeanHarvest.sh dependencies (mafft, raxml, ...) on PATH.
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/../scripts/config.sh"
[ -n "$HARVEST" ] && [ -f "$HARVEST" ] || { echo "set HARVEST=/path/to/vgan/tools/soibeanHarvest.sh"; exit 1; }
MSA=$BASE/db/msa; LOG=$BASE/db/logs; T=${T:-8}
mkdir -p "$KEELIME_DIR" "$LOG"

: > "$KEELIME_DIR/keelime_db.clade.tmp"; id=0
for db in Ursidae Anatidae UrsidaeWOcave Xerinae ProboscideaWOmasto Ursidae_without Sciuridae_without Elephantidae_without Betula Betula_wo; do
  echo "[$(date +%T)] $db"
  nice -n 19 bash "$HARVEST" "$MSA/$db.fa" "$db" -o "$KEELIME_DIR" -t "$T" > "$LOG/$db.log" 2>&1 || { echo "  FAILED (see $LOG/$db.log)"; exit 1; }
  grep '^Checks' "$LOG/$db.log" || true
  # clade line: id name dist nPaths startNode endNode (each DB is its own graph; keelime looks the line up by name)
  read -r s e < <(vg stats -r "$KEELIME_DIR/$db.og" | awk '{split($2,a,":"); print a[1], a[2]}')
  np=$(vg paths -L -x "$KEELIME_DIR/$db.og" | wc -l)
  id=$((id+1)); echo "$id $db 0 $np $s $e" >> "$KEELIME_DIR/keelime_db.clade.tmp"
done
mv "$KEELIME_DIR/keelime_db.clade.tmp" "$KEELIME_DIR/keelime_db.clade"
echo "[$(date +%T)] all DBs built"; cat "$KEELIME_DIR/keelime_db.clade"
