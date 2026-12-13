#!/bin/bash
# Full benchmark of one vgan build: all 192 keelime runs (k10/w3, -M <db>.sen, as published), then scoring,
# tables, trees and plots.
# Usage: [VGAN=path] [J=parallel_jobs] [DAMAGE=1] scripts/run_benchmark.sh NAME   -> runs/NAME/ (progress in STATUS.txt)
#   DAMAGE=1 also passes the high-damage profiles to the divergence / PBHigh downsample runs.
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/config.sh"
S=$BASE/runs/${1:?usage: run_benchmark.sh NAME}; ST=$S/STATUS.txt; mkdir -p "$S"
status(){ echo "[$(date '+%F %T')] $*" >> "$ST"; }
status "runs started on $(hostname) with $VGAN (DAMAGE=${DAMAGE:-0})"
MIN=sen OUT=$S bash "$SCRIPTS/run_keelime.sh" -j "${J:-8}" -t 4 > "$S/run_keelime.log" 2>&1
status "$(tail -1 "$S/run_keelime.log")"
bash "$SCRIPTS/postprocess.sh" "$S" > "$S/postprocess.log" 2>&1
status "postprocess done: $(grep -cE 'tree emp.*RAxML_bestTree' "$S/postprocess.log")/6 trees, $(grep -E 'plots (done|FAILED)' "$S/postprocess.log" | tr -d ' ')"
python3 "$SCRIPTS/compare_variants.py" "$S" > "$S/compare_to_original.tsv" && status "comparison: $S/compare_to_original.tsv"
