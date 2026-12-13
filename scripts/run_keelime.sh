#!/bin/bash
# Run every keelime experiment of the keelime benchmark. Same samples, modes, references and flags as the
# original scripts (original_scripts/):
#   divergence  sim/run_keelime_analysis2.sh   PB<age>High_fin_{500,5000,25000}  Ursidae  -p U. maritimus  3 modes  -uR
#   downsample  sim/run_keelime_analysis3.sh   PB{High,None}_fin_*               Ursidae  -p U. maritimus  3 modes  -uR
#   misExp      sim/misExp/runMis{kee,Ursus,Masto}.sh  marmot/mastodon/cave bear x5  Xerinae/ProboscideaWOmasto/UrsidaeWOcave
#               -uR + dhigh damage profiles
#   misModes    sim/misExp/runAll.sh           same reads, *_without DBs, 3 modes
#   emp         emp/run_emp_animals.sh         Ursidae.fq / greenAnatidae.fq, 3 modes
# Each job gets its own directory of symlinks to the DB, because vgan deletes giraffe's <db>.*shortread.* cache
# before every run and parallel jobs on one DB would otherwise delete each other's caches.
#
# Usage: [OUT=dir] [MIN=sen] [DAMAGE=1] [VGAN=path] run_keelime.sh [-j parallel_jobs] [-t threads_per_job] [experiment ...]
#   default experiments: all five; default OUT: runs/default
#   MIN=sen|rec|con  map with -M <db>.<MIN> (k10w3 / k17w8 / k20w10). The published results used MIN=sen.
#                    Unset = <db>.min (k20/w10).
#   DAMAGE=1         also give the high-damage profiles (dhigh5p/3p) to the divergence and PBHigh downsample runs
#                    (extra experiment; the original runs had no profiles there).
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/config.sh"
J=6; T=4
MIN=${MIN:-}; OUT=${OUT:-$BASE/runs/default}; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
while getopts "j:t:" o; do case $o in j) J=$OPTARG;; t) T=$OPTARG;; *) exit 1;; esac; done; shift $((OPTIND-1))
EXPS=("${@:-divergence downsample misExp misModes emp}"); EXPS=(${EXPS[@]})
[ -s "$KEELIME_DIR/keelime_db.clade" ] || { echo "no databases in $KEELIME_DIR: run db/build_dbs.sh first (or set KEELIME_DIR)"; exit 1; }
PB=NC_003428.1_Ursus_maritimus_mitochondrion_complete_genome
MARM=NC_018367.1_Marmota_himalayana_mitochondrion_complete_genome
ELE=NC_005129.2_Elephas_maximus_mitochondrion_complete_genome
ARC=NC_003427.1_Ursus_arctos_mitochondrion_complete_genome
AME=NC_003426.1_Ursus_americanus_mitochondrion_complete_genome
BRA=NC_007011.1_Branta_canadensis_mitochondrion_complete_genome
DAM="--deam5p $DP/dhigh5p.prof --deam3p $DP/dhigh3p.prof"
XD=""; [ "${DAMAGE:-0}" = 1 ] && XD=$DAM   # extra damage profiles for divergence / PBHigh downsample

JOBS=$OUT/jobs.txt; : > "$JOBS"
job(){ echo "$1|$2|$3|$4|$5" >> "$JOBS"; }   # outdir|outprefix|db|fq|extra args
for e in "${EXPS[@]}"; do case $e in
divergence)
  for n in 25000 5000 500; do for fq in $READS/PB*High_fin_$n.fq.gz; do b=$(basename $fq .fq.gz)
    [[ $b == PBHigh_* ]] && continue
    for m in strict normal reckless; do job divergence "$b$m" Ursidae "$fq" "-p $PB --mode $m -uR $XD"; done; done; done ;;
downsample)
  for fq in $READS/PBHigh_fin_*.fq.gz $READS/PBNone_fin_*.fq.gz; do b=$(basename $fq .fq.gz)
    xd=""; [[ $b == PBHigh_* ]] && xd=$XD
    for m in strict normal reckless; do job downsample "$b$m" Ursidae "$fq" "-p $PB --mode $m -uR $xd"; done; done ;;
misExp)
  for n in 1000 2500 5000 7500 10000; do
    job misExp keemarmex$n   Xerinae            $READS/Marmota_baibacinaHigh_fin_$n.fq.gz "-p $MARM -uR $DAM"
    job misExp keemisMasto$n ProboscideaWOmasto $READS/MammutAmerHigh_fin_$n.fq.gz        "-p $ELE -uR $DAM"
    job misExp keeUrsMis$n   UrsidaeWOcave      $READS/CaveBearHigh_fin_$n.fq.gz          "-p $ARC -uR $DAM"
  done ;;
misModes)
  for n in 1000 2500 5000 7500 10000; do for m in strict normal reckless; do
    job misModes ${MARM}_Marmota_baibacinaHigh_fin_${n}_$m Sciuridae_without    $READS/Marmota_baibacinaHigh_fin_$n.fq.gz "-p $MARM --mode $m"
    job misModes ${ELE}_MammutAmerHigh_fin_${n}_$m        Elephantidae_without $READS/MammutAmerHigh_fin_$n.fq.gz        "-p $ELE --mode $m"
    job misModes ${ARC}_CaveBearHigh_fin_${n}_$m          Ursidae_without      $READS/CaveBearHigh_fin_$n.fq.gz          "-p $ARC --mode $m"
  done; done ;;
emp)
  for m in norm:normal reck:reckless strict:strict; do
    job emp empBear${m%%:*}  Ursidae  $READS/Ursidae.fq.gz       "-p $AME --mode ${m##*:}"
    job emp empGoose${m%%:*} Anatidae $READS/greenAnatidae.fq.gz "-p $BRA --mode ${m##*:}"
  done ;;
*) echo "unknown experiment $e"; exit 1 ;;
esac; done
echo "[$(date '+%F %T')] $(wc -l < "$JOBS") keelime runs (${EXPS[*]}), $J parallel x $T threads, $VGAN"

run_one(){
  IFS='|' read -r od op db fq extra <<< "$1"
  mkdir -p "$OUT/$od/log" "$OUT/work/$od/$op"
  w=$OUT/work/$od/$op; for f in "$KEELIME_DIR"/$db.* "$KEELIME_DIR"/keelime_db.clade; do ln -sfn "$f" "$w/"; done
  s=$(date +%s)
  # wall seconds, user+sys CPU seconds, max RSS kB -> for the time_kee sheet
  timer "$OUT/$od/log/$op.time" "$VGAN" keelime -fq1 "$fq" --keelime_dir "$w/" --dbprefix "$db" -o "$OUT/$od/$op" -t "$T" -z "$w/" ${MIN:+-M $db.$MIN} $extra \
      > "$OUT/$od/log/$op.out" 2> "$OUT/$od/log/$op.err"; rc=$?
  [ -f "$OUT/$od/${op}Consensus.fa.gz" ] && gunzip -f "$OUT/$od/${op}Consensus.fa.gz"
  rm -rf "$w"
  echo "$od $op rc=$rc $(( $(date +%s)-s ))s"
}
# GNU time if the node has it, else timecmd.py (same output: wall user sys maxrss_kB)
timer(){ if [ -x /usr/bin/time ]; then /usr/bin/time -f "%e %U %S %M" -o "$@"; else python3 "$SCRIPTS/timecmd.py" "$@"; fi; }
export -f run_one timer; export OUT MIN VGAN T KEELIME_DIR SCRIPTS
nice -n 19 "$PARALLEL_BIN" -j "$J" --joblog "$OUT/joblog.txt" run_one :::: "$JOBS" | tee -a "$OUT/runs.log"
echo "[$(date '+%F %T')] done: $(grep -c 'rc=0' "$OUT/runs.log") ok, $(grep -vc 'rc=0' "$OUT/runs.log") failed"
