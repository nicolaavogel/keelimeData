#!/bin/bash
# The parts of the benchmark that are not the mitochondrial keelime runs (run_keelime.sh):
#   1. SPAdes (-k 21) + QUAST ("Total aligned length") on every simulated sample
#   2. endoCaller (bwa aln -> bam2prof -double -> endoCaller) on every simulated sample + empirical dwarf birch
#   3. keelime on dwarf birch (chloroplast): simulated (Betula_wo, -p B. pubescens) and empirical B1-B3
#      (Betula, -p B. nana), -M <db>.rec (k17/w8, as in the original chloroplast runs), -uR, 3 modes
#   4. dwarf birch trees: Betulaceae panel + Morella outgroup + B1-B3 -> mafft -> RAxML GTRCATX -p 76 -o NC_050831.1
#   5. scores -> OUT/extra/scores.tsv (postprocess.sh picks up OUT/extra/ and replaces the matching rows)
# Protocol of the original analysis (original_scripts/, sim/Betula scripts); the published SPAdes and endoCaller values
# were reproduced with it (e.g. PBNone 5000 reads: SPAdes 16306, endoCaller 16567). The original used SPAdes 4.2.0 with
# mixed k (-k 21,33 for MissingSeq 5k-10k reads); this script uses -k 21 for all samples.
#
# Usage: [VGAN=...] [SPADES="python spades.py"] [QUAST_PATH=dir] [ENDOCALLER=...] [BAM2PROF=...] [J=8] \
#        scripts/run_other_tools.sh OUT_DIR [stage ...]     stages: tools keelime trees score (default: all)
# Dwarf birch with damage profiles (results/final_damage_profiles): rerun only the keelime stages into another
# folder, with KEE_ARGS passed to keelime and KEE_SET = all|sim|emp, then combine them (scripts/combine_birch_dmg.sh):
#   EXTRA_NAME=extra_dmg_dhigh KEE_SET=sim KEE_ARGS="--deam5p data/damage_profiles/dhigh5p.prof --deam3p data/damage_profiles/dhigh3p.prof" \
#     scripts/run_other_tools.sh OUT_DIR keelime score
#   EXTRA_NAME=extra_dmg_kapk KEE_SET=emp KEE_ARGS="--deam5p data/damage_profiles/kapk_mastodon_5p.prof --deam3p data/damage_profiles/kapk_mastodon_3p.prof" \
#     scripts/run_other_tools.sh OUT_DIR keelime trees
# (SPAdes/endoCaller results are taken from OUT_DIR/extra, so run the default first.)
# Needs bwa, samtools, mafft, raxmlHPC-PTHREADS, python3 on PATH; databases Betula + Betula_wo in KEELIME_DIR.
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/config.sh"
OUT=${1:?usage: run_other_tools.sh OUT_DIR [stage ...]}; shift; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
X=$OUT/${EXTRA_NAME:-extra}; mkdir -p "$X"/{refs,spades,quast,kee,trees,logs}
KEE_ARGS=${KEE_ARGS:-}; KEE_SET=${KEE_SET:-all}
if [ "$X" != "$OUT/extra" ]; then   # keelime-only rerun: reuse the SPAdes/endoCaller results of OUT_DIR/extra
  for d in score endo; do [ -e "$X/$d" ] || ln -s "$OUT/extra/$d" "$X/$d"; done
else mkdir -p "$X"/{endo,score}; fi
SPADES=${SPADES:-spades.py}            # e.g. "/path/env/bin/python /path/env/bin/spades.py" (SPAdes 4.2.0)
QUAST_PATH=${QUAST_PATH:-}             # bin dir of the QUAST env, put first on PATH when QUAST runs (QUAST 5.3.0)
ENDOCALLER=${ENDOCALLER:-endoCaller}   # schmutzi endoCaller
BAM2PROF=${BAM2PROF:-bam2prof}
J=${J:-8}
REFS=$BASE/data/refs; PANEL=$BASE/data/tree_panel
ESIM=$SCRIPTS/editDist_sim.py; EMIS=$SCRIPTS/editDist_misExp.py; ROT=$SCRIPTS/rotate_by_substring.py
export KEE_ARGS X VGAN SPADES QUAST_PATH ENDOCALLER BAM2PROF KEELIME_DIR SCRIPTS ROT EMIS PANEL
ST=$X/STATUS.txt; status(){ echo "[$(date '+%F %T')] $*" >> "$ST"; }

# ---- sample table: id|reads|endoCaller reference|truth|editDist --------------------------------------------------
S=$X/samples.txt; : > "$S"
add(){ grep -q "^$1|" "$S" || echo "$1|$READS/$1.fq.gz|$2|$TRUTH/$3|$4" >> "$S"; }
for a in 10k 100k 500k 1mya 3mya 5mya 10mya 20mya 50mya; do for n in 500 5000 25000; do add PB${a}High_fin_$n PB.fa PB$a.fa "$ESIM"; done; done
for n in 500 5000 25000; do add PBNone_fin_$n PB.fa PB.fa "$ESIM"; done
for d in None High; do for n in 1000 5000 10000 25000 50000 75000 100000; do add PB${d}_fin_$n PB.fa PB.fa "$ESIM"; done; done
for n in 1000 2500 5000 7500 10000; do
  add Marmota_baibacinaHigh_fin_$n marmotaHim.fa Marmota_baibacina.fa "$EMIS"
  add MammutAmerHigh_fin_$n        MA.fa         MammutAmer.fa        "$EMIS"
  add CaveBearHigh_fin_$n          BB.fa         CaveBear.fa          "$EMIS"
done
for n in 9635 24265 48887 73153 97775; do add Betula_nanaHigh_fin_$n BP.fa Betula_nana_kee.fa "$EMIS"; done

# references copied into OUT (bwa/samtools write their indexes next to the fasta)
for f in "$REFS"/*.fa; do
  [ -s "$X/refs/$(basename "$f").bwt" ] || { cp "$f" "$X/refs/"; bwa index "$X/refs/$(basename "$f")" 2>/dev/null; samtools faidx "$X/refs/$(basename "$f")"; }
done

score_cons(){ # truth consensus editDist workdir -> Correct Matches (NA without consensus)
  local t=$1 c=$2 ed=$3 w=$4; mkdir -p "$w"
  [ -s "$c" ] || { echo NA; return; }
  cat "$t" "$c" | gzip > "$w/withRef.fa.gz"
  python3 -I "$ROT" "$w/withRef.fa.gz" "$w/rot.fa.gz" > "$w/rot.log" 2>&1
  gunzip -fc "$w/rot.fa.gz" > "$w/rot.fa"; mafft --auto --quiet "$w/rot.fa" > "$w/aligned.fa" 2> "$w/mafft.log"
  python3 -I "$ed" "$w/aligned.fa" 0 "$w/editDist.txt" > /dev/null 2>&1
  awk '/^Correct Matches/{c=$3} END{print (c==""?"NA":c)}' "$w/editDist.txt"
}
endo_run(){ # id reads reference workdir -> <workdir>/<id>Cons.fa (makeCons.sh / mapBWA.sh of the original analysis)
  local id=$1 fq=$2 rf=$3 e=$4; mkdir -p "$e"
  bwa aln -l 1024 -n 0.02 -o 2 -t 4 "$rf" "$fq" 2> "$e/bwa.log" | bwa samse "$rf" - "$fq" 2>> "$e/bwa.log" \
    | samtools view -F 4 -q 25 -@ 4 -u - | samtools sort -@ 4 -o "$e/$id.sort.bam" 2>> "$e/bwa.log"
  samtools index "$e/$id.sort.bam"
  $BAM2PROF -double -5p "$e/${id}_5p.prof" -3p "$e/${id}_3p.prof" "$e/$id.sort.bam" > "$e/bam2prof.log" 2>&1
  ( cd "$e" && $ENDOCALLER -seq "${id}Cons.fa" -log "$id.log" -name "${id}one" -deam5p "${id}_5p.prof" \
      -deam3p "${id}_3p.prof" "$rf" "$id.sort.bam" > endoCaller.out 2> endoCaller.err )
}
tools_one(){
  IFS='|' read -r id fq ref truth ed <<< "$1"
  if [ ! -s "$X/score/$id.spades" ]; then
    rm -rf "$X/spades/$id"
    $SPADES -s "$fq" -o "$X/spades/$id" -k 21 -t 4 > "$X/logs/$id.spades.log" 2>&1
    v=0
    if [ -s "$X/spades/$id/contigs.fasta" ]; then
      PATH=${QUAST_PATH:+$QUAST_PATH:}$PATH quast.py -o "$X/quast/$id" -r "$truth" --threads 4 --fragmented --min-identity 89.99 \
          "$X/spades/$id/contigs.fasta" > "$X/logs/$id.quast.log" 2>&1
      v=$(awk -F'\t' '$1=="Total aligned length"{print $2}' "$X/quast/$id/report.tsv" 2>/dev/null); v=${v:-0}
    fi
    rm -rf "$X/spades/$id/K21" "$X/spades/$id/tmp" "$X/spades/$id/corrected" "$X/spades/$id/misc"
    echo "$v" > "$X/score/$id.spades"   # 0 = no contigs or nothing aligned (as in the published sheets)
  fi
  if [ ! -s "$X/score/$id.endo" ]; then
    endo_run "$id" "$fq" "$X/refs/$ref" "$X/endo/$id"
    v=$(score_cons "$truth" "$X/endo/$id/${id}Cons.fa" "$ed" "$X/endo/$id/score"); [ "$v" = NA ] && v=0
    echo "$v" > "$X/score/$id.endo"
  fi
  echo "$id spades=$(cat "$X/score/$id.spades") endo=$(cat "$X/score/$id.endo")"
}
kee_one(){
  IFS='|' read -r op db pth fq mode <<< "$1"
  w=$X/kee/work/$op; mkdir -p "$w" "$X/kee/log"
  for f in "$KEELIME_DIR"/$db.* "$KEELIME_DIR"/keelime_db.clade; do ln -sfn "$f" "$w/"; done
  python3 "$SCRIPTS/timecmd.py" "$X/kee/log/$op.time" "$VGAN" keelime -fq1 "$fq" --keelime_dir "$w/" --dbprefix "$db" \
      -o "$X/kee/$op" -t 4 -z "$w/" -M "$db.rec" -p "$pth" --mode "$mode" -uR $KEE_ARGS > "$X/kee/log/$op.out" 2> "$X/kee/log/$op.err"; rc=$?
  [ -f "$X/kee/${op}Consensus.fa.gz" ] && gunzip -f "$X/kee/${op}Consensus.fa.gz"
  rm -rf "$w"; echo "$op rc=$rc"
}
tree_one(){ # name consensus_B1 consensus_B2 consensus_B3
  x=$1; shift; f=$X/trees/$x.fa
  # Panel = Betula_fam_aligned.fa with gaps removed: all genomes rotated to a common start, names with underscores.
  # Each consensus is rotated to that start too (rotate_to_panel.py, anchored on the panel's B. nana): the keelime -uR
  # consensus starts at the B. nana path start instead, and unrotated it aligns badly (~0.1 artefactual stem branch;
  # the original analysis also used rotated tree inputs).
  { cat "$PANEL/Betula_fam_rotated.fa" "$PANEL/outgroup_B.fa"
    i=0; for c in "$@"; do i=$((i+1))
      python3 "$SCRIPTS/rotate_to_panel.py" "$PANEL/Betula_fam_rotated.fa" NC_033978.1_Betula_nana_chloroplast_complete_genome "$c" "Kap_Koebenhavn_B$i" 2>> "$X/trees/$x.rotate.log"
    done; } > "$f"
  mafft --thread 8 "$f" > "$X/trees/$x.msa.fa" 2> "$X/trees/$x.mafft.log"
  ( cd "$X/trees" && rm -f RAxML_*."$x" && nice -n 19 raxmlHPC-PTHREADS -s "$x.msa.fa" -m GTRCATX -n "$x" -p 76 -T 8 -d -o NC_050831.1 > "$x.raxml.log" 2>&1 )
  echo "tree $x: $(ls "$X/trees/RAxML_bestTree.$x" 2>/dev/null || echo FAILED)"
}
export -f score_cons endo_run tools_one kee_one tree_one

STAGES=("${@:-tools keelime trees score}"); STAGES=(${STAGES[@]})
has(){ [[ " ${STAGES[*]} " == *" $1 "* ]]; }
status "started on $(hostname): ${STAGES[*]} ($(wc -l < "$S") samples)"
if has tools; then
  nice -n 19 "$PARALLEL_BIN" -j "$J" --joblog "$X/logs/tools.joblog" tools_one :::: "$S" > "$X/logs/tools.out" 2>&1
  for b in B1 B2 B3; do   # empirical dwarf birch for the endoCaller tree (cleaned reads, mapped to B. nana)
    [ -s "$X/endo/emp$b/endo${b}Cons.fa" ] || endo_run "endo$b" "$READS/${b}_unmapped.fastq.gz" "$X/refs/Betula_nana.fa" "$X/endo/emp$b"
  done
  status "SPAdes/QUAST + endoCaller: $(ls "$X"/score/*.spades | wc -l) + $(ls "$X"/score/*.endo | wc -l) samples"
fi
if has keelime; then
  [ -s "$KEELIME_DIR/Betula_wo.rec.min" ] && [ -s "$KEELIME_DIR/Betula.rec.min" ] || { status "no Betula DBs in $KEELIME_DIR (db/build_dbs.sh)"; exit 1; }
  { [ "$KEE_SET" != emp ] && for n in 9635:2_7 24265:6_8 48887:13_7 73153:20_5 97775:27_4; do for m in strict normal reckless; do
      echo "kee${n##*:}$m|Betula_wo|NC_039996.1_Betula_pubescens_chloroplast_complete_genome|$READS/Betula_nanaHigh_fin_${n%%:*}.fq.gz|$m"; done; done
    [ "$KEE_SET" != sim ] && for b in B1 B2 B3; do for m in strict normal reckless; do
      echo "kee$b$m|Betula|NC_033978.1_Betula_nana_chloroplast_complete_genome|$READS/${b}_unmapped.fastq.gz|$m"; done; done; } > "$X/kee/jobs.txt"
  nice -n 19 "$PARALLEL_BIN" -j 6 --joblog "$X/logs/kee.joblog" kee_one :::: "$X/kee/jobs.txt" > "$X/logs/kee.out" 2>&1
  status "keelime dwarf birch: $(grep -c 'rc=0' "$X/logs/kee.out") ok, $(grep -E -c 'rc=[1-9]' "$X/logs/kee.out") failed"
fi
if has trees; then
  { for m in strict normal reckless; do echo "empK$m $X/kee/keeB1${m}Consensus.fa $X/kee/keeB2${m}Consensus.fa $X/kee/keeB3${m}Consensus.fa"; done
    echo "empKendo $X/endo/empB1/endoB1Cons.fa $X/endo/empB2/endoB2Cons.fa $X/endo/empB3/endoB3Cons.fa"; } \
    | nice -n 19 "$PARALLEL_BIN" -j 4 --colsep ' ' tree_one {1} {2} {3} {4} > "$X/logs/trees.out" 2>&1
  status "trees: $(grep -c bestTree "$X/logs/trees.out")/4"
fi
if has score; then
  { echo -e "tool\tsample\tmode\tcorrect"
    while IFS='|' read -r id fq ref truth ed; do
      echo -e "SPAdes\t$id\t-\t$(cat "$X/score/$id.spades" 2>/dev/null || echo NA)"
      echo -e "endoCaller\t$id\t-\t$(cat "$X/score/$id.endo" 2>/dev/null || echo NA)"
    done < "$S"
    for n in 2_7 6_8 13_7 20_5 27_4; do for m in strict normal reckless; do
      echo -e "keelime_$m\tBetula_$n\t$m\t$(score_cons "$TRUTH/Betula_nana_kee.fa" "$X/kee/kee$n${m}Consensus.fa" "$EMIS" "$X/kee/score/$n$m")"
    done; done; } > "$X/scores.tsv"
  status "scores: $X/scores.tsv"
fi
status "finished"
