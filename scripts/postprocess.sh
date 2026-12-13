#!/bin/bash
# After run_keelime_v4.sh: score every consensus exactly as the original analysis did, rebuild the
# keelimeResults sheets with the new keelime numbers, rebuild the empirical trees on the 2026 panel, plot.
#   scoring  = true sequence + consensus -> rotate_by_substring.py -> mafft --auto -> editDist.py (baseline 0)
#              (sim/run_analysis.sh and sim/misExp/process.sh; reproduces the xlsx values exactly, checked on
#               PB10kHigh_fin_500 normal = 11498 and CaveBear 10000 normal = 16288)
#   sheets   = keelimeResults.xlsx with only the keelime_* rows replaced (SPAdes, endoCaller, dwarf birch kept)
#   trees    = 2026 panel (degapped) + new consensus "Consensus" -> mafft --auto -> RAxML GTRCATX --HKY85 -p 76
# Usage: postprocess.sh RUN_DIR   (the OUT directory of run_keelime.sh)
set -uo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/config.sh"
R=$(cd "${1:?usage: postprocess.sh RUN_DIR}" && pwd)
PAR=$PARALLEL_BIN
ROT=$SCRIPTS/rotate_by_substring.py
mkdir -p "$R/scores/work" "$R/trees" "$R/tables"

# ---- 1. scoring ---------------------------------------------------------------------------------------------
L=$R/scores/list.txt; : > "$L"   # exp|sample|mode|reads|consensus|truth|editDist
modes="strict normal reckless"
for a in 10k 100k 500k 1mya 3mya 5mya 10mya 20mya 50mya; do for n in 500 5000 25000; do for m in $modes; do
  echo "divergence|PB$a|$m|$n|$R/divergence/PB${a}High_fin_$n${m}Consensus.fa|$TRUTH/PB$a.fa|$SCRIPTS/editDist_sim.py" >> "$L"; done; done; done
for d in High None; do for n in 500 1000 5000 10000 25000 50000 75000 100000; do for m in $modes; do
  c=$R/downsample/PB${d}_fin_$n${m}Consensus.fa
  echo "downsample|PB$d|$m|$n|$c|$TRUTH/PB.fa|$SCRIPTS/editDist_sim.py" >> "$L"; done; done; done
declare -A TRUE=([Marmota_baibacina]=Marmota_baibacina.fa [MammutAmer]=MammutAmer.fa [CaveBear]=CaveBear.fa)
declare -A PREF=([Marmota_baibacina]=NC_018367.1_Marmota_himalayana_mitochondrion_complete_genome [MammutAmer]=NC_005129.2_Elephas_maximus_mitochondrion_complete_genome [CaveBear]=NC_003427.1_Ursus_arctos_mitochondrion_complete_genome)
declare -A MIS=([Marmota_baibacina]=keemarmex [MammutAmer]=keemisMasto [CaveBear]=keeUrsMis)
for s in Marmota_baibacina MammutAmer CaveBear; do for n in 1000 2500 5000 7500 10000; do
  for m in $modes; do echo "misModes|$s|$m|$n|$R/misModes/${PREF[$s]}_${s}High_fin_${n}_${m}Consensus.fa|$TRUTH/${TRUE[$s]}|$SCRIPTS/editDist_misExp.py" >> "$L"; done
  echo "misExp|$s|normal_uR_damage|$n|$R/misExp/${MIS[$s]}${n}Consensus.fa|$TRUTH/${TRUE[$s]}|$SCRIPTS/editDist_misExp.py" >> "$L"
done; done

score_one(){
  IFS='|' read -r e s m n c t ed <<< "$1"; w=$R/scores/work/$e.$s.$m.$n; mkdir -p "$w"
  if [ ! -s "$c" ]; then
    # keelime aborts with "No reads are mapped" when giraffe maps nothing (PB50mya): that is 0 correct bases
    lg=$(dirname "$c")/log/$(basename "$c" Consensus.fa).err
    if grep -q 'No reads are mapped' "$lg" 2>/dev/null; then echo -e "$e\t$s\t$m\t$n\t0\t0\t0\tno_reads_mapped"
    else echo -e "$e\t$s\t$m\t$n\tNA\tNA\tNA\tmissing_consensus"; fi
    return
  fi
  cat "$t" "$c" | gzip > "$w/withRef.fa.gz"
  python3 -I "$ROT" "$w/withRef.fa.gz" "$w/rot.fa.gz" > "$w/rot.log" 2>&1
  gunzip -fc "$w/rot.fa.gz" > "$w/rot.fa"; mafft --auto --quiet "$w/rot.fa" > "$w/aligned.fa" 2> "$w/mafft.log"
  python3 -I "$ed" "$w/aligned.fa" 0 "$w/editDist.txt" > /dev/null 2>&1
  awk -v e="$e" -v s="$s" -v m="$m" -v n="$n" '/^Insertions/{i=$2} /^Correct Matches/{c=$3} /^Mismatches/{x=$2}
      END{printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\tok\n", e, s, m, n, (c==""?"NA":c), (x==""?"NA":x), (i==""?"NA":i)}' "$w/editDist.txt"
}
export -f score_one; export R ROT
echo "[$(date +%T)] scoring $(wc -l < "$L") consensus sequences"
{ echo -e "experiment\tsample\tmode\treads\tcorrect\tmismatches\tinsertions\tstatus"
  nice -n 19 $PAR -j 16 score_one :::: "$L" | sort; } > "$R/scores/scores.tsv"
echo "  missing: $(grep -c missing_consensus "$R/scores/scores.tsv")"

# ---- 2. sheets (keelime rows replaced) ---------------------------------------------------------------------
python3 -I - "$R" "$BASE" <<'EOF'
import csv, sys, os
R = sys.argv[1]; S = f"{sys.argv[2]}/ref/xlsx_sheets"; T = f"{R}/tables"
sc = {}
for r in csv.DictReader(open(f"{R}/scores/scores.tsv"), delimiter="\t"):
    sc[(r["experiment"], r["sample"], r["mode"], r["reads"])] = r["correct"]
def rd(n): return [l.rstrip("\n").split("\t") for l in open(f"{S}/{n}.tsv")]
def wr(n, rows):
    with open(f"{T}/{n}.tsv", "w") as f: f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
tool_mode = {"keelime_strict": "strict", "keelime_normal": "normal", "keelime_reckless": "reckless"}
# Optional: SPAdes / endoCaller / dwarf birch keelime scores from run_other_tools.sh (extra/scores.tsv)
ex = {}
if os.path.exists(f"{R}/extra/scores.tsv"):
    for r in csv.DictReader(open(f"{R}/extra/scores.tsv"), delimiter="\t"):
        ex[(r["tool"], r["sample"])] = r["correct"]
def putx(row, i, key, sheet):
    if key in ex: log.write(f"{sheet}\t{key}\t{row[i]} -> {ex[key]}\n"); row[i] = ex[key]; return True
    return False
age = {"modern": None, "10 kya": "PB10k", "100 kya": "PB100k", "500 kya": "PB500k", "1 mya": "PB1mya", "3 mya": "PB3mya",
       "5 mya": "PB5mya", "10 mya": "PB10mya", "20 mya": "PB20mya", "50 mya": "PB50mya"}
log = open(f"{T}/replaced_rows.log", "w")
def put(row, i, key, sheet):
    v = sc.get(key, "NA"); log.write(f"{sheet}\t{key}\t{row[i]} -> {v}\n"); row[i] = v
# edDEndoLow: Tool, Age, reads, subst, correct ; "modern" = PBNone (matches the old numbers)
rows = rd("edDEndoLow")
for r in rows[1:]:
    if r[0] in tool_mode:
        a = r[1].strip()
        key = ("downsample", "PBNone", tool_mode[r[0]], r[2]) if a == "modern" else ("divergence", age[a], tool_mode[r[0]], r[2])
        put(r, 4, key, "edDEndoLow")
    elif r[0] in ("SPAdes", "endoCaller"):
        a = r[1].strip()
        putx(r, 4, (r[0], f"PBNone_fin_{r[2]}" if a == "modern" else f"{age[a]}High_fin_{r[2]}"), "edDEndoLow")
wr("edDEndoLow", rows)
# edDNovoLow: baseline, Tool, reads, coverage, damage, correct
rows = rd("edDNovoLow")
for r in rows[1:]:
    if r[1] in tool_mode:
        put(r, 5, ("downsample", "PBHigh" if r[4].startswith("High") else "PBNone", tool_mode[r[1]], r[2]), "edDNovoLow")
    elif r[1] in ("SPAdes", "endoCaller"):
        putx(r, 5, (r[1], f"PB{'High' if r[4].startswith('High') else 'None'}_fin_{r[2]}"), "edDNovoLow")
wr("edDNovoLow", rows)
# MissingSeq: Tool, Coverage, NoFrag, Correct, Miss, Organelle (+ an unnamed old column, blanked for replaced rows)
miss = {"Altai marmot": "Marmota_baibacina", "Cave bear": "CaveBear", "Mastodon": "MammutAmer"}
xmiss = {"Altai marmot": "Marmota_baibacinaHigh_fin_", "Cave bear": "CaveBearHigh_fin_", "Mastodon": "MammutAmerHigh_fin_",
         "Dwarf birch": "Betula_nanaHigh_fin_"}
xcov = {"~2,7X": "2_7", "~6,8X": "6_8", "~13,7X": "13_7", "~20,5X": "20_5", "~27,4X": "27_4"}
rows = rd("MissingSeq")
for r in rows[1:]:
    if r[0] in tool_mode and r[4] in miss:
        put(r, 3, ("misModes", miss[r[4]], tool_mode[r[0]], r[2]), "MissingSeq")
        for j in range(6, len(r)): r[j] = ""
    elif r[4] in xmiss and (r[0] in ("SPAdes", "endoCaller") or (r[0] in tool_mode and r[4] == "Dwarf birch")):
        key = (r[0], "Betula_" + xcov[r[1]]) if r[0] in tool_mode else (r[0], xmiss[r[4]] + r[2])
        if putx(r, 3, key, "MissingSeq"):
            for j in range(6, len(r)): r[j] = ""
wr("MissingSeq", rows)
# time_kee: PBHigh, normal mode; CPU (user+sys) minutes and max RSS GB from /usr/bin/time
rows = [["No of reads", "User time (min)", "Memory (GB)"]]
for n in [100000, 75000, 50000, 25000, 10000, 5000, 1000]:
    p = f"{R}/downsample/log/PBHigh_fin_{n}normal.time"
    if os.path.exists(p):
        e, u, s, m = open(p).read().split()[-4:]
        rows.append([n, (float(u) + float(s)) / 60, int(m) / 1e6])
    else:
        rows.append([n, "NA", "NA"])
wr("time_kee", rows)
print("sheets written to", T)
EOF

# ---- 3. empirical trees on the 2026 panel -----------------------------------------------------------------
for fam in Ursidae:B:empBear Anatidae:A:empGoose; do
  IFS=: read -r db L pre <<< "$fam"
  for m in strict:strict norm:norm reck:reck; do
    mo=${m%%:*}; c=$R/emp/${pre}${mo}Consensus.fa; x=emp$L$mo; [ "$mo" = norm ] || true
    [ -s "$c" ] || { echo "  tree $x: no consensus"; continue; }
    # RAxML rejects , : ( ) ; [ ] ' and spaces in names (2026 headers contain "mitochondrion,_complete_genome")
    { sed -e '/^>/!s/-//g' -e "/^>/s/[][,:();' ]//g" "$BASE/db/msa/$db.fa"; echo ">Consensus"; grep -v '^>' "$c"; } > "$R/trees/$x.fa"
    mafft --auto --thread 8 --quiet "$R/trees/$x.fa" > "$R/trees/${x}_aln.fa"
    ( cd "$R/trees" && rm -f RAxML_*."$x" && nice -n 19 raxmlHPC-PTHREADS -s "${x}_aln.fa" -m GTRCATX -n "$x" -p 76 -T 8 -d --HKY85 > "$x.raxml.log" 2>&1 )
    echo "  tree $x: $(ls "$R/trees/RAxML_bestTree.$x" 2>/dev/null || echo FAILED)"
  done
done
# dwarf birch trees from run_other_tools.sh, if present
ls "$R"/extra/trees/RAxML_bestTree.empK* > /dev/null 2>&1 && cp "$R"/extra/trees/RAxML_bestTree.empK* "$R/trees/"

# ---- 4. plots -------------------------------------------------------------------------------------------------
if command -v "$RSCRIPT" > /dev/null; then
  nice -n 19 "$RSCRIPT" "$SCRIPTS/plots.R" "$R" "$BASE/db/trees" > "$R/plots.log" 2>&1 && echo "  plots done" || echo "  plots FAILED (see $R/plots.log)"
else
  echo "  Rscript not found: run $RSCRIPT scripts/plots.R $R db/trees later"
fi
echo "[$(date +%T)] postprocess done"
