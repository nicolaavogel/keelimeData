# #!/bin/bash
#
# set -euo pipefail
#
# VGAN=/projects/wintherpedersen/apps/vgan/bin/vgan
# MAKECONS=makeCons.sh  # <-- Update this path
# SPADES=spades.py                # <-- Make sure spades.py is in PATH or give full path
#
# run_modes() {
#     fq=$1
#     db=$2
#     prefix=$3
#     for mode in strict normal reckless; do
#         $VGAN keelime -fq1 "$fq" --dbprefix "$db" -p "$prefix" -o "${prefix}_$(basename "$fq" .fq.gz)_${mode}" --mode "$mode" -M "$db".sen
#     done
# }
#
# run_spades() {
#     fq=$1
#     prefix=$2
#     outdir="${prefix}_$(basename "$fq" .fq.gz)_spades"
#     $SPADES -s "$fq" -o "$outdir"
# }
#
# run_makeCons() {
#     fq=$1
#     prefix=$2
#     ref=$3
#     outbase="${prefix}_$(basename "$fq" .fq.gz)_makeCons"
#     bash "$MAKECONS" "$fq" "${outbase}.fa" "$ref" "${outbase}_log.txt"
# }
#
# # Marmota
# for fq in ../../data/Marmota_baibacinaHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
#     #run_modes "$fq" Sciuridae_without NC_018367.1_Marmota_himalayana_mitochondrion_complete_genome
#     #run_spades "$fq" Marmota
#     run_makeCons "$fq" M marmotaHim.fa M
# done
#
# # Mammut
# for fq in ../../data/MammutAmerHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
#     #run_modes "$fq" Elephantidae_without NC_005129.2_Elephas_maximus_mitochondrion_complete_genome
#     #run_spades "$fq" Mammut
#     run_makeCons "$fq" M MA.fa M
# done
#
# # Cave Bear
# for fq in ../../data/CaveBearHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
#     #run_modes "$fq" Ursidae_without NC_003427.1_Ursus_arctos_mitochondrion_complete_genome
#     #run_spades "$fq" CaveBear
#     run_makeCons "$fq" B BB.fa B
# done
#
# # Decompress all consensus output
# #gunzip -f *_Consensus.fa.gz || true
#

#!/bin/bash

# Only stop on unset variables and failed pipes, not on command errors
set -uo pipefail

VGAN=/projects/wintherpedersen/apps/vgan/bin/vgan
MAKECONS=makeCons.sh    # <-- Update this path if needed
SPADES=spades.py         # <-- Ensure spades.py is in PATH or provide full path

log_error() {
    echo "[ERROR] $1" >&2
}

run_modes() {
    fq=$1
    db=$2
    prefix=$3
    for mode in strict normal reckless; do
        echo "Running vgan $mode for $fq"
        if ! "$VGAN" keelime -fq1 "$fq" --dbprefix "$db" -p "$prefix" -o "${prefix}_$(basename "$fq" .fq.gz)_${mode}" --mode "$mode" -M "$db".sen; then
            log_error "vgan ($mode) failed for $fq"
        fi
    done
}

run_spades() {
    fq=$1
    prefix=$2
    outdir="${prefix}_$(basename "$fq" .fq.gz)_spades"
    echo "Running SPAdes for $fq"
    if ! "$SPADES" -s "$fq" -o "$outdir"; then
        log_error "spades failed for $fq"
    fi
}

run_makeCons() {
    fq=$1
    prefix=$2
    ref=$3
    outbase="${prefix}_$(basename "$fq" .fq.gz)_makeCons"
    echo "Running makeCons for $fq"
    if ! bash "$MAKECONS" "$fq" "${outbase}.fa" "$ref" "${outbase}_log.txt"; then
        log_error "makeCons failed for $fq"
    fi
}

# Marmota
for fq in ../../data/Marmota_baibacinaHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
    run_makeCons "$fq" M marmotaHim.fa
done

# Mammut
for fq in ../../data/MammutAmerHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
    run_makeCons "$fq" M MA.fa
done

# Cave Bear
for fq in ../../data/CaveBearHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
    run_makeCons "$fq" B BB.fa
done

# Optionally decompress consensus output files
# gunzip -f *_Consensus.fa.gz || true
