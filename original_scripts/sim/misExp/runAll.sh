#!/bin/bash

set -euo pipefail

VGAN=/projects/wintherpedersen/apps/vgan/bin/vgan

run_modes() {
    fq=$1
    db=$2
    prefix=$3
    for mode in strict normal reckless; do
        $VGAN keelime -fq1 "$fq" --dbprefix "$db" -p "$prefix" -o "${prefix}_$(basename "$fq" .fq.gz)_${mode}" --mode "$mode" -M "$db".sen
    done
}

# Marmota
for fq in Marmota_baibacinaHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
    run_modes "$fq" Sciuridae_without NC_018367.1_Marmota_himalayana_mitochondrion_complete_genome
done

# Mammut
for fq in MammutAmerHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
   run_modes "$fq" Elephantidae_without NC_005129.2_Elephas_maximus_mitochondrion_complete_genome
done

# Cave Bear
for fq in CaveBearHigh_fin_{1000,2500,5000,7500,10000}.fq.gz; do
    run_modes "$fq" Ursidae_without NC_003427.1_Ursus_arctos_mitochondrion_complete_genome
done

# Decompress all consensus output
gunzip -f *_Consensus.fa.gz || true
