#!/bin/bash
#SBATCH --job-name=keelime_batch
#SBATCH --output=keelime_%A_%a.out
#SBATCH --error=keelime_%A_%a.err
#SBATCH --array=0-14%5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00

VGAN="/projects/wintherpedersen/apps/vgan/bin/vgan"
# Define an array of commands
COMMANDS=(
"$VGAN keelime -fq1 Marmota_baibacinaHigh_fin_7500.fq.gz --dbprefix Sciuridae_without -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex7500 -uR -M Xerinae.sen"
"$VGAN keelime -fq1 Marmota_baibacinaHigh_fin_2500.fq.gz --dbprefix Sciuridae_without -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex2500 -uR"
"$VGAN keelime -fq1 Marmota_baibacinaHigh_fin_5000.fq.gz --dbprefix Sciuridae_without -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex5000 -uR"
"$VGAN keelime -fq1 Marmota_baibacinaHigh_fin_1000.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex1000 -uR"
"$VGAN keelime -fq1 Marmota_baibacinaHigh_fin_10000.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex10000 -uR"
"$VGAN keelime -fq1 MammutAmerHigh_fin_1000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto1000 -uR"
"$VGAN keelime -fq1 MammutAmerHigh_fin_10000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto10000 -uR"
"$VGAN keelime -fq1 MammutAmerHigh_fin_5000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto5000 -uR"
"$VGAN keelime -fq1 MammutAmerHigh_fin_7500.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto7500 -uR"
"$VGAN keelime -fq1 MammutAmerHigh_fin_2500.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto2500 -uR"
"$VGAN keelime -fq1 CaveBearHigh_fin_7500.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis7500 -uR"
"$VGAN keelime -fq1 CaveBearHigh_fin_2500.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis2500 -uR"
"$VGAN keelime -fq1 CaveBearHigh_fin_10000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis10000 -uR"
"$VGAN keelime -fq1 CaveBearHigh_fin_1000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis1000 -uR"
"$VGAN keelime -fq1 CaveBearHigh_fin_5000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis5000 -uR"
)

# Run the command for the current array task
eval "${COMMANDS[$SLURM_ARRAY_TASK_ID]}"

# Unzip the resulting consensus file (if it exists)
OUTPUT_DIR=$(echo "${COMMANDS[$SLURM_ARRAY_TASK_ID]}" | grep -oP "-o \K\S+")
if [ -f "${OUTPUT_DIR}Consensus.fa.gz" ]; then
    gunzip "${OUTPUT_DIR}Consensus.fa.gz"
fi
