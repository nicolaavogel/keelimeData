#!/bin/bash
#SBATCH --job-name=keelime_batch
#SBATCH --output=keelime_%A_%a.out
#SBATCH --error=keelime_%A_%a.err
#SBATCH --array=0-5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00

VGAN="/projects/wintherpedersen/apps/vgan/bin/vgan"

$VGAN keelime -fq1 Ursidae.fq.gz --dbprefix Ursidae -M Ursidae.sen -p NC_003426.1_Ursus_americanus_mitochondrion_complete_genome --mode normal -o empBearnorm 
$VGAN keelime -fq1 Ursidae.fq.gz --dbprefix Ursidae -M Ursidae.sen -p NC_003426.1_Ursus_americanus_mitochondrion_complete_genome --mode reckless -o empBearreck 
$VGAN keelime -fq1 Ursidae.fq.gz --dbprefix Ursidae -M Ursidae.sen -p NC_003426.1_Ursus_americanus_mitochondrion_complete_genome --mode strict -o empBearstrict 

$VGAN keelime -fq1 greenAnatidae.fq.gz --dbprefix Anatidae -M Anatidae.sen -p NC_007011.1_Branta_canadensis_mitochondrion_complete_genome --mode normal -o empGoosenorm 
$VGAN keelime -fq1 greenAnatidae.fq.gz --dbprefix Anatidae -M Anatidae.sen -p NC_007011.1_Branta_canadensis_mitochondrion_complete_genome --mode reckless -o empGoosereck 
$VGAN keelime -fq1 greenAnatidae.fq.gz --dbprefix Anatidae -M Anatidae.sen -p NC_007011.1_Branta_canadensis_mitochondrion_complete_genome --mode strict -o empGoosestrict 

