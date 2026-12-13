#!/bin/bash

# Settings
INDEX="Betula_pendula.fa"
THREADS=20
READ_DIR="../data/Betula"
SAMPLES=("B1" "B2" "B3")

for SAMPLE in "${SAMPLES[@]}"; do
    READ_FILE="${READ_DIR}/${SAMPLE}_all_Betula_cleaned.fq.gz"
    OUTPUT_PREFIX="${SAMPLE}"

    echo "=== Processing $SAMPLE ==="

    # 1. Map reads
    echo "  Mapping reads..."
    bowtie2 --threads $THREADS -k 14 -x $INDEX -U "$READ_FILE" --no-unal --mm -t | \
        samtools view -bS - > "${OUTPUT_PREFIX}.clean.bam"

    # 2. Get mapped read names
    echo "  Extracting mapped read names..."
    samtools view -F 4 "${OUTPUT_PREFIX}.clean.bam" | cut -f1 | sort | uniq > "${OUTPUT_PREFIX}_mapped_ids.txt"

    # 3. Extract unmapped reads
    echo "  Extracting unmapped reads..."
    zcat "$READ_FILE" | paste - - - - | grep -v -F -f <(cut -f1 "${OUTPUT_PREFIX}_mapped_ids.txt" | sed 's/^/@/') | tr '\t' '\n' > "${OUTPUT_PREFIX}_unmapped.fastq"

    echo "  Done with $SAMPLE: ${OUTPUT_PREFIX}_unmapped.fastq"
done

echo "=== All samples processed ==="
