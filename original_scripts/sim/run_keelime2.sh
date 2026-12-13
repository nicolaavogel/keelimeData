#!/bin/bash
#SBATCH --job-name=prank_batch
#SBATCH --output=prank_batch_%j.out
#SBATCH --error=prank_batch_%j.err
#SBATCH --time=48:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4

names_file="runlist5"

while IFS= read -r name; do
    if [ -z "$name" ]; then
        continue
    fi

    input_file="./${name}.fa"

    # Extract prefix like PB1mya from PB1myaHigh_fin_25000Consensus
    pb_prefix=$(echo "$name" | grep -oE '^PB[0-9]+[a-z]+')

    pb_file="./${pb_prefix}.fa"

    echo "$pb_prefix"
    echo "$name"

    if [ ! -f "$input_file" ]; then
        echo "Missing file: $input_file"
        continue
    fi

    if [ ! -f "$pb_file" ]; then
        echo "Missing file: $pb_file"
        continue
    fi

    echo "Processing: $name (using $pb_file and $input_file)"

    # Concatenate and compress
    cat "$pb_file" "$input_file" | gzip > "${name}_combined.fa.gz"

    python rotate_by_substring.py "${name}_combined.fa.gz" "${name}_combined_rot.fa.gz"

    # Run PRANK
    zcat "${name}_combined_rot.fa.gz" | /home/ctools/prank-msa/src/prank -d=/dev/stdin -o="${name}_prank" -DNA

done < "$names_file"

