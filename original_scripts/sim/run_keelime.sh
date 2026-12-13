#!/bin/bash
#SBATCH --job-name=prank_batch
#SBATCH --output=prank_batch_%j.out
#SBATCH --error=prank_batch_%j.err
#SBATCH --time=24:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4

# Get the list of names file from the arguments
names_file="runliststrict"
#names_file="reckliat"
# Path to the PB.fa file
pb_file="PB.fa"

# Loop through each name in the list of names file
while IFS= read -r name; do
    if [ -z "$name" ]; then
        continue
    fi

    input_file="./${name}.fa"
    if [ ! -f "$input_file" ]; then
        echo "File not found: $input_file"
        continue
    fi

    echo "Processing: $name"

    # Concatenate and compress
    cat "$pb_file" "$input_file" | gzip > "${name}_combined.fa.gz"

    # Run prank
    zcat "${name}_combined.fa.gz" | /home/ctools/prank-msa/src/prank -d=/dev/stdin -o="${name}_prank" -DNA

done < "$names_file"
