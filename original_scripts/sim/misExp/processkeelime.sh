#!/bin/bash

# Check if the correct number of arguments is provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <list_of_names_file>"
    exit 1
fi

# Get the list of names file from the arguments
names_file="$1"

# Path to the PB.fa file
pb_file="$2"

# Temporary file for concatenation
temp_combined="temp_combined.fa.gz"

# Loop through each name in the list of names file
while IFS= read -r name; do
    if [ -z "$name" ]; then
        continue
    fi

    # Check if the file exists
    input_file="./${name}.fa"
    if [ ! -f "$input_file" ]; then
        echo "File not found: $input_file"
        continue
    fi

    # Concatenate the current file with PB.fa
    cat "$pb_file" "$input_file" | gzip > "${name}_combined.fa.gz"

    # Run prank on the rotated output file
    zcat "${name}_combined.fa.gz" | /home/ctools/prank-msa/src/prank -d=/dev/stdin -o="${name}_prank" -DNA

    # Clean up temporary files if needed

done < "$names_file"
