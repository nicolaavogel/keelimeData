#!/bin/bash

# Check if the correct number of arguments is provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <list_of_names_file> <specific_fa_files>"
    exit 1
fi

# Get the list of names file and specific FA files from the arguments
names_file="$1"
specific_fa_files="$2"

# Path to the rotation script
rotation_script="./rotate_by_substring.py"

# Temporary file for concatenation
temp_combined="temp_combined.fa"

# Loop through each name in the list of names file
# Open file descriptor 3 to read from specific_fa_files
exec 3<"$specific_fa_files"
while IFS= read -r name && IFS= read -r specific_fa <&3; do
    if [ -z "$name" ]; then
        continue
    fi

    # Check if the specific PB.fa file exists
    specific_pb_file="./${specific_fa}"
    if [ ! -f "$specific_pb_file" ]; then
        echo "Specific PB.fa file not found: $specific_pb_file"
        continue
    fi

    # Check if the corresponding input file exists
    input_file="./${name}.fa"
    echo "$input_file" 
    if [ ! -f "$input_file" ]; then
        echo "File not found: $input_file"
        continue
    fi

    # Concatenate the specific PB file with the corresponding input file
    cat "$specific_pb_file" "$input_file" > "$temp_combined"

    # Define output file for the rotation script
    rotated_output="${name}"

    # Apply the rotation script to the combined file
    python "$rotation_script" "$temp_combined" "$rotated_output" "AGTATTTAGCTGACT"

    # Run prank on the rotated output file
    /home/ctools/prank-msa/src/prank -d="${rotated_output}_rotated.fa" -o="${name}_prank" -DNA

    # Clean up temporary files if needed
    rm -f "$temp_combined"
done < "$names_file"

# Close file descriptor 3
exec 3<&-
