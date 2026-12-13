#!/bin/bash

# Define references and their corresponding keywords
declare -A ref_map=(
  ["Marmota_baibacina"]="Marmota_baibacina.fa"
  ["CaveBear"]="CaveBear.fa"
  ["MammutAmer"]="MammutAmer.fa"
)

# Loop through all files ending in Consensus.fa
for file in *Cons.fa; do
  match_found=0

  for keyword in "${!ref_map[@]}"; do
    if [[ "$file" == *"$keyword"* ]]; then
      ref="${ref_map[$keyword]}"
      match_found=1
      break
    fi
  done

  if [[ $match_found -eq 0 ]]; then
    echo "No matching reference found for $file. Skipping."
    continue
  fi

  # Build temporary file name
  base="${file%.fa}"
  combined="${base}_withRef.fa.gz"
  aligned="${base}_aligned.fa"
  output="${base}_editDist.txt"
  rotated="${base}_rot.fa.gz"
  rot="${base}_rot.fa"

  # Concatenate reference and consensus
  cat "$ref" "$file" | gzip > "$combined"
  
  python rotate_by_substring.py "$combined" "$rotated"

  gunzip "$rotated"
  rot="${rotated%.gz}"
  
  # Run MAFFT
  mafft --auto "$rot" > "$aligned"

  # Run editDist.py with reference index 0
  python editDist.py "$aligned" 0 "$output"

  echo "Processed: $file"
done

