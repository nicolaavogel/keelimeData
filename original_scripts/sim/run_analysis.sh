#!/bin/bash

CUSTOM_SCRIPT1="rotate_by_substring.py"
CUSTOM_SCRIPT2="editDist.py"

mkdir -p processed

for file in PB*consCons.fa PB*Consensus.fa; do
    [[ -f "$file" ]] || continue

	base=$(basename "$file")
	prefix=$(echo "$base" | sed -E 's/^(PB[0-9]+[a-z]*)(High)?_fin.*/\1/')
	pbfile="${prefix}.fa"

	# Override for special cases: PBHigh / PBNone
	if [[ "$base" == PBHigh* || "$base" == PBNone* ]]; then
	    pbfile="PB.fa"
	fi
    

    echo "Matching $file with $pbfile"

    if [[ ! -s "$pbfile" ]]; then
        echo "❌ Skipping: $pbfile is missing or empty for $base"
        continue
    fi
    if [[ ! -s "$file" ]]; then
        echo "❌ Skipping: $file is missing or empty"
        continue
    fi

    seqs1=$(grep -c '^>' "$pbfile")
    seqs2=$(grep -c '^>' "$file")
    if (( seqs1 < 1 || seqs2 < 1 )); then
        echo "⚠️ Skipping $base — one of the files has no sequences"
        continue
    fi

    combined_base="processed/${base%.fa}_combined.fa"
    combined_gz="${combined_base}.gz"

    # Combine and gzip immediately (your python expects gzipped input)
    cat "$pbfile" "$file" | gzip > "$combined_gz"

    # Run first custom python script: input gzipped, output gzipped
    processed1_gz="${combined_base}_processed1.fa.gz"
    python "$CUSTOM_SCRIPT1" "$combined_gz" "$processed1_gz"

    # MAFFT cannot take gzipped input, so decompress first
    processed1_fa="${combined_base}_processed1.fa"
    gunzip -c "$processed1_gz" > "$processed1_fa"

    # Run MAFFT on decompressed file, output uncompressed
    aligned_fa="${combined_base}_aligned.fa"
    mafft --auto "$processed1_fa" > "$aligned_fa"

    if [[ ! -s "$aligned_fa" ]]; then
        echo "⚠️ MAFFT output empty for $base — skipping final step"
        continue
    fi

   

    # Run second python script: input gzipped, output uncompressed or gzipped?
    final_res="${combined_base}_final.res"
    python "$CUSTOM_SCRIPT2" "$aligned_fa" 0 "$final_res"

    echo "✅ Finished: $file → $final_res"
done
