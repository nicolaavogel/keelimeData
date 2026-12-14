#!/bin/bash
# Combine the dwarf birch damage-profile runs into OUT_DIR/extra_dmg (read by postprocess.sh when RUN_DIR points to
# a run whose extra/ links here, as results/final_damage_profiles):
#   SPAdes/endoCaller scores + endoCaller tree  <- OUT_DIR/extra
#   simulated birch keelime (MissingSeq)        <- OUT_DIR/extra_dmg_dhigh   (dhigh profiles = simulation profile)
#   Kap Koebenhavn trees empKs/n/r              <- OUT_DIR/extra_dmg_kapk    (Kap K mastodon profiles, same samples)
# Usage: combine_birch_dmg.sh OUT_DIR
set -euo pipefail
O=$(cd "${1:?usage: combine_birch_dmg.sh OUT_DIR}" && pwd); M=$O/extra_dmg; mkdir -p "$M/trees" "$M/kee"
{ grep -v '^keelime_' "$O/extra/scores.tsv"; grep '^keelime_' "$O/extra_dmg_dhigh/scores.tsv"; } > "$M/scores.tsv"
cp "$O/extra/samples.txt" "$M/"
cp "$O"/extra_dmg_kapk/trees/RAxML_{bestTree,info}.empK{strict,normal,reckless} "$M/trees/"
cp "$O"/extra/trees/RAxML_{bestTree,info}.empKendo "$M/trees/"
cp "$O"/extra_dmg_dhigh/kee/kee*Consensus.fa "$O"/extra_dmg_kapk/kee/keeB[123]*Consensus.fa "$M/kee/"
echo "combined: $M"
