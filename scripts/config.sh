# Shared settings for the keelime benchmark scripts (sourced, not run).
# Every tool path can be overridden with an environment variable of the same name.
BASE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

VGAN=${VGAN:-vgan}                    # vgan binary (keelime)
PARALLEL_BIN=${PARALLEL_BIN:-parallel}  # GNU parallel (not $PARALLEL: parallel reads that variable as its own options)
RSCRIPT=${RSCRIPT:-Rscript}           # R with ggplot2 dplyr tidyr stringr ape ggtree writexl
HARVEST=${HARVEST:-}                  # vgan/tools/soibeanHarvest.sh (only needed by db/build_dbs.sh)
# also needed on PATH: python3, mafft, raxmlHPC-PTHREADS (postprocess); vg (build_dbs)

KEELIME_DIR=${KEELIME_DIR:-$BASE/keelime_dir}   # databases built by db/build_dbs.sh (not in git)
READS=$BASE/data/reads
TRUTH=$BASE/data/truth
DP=${DP:-$BASE/data/damage_profiles}
SCRIPTS=$BASE/scripts
