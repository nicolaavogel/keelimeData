# keelime benchmark

Test data, run scripts, scoring, plotting and results for benchmarking **keelime** (the mitogenome
consensus/assembly module of [vgan](https://github.com/grenaud/vgan)) on simulated and empirical ancient DNA.

The experiments are those of the original keelime analysis (scripts in `original_scripts/`), rerun with
vgan v4 (vg 1.76) and databases built from the 2026 mitochondrial family alignments. The comparison tools
(SPAdes, endoCaller) and the dwarf birch (chloroplast) experiments were rerun as well, so every value in the
tables and figures comes from these runs.

## Layout

```
data/reads/            simulated read sets (mitochondrial + dwarf birch); the empirical reads are not included,
                       see data/EMPIRICAL_DATA.md for their source and extraction
data/truth/            true sequences the consensus sequences are scored against
data/refs/             mapping references for endoCaller (as in the original analysis)
data/tree_panel/       Betulaceae chloroplast panel (rotated to a common start) + Morella outgroup, dwarf birch trees
                       (the consensus sequences are rotated to the same start by scripts/rotate_to_panel.py)
data/damage_profiles/  damage profiles given to keelime with --deam5p/--deam3p: dhigh5p/3p (the simulation profile)
                       and kapk_mastodon_5p/3p (Kap København mastodon, used for the Kap København birch)
db/msa/                MSAs the keelime databases are built from (2026 mito families, Betula chloroplasts)
db/trees/              family trees of the databases (used for the supplementary tree plots)
db/build_dbs.sh        builds the keelime databases into keelime_dir/ (not in git, ~230 MB)
ref/                   original results (keelimeResults.xlsx and its sheets as tsv)
scripts/               run, scoring, table, tree and plotting scripts
results/               results of three benchmark runs (see below)
KEELIME_CHANGES.md     every keelime change since the published version (for the manuscript)
original_scripts/      scripts of the original analysis (absolute paths of the old servers, for reference),
                       incl. the read simulator (scripts/mitochondrialSimulator.py) and the empirical data extraction (emp_data/)
```

## Experiments (192 keelime runs)

| experiment | reads | database | reference (`-p`) | modes | result sheet |
|---|---|---|---|---|---|
| divergence | `PB<age>High_fin_{500,5000,25000}` (10 kya – 50 Mya diverged polar bear) | Ursidae | *U. maritimus* | strict/normal/reckless, `-uR` | edDEndoLow |
| downsample | `PB{High,None}_fin_{500..100000}` | Ursidae | *U. maritimus* | 3 modes, `-uR` | edDNovoLow, time_kee |
| misModes | marmot / mastodon / cave bear, 1000–10000 reads | `*_without` (species removed) | closest relative | 3 modes | MissingSeq |
| misExp | same reads | Xerinae / ProboscideaWOmasto / UrsidaeWOcave | closest relative | `-uR` + damage profiles | — |
| emp | empirical bear / goose reads | Ursidae / Anatidae | *U. americanus* / *B. canadensis* | 3 modes | trees |
| dwarf birch (sim.) | *B. nana* chloroplast, 2.7X–27.4X | Betula_wo (*B. nana* removed) | *B. pubescens* | 3 modes, `-uR` | MissingSeq |
| dwarf birch (emp.) | Kap København B1–B3 (cleaned reads) | Betula | *B. nana* | 3 modes, `-uR` | trees |

The mitochondrial runs map with the k10/w3 minimizers (`-M <db>.sen`), the chloroplast runs with k17/w8
(`-M <db>.rec`), as in the original analysis.

**Comparison tools** (`scripts/run_other_tools.sh`), on every simulated sample:
- SPAdes 4.2.0, `-k 21` (the original used `-k 21,33` for the MissingSeq 5k–10k read sets), scored with
  QUAST 5.3.0 "Total aligned length" (`--fragmented --min-identity 89.99`); 0 if nothing is assembled/aligned.
- endoCaller (schmutzi): `bwa aln -l 1024 -n 0.02 -o 2` → `samtools view -F4 -q25` → `bam2prof -double` →
  `endoCaller`, mapped to *U. maritimus* (divergence, downsample), the closest relative (MissingSeq) or
  *B. pubescens* (dwarf birch); scored like keelime.
- The published SPAdes and endoCaller values are reproduced (121 of 128 rows identical; the other 7 differ by
  1–44 bases, mostly from the uniform `-k 21`).

**Scoring** (as in the original analysis): true sequence + consensus → `rotate_by_substring.py` →
`mafft --auto` → `editDist_*.py`; the score is the number of correct bases ("Correct Matches").
The sheets of `ref/keelimeResults.xlsx` are rebuilt with the keelime, SPAdes and endoCaller rows replaced
by the new values.

## Results

Median difference in correct bases to the original results (`ref/keelimeResults.xlsx`),
and the number of rows at or above the original:

| sheet | mode | old code, k10/w3 | **final** | final + damage profiles |
|---|---|---|---|---|
| edDEndoLow (divergence) | strict | −41 (11/30) | **0 (15/30)** | +99 (28/30) |
| | normal | +29 (20/30) | **+72 (27/30)** | +101 (27/30) |
| | reckless | −24 (13/30) | **+24 (22/30)** | +42 (25/30) |
| edDNovoLow (downsample) | strict | −164 (1/14) | **−31 (6/14)** | +16 (8/14) |
| | normal | +24 (9/14) | **+42 (9/14)** | +44 (9/14) |
| | reckless | −27 (4/14) | **+2 (7/14)** | +12 (8/14) |
| MissingSeq, mitochondrial | strict | −419 (3/15) | **−138 (2/15)** | (same runs as final) |
| | normal | +202 (11/15) | **+308 (15/15)** | |
| | reckless | +59 (10/15) | **+156 (15/15)** | |
| MissingSeq, dwarf birch | strict | – | **−1875 (1/5)** | +1834 (5/5) |
| | normal | – | **+2048 (5/5)** | +2180 (5/5) |
| | reckless | – | **+1350 (5/5)** | +1262 (5/5) |

The dwarf birch rows were not rerun with the old code ("–"); its consensus is ~160 kb, so the differences
are larger in absolute numbers.

- `results/old_code_k10w3`: vgan v4 before the keelime changes.
- `results/final`: vgan v4 with the keelime changes in KEELIME_CHANGES.md (vgan branch `nicola_dev_check`, base commit 3e0b684;
  the code is in the vgan repository).
  CPU time for 100k reads 9.8 min (old code 12.9 min), memory 3.4 GB.
- `results/final_damage_profiles`: as final, but with damage profiles where the original analysis gave none:
  divergence and PBHigh downsample runs (`DAMAGE=1`) and the simulated dwarf birch get the high-damage profiles
  (dhigh, the profile they were simulated with); the Kap København birch trees use the damage profile of the
  Kap København mastodon (same site and samples). See `extra/README.txt` there and `scripts/combine_birch_dmg.sh`.
  With profiles, strict mode on the simulated birch goes from −1875 to +1834 (it masks damaged sites without them);
  the Kap København consensus sequences have about a third fewer N's and the trees place the samples the same way.
- The 3 failed runs in each set are the 50 Mya / 500 read samples: no read maps, keelime stops with
  "No reads are mapped" (scored as 0).

**Strict mode:** in the original results strict mode was effectively a majority call (the old final step
replaced every base with the majority base, undoing the masking). Strict now applies its 90% rule, so without
damage profiles it masks damaged C/T sites on high-damage reads. With the damage profiles it calls them
damage-aware (see `final_damage_profiles`).

Each result directory has `compare_to_original.tsv` (MissingSeq split into mitochondrial and dwarf birch rows), `scores/scores.tsv` (every consensus),
`tables/` (rebuilt sheets), `keelimeResults_vgan4.xlsx`, `plots/`, `trees/` (RAxML best trees + alignments)
and `consensus/` (all consensus sequences).

## Running it

Requirements: vgan (with keelime), GNU parallel, python3, mafft, raxmlHPC-PTHREADS, and R with
ggplot2, dplyr, tidyr, stringr, ape, ggtree, writexl (see `environment.yml`). Tool paths can be set with
the environment variables in `scripts/config.sh` (`VGAN`, `PARALLEL_BIN`, `RSCRIPT`, `HARVEST`, `KEELIME_DIR`).

```bash
# 1. build the databases (once) into keelime_dir/
HARVEST=/path/to/vgan/tools/soibeanHarvest.sh bash db/build_dbs.sh

# 2. full benchmark of one vgan build -> runs/mybuild/ (progress in runs/mybuild/STATUS.txt)
VGAN=/path/to/vgan J=8 bash scripts/run_benchmark.sh mybuild
DAMAGE=1 VGAN=/path/to/vgan bash scripts/run_benchmark.sh mybuild_damage   # + damage profiles

# 3. SPAdes, endoCaller and dwarf birch (keelime + trees) -> runs/mybuild/extra/, then rebuild the tables
VGAN=/path/to/vgan SPADES="/path/env/bin/python /path/env/bin/spades.py" QUAST_PATH=/path/env/bin \
  ENDOCALLER=/path/endoCaller BAM2PROF=/path/bam2prof bash scripts/run_other_tools.sh runs/mybuild
bash scripts/postprocess.sh runs/mybuild

# or step by step
MIN=sen OUT=runs/test bash scripts/run_keelime.sh -j 8 -t 4 divergence downsample
bash scripts/postprocess.sh runs/test
python3 scripts/compare_variants.py results/final runs/test | column -t
```

One run of 100k reads takes about 2–3 minutes with 4 threads; the full benchmark about 30 minutes with 8 parallel jobs.
