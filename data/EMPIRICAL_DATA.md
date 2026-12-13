# Empirical data (not distributed in this repository)

The empirical reads are not included. To rerun the empirical experiments, recreate them as described below
and place them in `data/reads/` under the names the scripts expect (these names are in `.gitignore`).
The results of the empirical runs (consensus sequences, trees, plots) are in `results/`.

| file expected in `data/reads/` | content | used by |
|---|---|---|
| `Ursidae.fq.gz` | bear (Ursidae) mitochondrial reads | `emp` experiment, Ursidae DB, trees `empB*` |
| `greenAnatidae.fq.gz` | goose (Anatidae) mitochondrial reads, Kap København | `emp` experiment, Anatidae DB, trees `empA*` |
| `B1_unmapped.fastq.gz`, `B2_…`, `B3_…` | *Betula* chloroplast reads of Kap København samples B1–B3, nuclear reads removed | dwarf birch trees `empK*` (`scripts/run_other_tools.sh`) |

## Source

> TODO: sample names, publication and ENA/SRA accessions of the raw sequencing data (Kap København samples B1–B3,
> the Anatidae sample, and the bear sample), and how the per-taxon reads were assigned (e.g. euka / holi
> classification) — `Ursidae.fq.gz`, `greenAnatidae.fq.gz` and `B*_all_Betula.fq.gz` are the starting point below.

## Extraction

**Bear and goose.** The taxon-assigned reads (`Ursidae.fq.gz`, `greenAnatidae.fq.gz`) are used as they are.

**Kap København birch (B1–B3)**, scripts in `original_scripts/emp_data/`:
1. `get_simple.sh` + `getBnana.sh`: map `B{1,2,3}_all_Betula.fq.gz` to the *B. nana* chloroplast
   (NC_033978.1) with `bwa aln -l 1024 -n 0.02 -o 2`, keep mapped reads with `samtools view -F 4 -q 25`, and
   extract them from the fastq with `seqtk subseq` → `B*_all_Betula_cleaned.fq.gz`.
2. `get_Bpendula_genome.sh`: download the *B. pendula* nuclear genome (OZ260445.1–OZ260458.1) and build a
   bowtie2 index.
3. `run_clean.sh`: map the chloroplast reads to the *B. pendula* nuclear genome
   (`bowtie2 -k 14 --no-unal --mm`) and remove every read that maps → `B*_unmapped.fastq`
   (gzip to `data/reads/B*_unmapped.fastq.gz`).

Note: the original B3 tree was accidentally built from B2's reads; all results here use B3's own reads.
