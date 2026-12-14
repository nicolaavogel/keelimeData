# keelime: changes since the published version

This document lists every change to keelime (vgan `src/assembly.cpp`, `src/assembly.h`, plus two small
changes in `src/vgan.cpp` and `src/readOG_Euka.h`) and to the benchmark protocol. It is written so the
manuscript's methods and results can be checked against it, claim by claim. Each item gives **where** (function),
**before**, **now**, and, where it was measured, the **effect**.

Code state:

| label | vgan state | results in this repo |
|---|---|---|
| published | the `vgan_dev` binary used for `ref/keelimeResults.xlsx` (2025) | `ref/` |
| old code | branch `nicola_dev_check`, commit 3e0b684 (contains layer 1 below) | `results/old_code_k10w3` |
| final | 3e0b684 + layer 2 below (vgan branch `nicola_dev_check`, vgan repository) | `results/final`, `results/final_damage_profiles` |

Layer 1 is summarised from its commit messages (5ff4c5c, 608db3e, both 2026-11-11). Layer 2 is described from the
patch itself. All numbers are numbers of correct bases (see "Scoring" in README.md).

---

## Layer 1: earlier fixes, already committed (commits 5ff4c5c, 608db3e)

These are part of both the "old code" and the "final" results.

**Shared with euka/soibean (5ff4c5c)**
- Graph sequence reconstruction (`reconstruct_graph_sequence_fixed`, `vgan_utils.h`): soft-clip detection; the
  offset of deletions (`-`) after insertions is correct.
- giraffe call (`map_giraffe_Euka.cpp`): passes `-t`; deletes stale giraffe `*.shortread.*` caches before mapping;
  errors if giraffe fails.
- Port to the new vg version (commit 65b2bff; scripts adjusted in 3e0b684).

**keelime (5ff4c5c)**
- Base-quality indexing skips deletion columns.
- The clade's node range is taken only from the matching line of the clade file.
- The graph re-indexing BFS always terminates.
- Consensus calls follow `--mode` and `-c`; ties give N; no `-` written to the FASTA.
- `mergeContigs` keeps the counts of both contigs in the overlap.
- Contig placement aligns each contig to the reference path.
- Fixed the case where a read is merged in front of the contig (read before contig).
- Fixed an inverted RY/plain choice: RY space with damage profiles, plain bases without.
- Option parsing errors on unknown/invalid options; new `--clade` and `--verbose`.
- Forked giraffe child is reaped with `waitpid` and the FIFO removed.
- 80-column FASTA with descriptive headers.
- Damage lookup on the reverse strand is correct.

**keelime (608db3e)**
- Per-position log-likelihood terms are summed over every read covering a position (before: single-read
  overwrites, flat log(0.2) rows at masked positions). `ProbabilityMatrix.tsv` = softmax of the summed terms.
- The damage step was transposed; now L[t] = Σ_m P(t→m) P(obs|m) (same form as TrailMix/soibean).
- New `--call-from counts|posterior` (default `counts`, so the FASTA is unchanged by default).

---

## Layer 2: this round (vgan branch `nicola_dev_check`)

### A. Bug fixes (wrong results)

**A1. Two contigs meeting in one shared node** (`tryMergeContigs`, case "single common node")
- Before: fixed windows were compared, and the comparison stopped at the first mismatch. The number of Ns
  between the contigs was computed in an unsigned type, so a "negative" gap became a merge with overlap 0. The
  shared bases were then written twice (duplicated sequence). Contigs without any anchor in the node were
  concatenated anyway (`canMerge = true, numN = 0`).
- Now: p = longest suffix of the left contig matching a prefix of the node; q = longest prefix of the right contig
  matching a suffix of the node (C↔T, G↔A, N and `-` tolerated). gap = node length − p − q.
  - gap ≥ 0: bridge with `gap` Ns.
  - gap < 0: the contigs overlap by −gap bases, and they are merged only if ≥ 90% of the compared overlap columns
    agree (`overlapAgrees`, damage tolerated).
  - No anchor on either side: no merge.
- An anchor must be ≥ 8 bases, or the whole node if it is shorter (`kMinAnchor = 8`), because a 1–2 base anchor
  matches by chance about half of the time.

**A2. Reversed merge direction** (`checkAndMergeContigs`)
- Before: when the better overlap was "end of j over start of i", the call `mergeContigs(contig_j, contig_i, …)`
  built i + j instead of j + i.
- Now: `mergeContigs(contig_i, contig_j, L, false)`, which builds j + i[L:].

**A3. Forced overlap from shared nodes** (`checkAndMergeContigs`, "forcing overlap due to common node IDs")
- Before: the overlap length was guessed by walking the shared nodes in **node-ID order**, and the contigs were
  merged without any sequence check.
- Now: shared nodes are ordered by **reference path order**. Overlap = j's bases in the first shared node + the
  lengths of the shared nodes in between + i's bases in the last shared node (one shared node: p + q − node
  length). The merge needs ≥ 80% agreement over the overlap (`overlapAgrees`). No anchor, no positive overlap, or
  a shared node not on the reference path → no merge.

**A4. Damage-tolerant (RY) copy of each contig out of sync** (`syncRY`; called in `mergeAllPaths`,
`mergeContigs`, `removeSubsetContigs`)
- Before: when columns of a contig were re-called, the RY copy kept the old bases, so later RY-space overlaps
  compared against stale sequence.
- Now: after every re-call, the RY copy is updated. A read-end column stays R/Y with the class of the new base;
  every other column takes the new base.

**A5. Contig end on the reference** (final placement in `run()`, `placeContigEnd`)
- Before: a contig's reference end was start + contig length. Inserted bases and soft-clipped read ends make a
  contig longer than its reference span, so the following contigs were shifted and the uncovered tail of the
  reference was padded from the FASTA length.
- Now: the end is placed like the start, by aligning the contig's last 32 bases near start + length (search
  window ± max(30, length/20), ≤ 20% mismatches; otherwise start + length). The tail is padded from the reference
  position reached.

**A6. Overlap with what is already in the consensus** (final placement in `run()`)
- Before: a contig that started before the reference position reached had its overlapping prefix dropped,
  including its reads, and the skipped length mixed reference coordinates with FASTA columns.
- Now: the skipped length is capped at what the previous contig wrote. The reads of the skipped part (or of a
  contig lying entirely inside the consensus) are added to the existing columns before the final call.

**A7. Node order for nodes off the reference path** (`nodeSequenceMap2` in `run()`)
- Before: the "order" of a node was its position on whichever path visited it last (arbitrary for nodes not on
  the reference).
- Now: reference-path nodes keep their reference order; a node only on other paths gets the order of the last
  reference node before it on that path.

**A8. Robustness**
- `run()`: the forked giraffe child exits with `_exit()` (not `exit()`, which ran the parent's atexit handlers and
  static destructors in the copy). If anything throws while the reads are read, the child is killed and reaped and
  the FIFO is removed (before, the child stayed blocked and the FIFO was left behind).
- No mapped reads: clean exit with code 1 and the message "No reads are mapped to <db> (after filtering); no
  consensus written" (before: uncaught exception, abort, exit code 134). This affects the 50 Mya / 500 read
  samples, which are scored as 0 correct bases.
- `--keelime_dir`: the default directory is resolved only when the option is not given (before, the run aborted
  when the default directory did not exist, even if `--keelime_dir` pointed elsewhere).
- `vgan.cpp`: errors thrown by keelime are printed as `[keelime] Error: …` with exit code 1.

### B. Changes to the method (better results)

**B1. `--mode` is applied only in the final consensus call** (`mergeContigs` → `callContigBase`)
- Before: when two contigs were merged, every column was re-called with the `--mode` rule, so normal and strict
  mode wrote Ns inside contigs. Later overlaps failed against those N columns, and strict mode fragmented into more
  contigs.
- Now: inside contigs, each column is the plain count majority (a tie or no coverage keeps the current base). The
  `--mode` threshold (reckless = unique majority, normal ≥ 65%, strict ≥ 90%) is applied once, in the final call.
- **Consequence for the manuscript:** in the published results, strict mode was effectively a majority call (the
  old final step replaced the masked bases by the majority, undoing the 90% rule). Strict now really applies the
  90% rule. Without damage profiles it therefore masks damaged C/T and G/A sites on high-damage reads.

**B2. Damage-aware consensus call** (only when `--deam5p/--deam3p` are given; `readLogTerms`, `addLogTerms`,
`callBaseFromSoftCounts`)
- Each read at a column adds the log-likelihood of its observation under each true state (A, C, G, T, gap), with
  damage and base quality (layer 1). It also adds **agreement counts**: the read agrees with state s if
  P(obs | s) ≥ 0.05 × max_s' P(obs | s'). A T at a read position with C→T damage therefore agrees with C and T; a T
  without damage only with T. Reads whose likelihood is the same for all states (N) add nothing.
- Call: the state with the highest posterior (flat prior). Reckless accepts it if it is unique; normal needs
  ≥ 65% and strict ≥ 90% of the reads at the column to agree with it. `-c` is checked on the read count.
- Without damage profiles the final call is unchanged: count-based, `callBaseFromCounts`.
- The FASTA header says `call_from=damage_aware_counts`.
- Effect (high-damage PBHigh, 5000 reads, strict): 16129 without profiles → 16620 with profiles. Published: 16585.

**B3. Damage window from the profiles** (`run()`, `damageWindow_`)
- Before: the first and last 5 bases of every read were treated as damage-prone (RY space, relaxed overlaps).
- Now: with profiles, the window = the number of explicit profile rows with a substitution frequency > 1%,
  bounded to 5–15. For the dhigh profiles this is 5, the same as before. Without profiles it stays 5.

**B4. Read-to-contig overlap check** (`mergeAllPaths` → `overlapConsistent`)
- Before: the first and last 5 overlap columns had to match in purine/pyrimidine class; every interior column had
  to match exactly. One deaminated base past position 5 rejected a correct overlap.
- Now: the end windows (damage window) still need the same R/Y class. The interior allows up to
  max(1, interior length / 10) transitions (C↔T, G↔A) or Ns; a transversion or gap mismatch still rejects.
- Ablation (normal mode, no profiles, PBHigh/PBNone 5000–100000 reads): identical results to the exact-interior
  rule. The relaxation matters only where interior damage occurs in overlaps.

**B5. Evidence of removed subset contigs is kept** (`removeSubsetContigs`, `uniqueExactPlacement`)
- Before: a contig contained in another contig was dropped together with its reads.
- Now: its counts and log terms are added to the containing contig at the offset where it aligns. The offset must
  be the unique best (exact base comparison, N/gap ignored) with ≤ max(1, 2% of length) mismatches; otherwise the
  evidence is not transferred. The touched columns are re-called (plain majority).
- A first version used the first damage-tolerant hit as offset, which put reads on wrong columns and **lowered**
  the scores (PBNone 5000–100000: −80 to −100 bases). With the unique exact placement it improves them, e.g. strict
  PBHigh 100000: 16131 without the transfer → 16671 with it; PBHigh 25000: 15983 → 16500.

**B6. Contig placement on a divergent reference** (`placeContig`, `placeWith`)
- Before: the start of each contig was placed with its first 32 bases (≤ 20% mismatches), otherwise at the start of
  its first path node.
- Now: first 32 bases at ≤ 20% mismatches; if that fails, first 100 bases at ≤ 30%; only then the node start.

**B7. Overlaps are computed once, in the right space** (`find_overlaps`, `mergeAllPaths`, `checkAndMergeContigs`)
- Before: overlaps were computed in RY space and on plain bases, and without profiles the RY result was thrown
  away. A pair of reads at equal graph depth was scored twice.
- Now: RY space with damage profiles, plain bases without; each pair once. Same overlap graph as before.

**B8. New read filters** (`run()`)
- `--min-len` (default 26; was hard-coded "> 25 bp"), `--min-mapq` (default 0; no filter before),
  `--min-identity` (default 0; was "identity ≠ 0"). The defaults keep the old behaviour; the benchmark uses the
  defaults.

### C. Speed (same output)

Each was checked to give identical output to the version before it.

- `get_overlap_length_and_score`: exact search with pruning. A start position is abandoned once
  score + 3 × (remaining columns) cannot beat the best score so far. When the read fits in the contig, starts near
  the contig end are tried first. Checked identical on 300,000 random cases.
- `initial_overlap`: candidate partners (first node at depth d … d+10) found by binary search on reads sorted by
  depth, instead of all pairs.
- `find_overlaps`: candidate pairs scored in parallel (OpenMP, `-t` threads). Edges are added in a fixed order, so
  the graph does not depend on the thread count.
- `isRYMatch`: no longer builds two strings per call. It runs for every column of every contig pair in
  `removeSubsetContigs` and was the largest cost of a run, found by profiling (gdb sampling).
- Graph loading skips the node × path matrix, which keelime never uses (`readPathHandleGraph(..., false)`);
  `readOG_Euka.h` moves instead of copying the graph.
- Dead code removed: per-mode merge blocks in `mergeContigs` (≈ 380 lines), `calculateMinOverlapLength`.
- Effect: 100k reads, PBHigh normal: 12.9 CPU-min (old code) → 9.8 CPU-min (final) in the full benchmark on a
  loaded node. Alone on the node a 100k run went from ~7–8 to ~2.6 min wall time. Memory unchanged (3.4 GB).

---

## Benchmark protocol (compared with the published analysis)

- vgan v4 with vg 1.76 instead of vgan_dev with the old vg.
- Databases rebuilt from the 2026 mitochondrial family MSAs (`db/msa`, `db/build_dbs.sh`); same database names and
  species removals as before (`*.removed.txt`).
- Mapping with k10/w3 minimizers (`-M <db>.sen`), as in the published runs. The new default k20/w10 maps fewer
  damaged short reads.
- Same samples, modes, references and flags as the original scripts (`original_scripts/`). Damage profiles are
  given only in the misExp runs, as before. `results/final_damage_profiles` additionally gives them to the
  divergence and PBHigh downsample runs. This is a new experiment, not part of the published protocol.
- Same scoring as before (rotate → mafft → editDist; "Correct Matches"). It was checked to reproduce published
  values exactly (PB10kHigh_fin_500 normal = 11498, CaveBear 10000 normal = 16288).
- Trees of the empirical samples rebuilt on the 2026 panel (mafft, RAxML GTRCATX --HKY85 -p 76).
- Dwarf birch (chloroplast) rerun as well: Betula databases rebuilt from the same chloroplast MSAs with the 2026
  pipeline (vg 1.76); simulated runs as before (Betula_wo, `-p` B. pubescens, `-M .rec`, `-uR`, 3 modes, scored
  against the rotated B. nana). Empirical trees from the cleaned Kap København reads (bwa to B. nana, nuclear
  B. pendula reads removed), database Betula, `-p` B. nana; panel = 67 Betulaceae chloroplasts rotated to a common
  start + Morella outgroup; each consensus rotated to the panel start (anchored on B. nana, as the original
  "_rotated" trees; unrotated it gives a ~0.1 artefactual stem branch), mafft, RAxML GTRCATX -p 76 -o NC_050831.1. **The original B3 tree used B2's reads**
  (a copy error in the job list); the rerun uses B3's own reads.
- SPAdes and endoCaller rerun on every simulated sample with the original protocol (SPAdes 4.2.0 + QUAST 5.3.0
  "Total aligned length"; endoCaller after bwa aln/bam2prof, same mapping references). One change: SPAdes uses
  `-k 21` for all samples (the original used `-k 21,33` for the MissingSeq 5k–10k read sets, and the published
  3 mya/5000-read value came from an earlier run). 121 of 128 published values are reproduced exactly, the other
  7 differ by 1–44 bases.

## Results (median difference to the published values; rows ≥ published)

| sheet | mode | old code | final | final + damage profiles |
|---|---|---|---|---|
| edDEndoLow | strict | −41 (11/30) | 0 (15/30) | +99 (28/30) |
| | normal | +29 (20/30) | +72 (27/30) | +101 (27/30) |
| | reckless | −24 (13/30) | +24 (22/30) | +42 (25/30) |
| edDNovoLow | strict | −164 (1/14) | −31 (6/14) | +16 (8/14) |
| | normal | +24 (9/14) | +42 (9/14) | +44 (9/14) |
| | reckless | −27 (4/14) | +2 (7/14) | +12 (8/14) |
| MissingSeq, mitochondrial | strict | −419 (3/15) | −138 (2/15) | (same runs as final) |
| | normal | +202 (11/15) | +308 (15/15) | |
| | reckless | +59 (10/15) | +156 (15/15) | |
| MissingSeq, dwarf birch | strict | not run | −1875 (1/5) | +1834 (5/5) |
| | normal | not run | +2048 (5/5) | +2180 (5/5) |
| | reckless | not run | +1350 (5/5) | +1262 (5/5) |

Dwarf birch with damage profiles: simulated runs with dhigh (the simulation profile); Kap København trees with the
damage profile of the Kap København mastodon (same site). Strict mode masks damaged sites without a profile, hence
its drop in "final"; with the profile it is above the published values at every coverage. The Kap København consensus
sequences have about a third fewer N's (e.g. B3 strict 7141 → 4238) and the sample placement in the trees is the same.

misExp (with damage profiles), mean correct bases: old code 15987, final 16067.

## Not changed / limitations (do not claim these)

- The mitogenome is still treated as linear: no circular handling of contigs across the end of the reference.
  The database graphs do carry the end→start edges.
- Pre-built giraffe zipcode/minimizer caches are not used: reloading them crashes this vg build.
- Contig data structures are unchanged (per-column hash maps).
- The ProbabilityMatrix posterior assumes one true base per column and is overconfident at mixed sites
  (documented in 608db3e).
- The 50 Mya / 500 read sample still yields no consensus: no read maps.
- The damage-aware call is used only when damage profiles are given. Strict mode without profiles on damaged
  reads now masks more sites than the published numbers suggest (see B1).

## Checklist for the manuscript

- [ ] Strict mode is described as a ≥ 90% rule that is applied (it was not effective in the published runs).
- [ ] The mode thresholds are applied once, in the final call, not during contig merging.
- [ ] Damage-aware calling is described for runs with damage profiles (agreement counts, posterior argmax).
- [ ] The damage window comes from the profiles (5–15 bases, > 1% substitution frequency).
- [ ] Contig merging in shared nodes: anchors ≥ 8 bases, N bridge or overlap check (≥ 90%; forced overlaps ≥ 80%).
- [ ] Contained (subset) contigs contribute their reads (unique placement).
- [ ] The read overlap check tolerates a few interior transitions.
- [ ] Database versions (2026 MSAs), vg 1.76, k10/w3 minimizers.
- [ ] Runtime numbers taken from `results/final/tables/time_kee.tsv`, not the published ones.
- [ ] Which results include damage profiles (misExp only; `final_damage_profiles` adds them to divergence, PBHigh
      downsample and dwarf birch: dhigh for simulated reads, the Kap København mastodon profile for the Kap København birch).
- [ ] The 50 Mya / 500 read sample: no reads map, scored as 0.
- [ ] SPAdes `-k 21` for all samples; SPAdes/endoCaller values are from the rerun (nearly identical to the published).
- [ ] Dwarf birch: rerun with the new keelime and new Betula databases; strict mode lower without damage profiles
      (−1875) and higher with them (+1834); normal and reckless higher either way; empirical B3 now really from B3's reads.
