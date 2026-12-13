#!/usr/bin/env python3
"""Subset a family MSA for a keelime database.

usage: subset_msa.py MSA OUT [--drop REGEX ...] [--keep-lineage TAXON LINEAGE_TSV]
  --drop REGEX            drop sequences whose header matches REGEX (e.g. the simulated target species)
  --keep-lineage T FILE   keep only sequences whose genus has '> T >' in its lineage in FILE
Columns that are gaps/N in every kept sequence are removed (RAxML rejects all-undetermined columns).
The headers of the removed sequences are written to OUT.removed.txt.
"""
import re, sys

def read_fa(p):
    name, seq, out = None, [], []
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(seq)))
            name, seq = line[1:], []
        else:
            seq.append(line)
    if name is not None:
        out.append((name, "".join(seq)))
    return out

args = sys.argv[1:]
msa, out = args[0], args[1]
drops, lineage = [], None
i = 2
while i < len(args):
    if args[i] == "--drop":
        drops.append(re.compile(args[i + 1])); i += 2
    elif args[i] == "--keep-lineage":
        lineage = (args[i + 1], args[i + 2]); i += 3
    else:
        sys.exit("unknown option " + args[i])

recs = read_fa(msa)
keep_species = None
if lineage:
    taxon, tsv = lineage
    keep_species = set()
    for line in open(tsv):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f"> {taxon} >" in f[1] + " >":
            keep_species.add(f[0].split()[0])   # genus (a genus sits in one subfamily)

def species(h):
    # strip the accession (NC_059784.1_, OR863393.1_, JAIQCD020003380.1_) -> Genus_species
    t = re.sub(r"^[A-Z]+_?[0-9]+\.[0-9]+_", "", h).split("_")
    return "_".join(t[:2]) if len(t) >= 2 else h

kept, removed = [], []
for h, s in recs:
    if any(r.search(h) for r in drops) or (keep_species is not None and species(h).split("_")[0] not in keep_species):
        removed.append(h)
    else:
        kept.append((h, s))
if len(kept) < 4:
    sys.exit(f"only {len(kept)} sequences left")
L = len(kept[0][1])
cols = [j for j in range(L) if any(s[j] not in "-Nn" for _, s in kept)]
with open(out, "w") as fh:
    for h, s in kept:
        fh.write(f">{h}\n{''.join(s[j] for j in cols)}\n")
with open(out + ".removed.txt", "w") as fh:
    fh.write("\n".join(removed) + ("\n" if removed else ""))
print(f"{out}: kept {len(kept)}, removed {len(removed)}, columns {L} -> {len(cols)}")
