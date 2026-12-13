#!/usr/bin/env python3
"""Rotate a (circular-genome) consensus so that it starts where the reference panel starts.

Usage: rotate_to_panel.py PANEL_FASTA RECORD_ID CONSENSUS_FASTA NAME > rotated.fa

The panel genomes are all rotated to a common start (Betula_fam_rotated.fa). A keelime -uR consensus starts at the
start of its graph path instead, so it is out of phase with the panel and aligns badly (long artefactual branches).
Anchors of K bases are taken from the start of the panel record RECORD_ID (positions 0, STEP, 2*STEP, ... up to
MAXPOS); the first anchor found exactly once in the consensus fixes the rotation: the consensus is rotated so that
the anchor lands at the same offset as in the panel record. Without any unique anchor the consensus is written
unrotated (reported on stderr).
"""
import gzip, sys

K, STEP, MAXPOS = 25, 25, 20000


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    recs, name, seq = {}, None, []
    with op(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        recs[name] = "".join(seq)
    return recs


def main():
    panel_fa, rec_id, cons_fa, name = sys.argv[1:5]
    panel = read_fasta(panel_fa)
    if rec_id not in panel:
        sys.exit(f"{rec_id} not in {panel_fa}")
    ref = panel[rec_id].upper().replace("-", "")
    cons = "".join(read_fasta(cons_fa).values())
    up = cons.upper()
    shift = None
    for o in range(0, min(MAXPOS, len(ref) - K), STEP):
        a = ref[o:o + K]
        if "N" in a:
            continue
        p = up.find(a)
        if p != -1 and up.find(a, p + 1) == -1:
            shift = (p - o) % len(cons)
            sys.stderr.write(f"{name}: anchor at panel offset {o} found at consensus {p}; rotated by {shift}\n")
            break
    if shift is None:
        sys.stderr.write(f"{name}: no unique anchor in the first {MAXPOS} bases of {rec_id}; not rotated\n")
        shift = 0
    rot = cons[shift:] + cons[:shift]
    sys.stdout.write(f">{name}\n")
    for i in range(0, len(rot), 80):
        sys.stdout.write(rot[i:i + 80] + "\n")


if __name__ == "__main__":
    main()
