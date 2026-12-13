#!/usr/bin/env python3
"""Median difference in correct bases vs the original xlsx, per sheet and keelime mode, for several run dirs.
Usage: compare_variants.py DIR [DIR ...]   (run directories, e.g. results/final runs/mybuild)"""
import statistics as st, sys, os
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ref", "xlsx_sheets")
def rd(p): return [l.rstrip("\n").split("\t") for l in open(p)]
# (label, sheet, value column, tool column, row filter on the original sheet: MissingSeq split mito / dwarf birch)
sheets = [("edDEndoLow", "edDEndoLow", 4, 0, None), ("edDNovoLow", "edDNovoLow", 5, 1, None),
          ("MissingSeq_mito", "MissingSeq", 3, 0, lambda x: x[4] != "Dwarf birch"),
          ("MissingSeq_birch", "MissingSeq", 3, 0, lambda x: x[4] == "Dwarf birch")]
dirs = sys.argv[1:]
print("sheet\tmode\tn\t" + "\t".join(f"{d}:median\t{d}:mean\t{d}:>=orig" for d in dirs))
for lab, sh, ci, ti, keep in sheets:
    o = rd(f"{REF}/{sh}.tsv")
    tabs = {d: rd(f"{d}/tables/{sh}.tsv") for d in dirs if os.path.exists(f"{d}/tables/{sh}.tsv")}
    for m in ["keelime_strict", "keelime_normal", "keelime_reckless", "all"]:
        out = []; n = 0
        for d in dirs:
            if d not in tabs: out += ["NA"] * 3; continue
            diffs = []
            for x, y in zip(o[1:], tabs[d][1:]):
                if not x[ti].startswith("keelime") or (m != "all" and x[ti] != m) or (keep and not keep(x)): continue
                try: diffs.append(float(y[ci]) - float(x[ci]))
                except ValueError: pass
            n = len(diffs)
            out += [f"{st.median(diffs):+.0f}", f"{st.mean(diffs):+.0f}", f"{sum(v >= 0 for v in diffs)}/{n}"] if diffs else ["NA"] * 3
        print(f"{lab}\t{m}\t{n}\t" + "\t".join(out))
for d in dirs:
    p = f"{d}/tables/time_kee.tsv"
    if os.path.exists(p):
        t = rd(p); print(f"time {d}: " + "; ".join(f"{r[0]} reads {float(r[1]):.1f} CPU-min {float(r[2]):.2f} GB" for r in t[1:] if r[1] != "NA"))
