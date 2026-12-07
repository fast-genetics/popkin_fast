#!/usr/bin/env python3
"""The first M loci of a PLINK fileset as a fileset of its own (no other tool needed).

  first_loci.py BFILE M OUT"""
import shutil, sys
src, m, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
n = sum(1 for l in open(src + ".fam") if l.strip())
bpl = (n + 3) // 4
with open(src + ".bed", "rb") as f, open(out + ".bed", "wb") as g:
    g.write(f.read(3 + m * bpl))
with open(src + ".bim") as f, open(out + ".bim", "w") as g:
    for i, line in enumerate(f):
        if i >= m:
            break
        g.write(line)
shutil.copy(src + ".fam", out + ".fam")
