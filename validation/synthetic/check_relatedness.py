#!/usr/bin/env python3
"""The kinship estimates of a simulated cohort by kind of pair: does the estimate recover the
pedigree that was simulated?

  check_relatedness.py PREFIX KINSHIP.f64

Expected within a family, on top of what the population structure gives every pair of its
subpopulation: parent and child or full siblings 0.25, grandparent or uncle/aunt 0.125,
first cousins 0.0625, a copy 0.5 (plus half the inbreeding coefficient)."""
import sys, numpy as np
prefix, kfile = sys.argv[1], sys.argv[2]
ids = [l.split()[1] for l in open(prefix + ".fam")]
pos = {v: i for i, v in enumerate(ids)}
n = len(ids)
k = np.fromfile(kfile, dtype="<f8").reshape(n, n)
fam = {}
kinds = {"parent-child": [], "full siblings": [], "grandparent or uncle/aunt": [], "first cousins": [], "founders of a family": [], "copies": []}
for l in list(open(prefix + ".pedigree.tsv"))[1:]:
    i, f, pa, ma, cp = l.split()
    if cp != "0":
        kinds["copies"].append((pos[i], pos[cp]))
    if f != "-":
        fam.setdefault(f, []).append(pos[i])
for members in fam.values():
    A, B, C, D, X, Y, Z, W = sorted(members)
    kinds["parent-child"] += [(A, X), (B, X), (A, Y), (B, Y), (X, Z), (C, Z), (Y, W), (D, W)]
    kinds["full siblings"].append((X, Y))
    kinds["grandparent or uncle/aunt"] += [(A, Z), (B, Z), (A, W), (B, W), (Y, Z), (X, W)]
    kinds["first cousins"].append((Z, W))
    kinds["founders of a family"] += [(A, B), (A, C), (B, D), (C, D)]
labs = np.array([l.strip() for l in open(prefix + ".labs.txt")])
same = labs[:, None] == labs[None, :]
iu = np.triu_indices(n, 1)
print(f"{'pairs':28s} {'number':>9s} {'mean kinship':>13s} {'5%':>8s} {'95%':>8s}")
rows = [("same subpopulation, all", k[iu][same[iu]]), ("different subpopulations", k[iu][~same[iu]])]
rows += [(a, np.array([k[i, j] for i, j in b])) for a, b in kinds.items() if b]
for name, v in rows:
    print(f"{name:28s} {len(v):9d} {v.mean():13.4f} {np.quantile(v, 0.05):8.4f} {np.quantile(v, 0.95):8.4f}")
print(f"{'self (diagonal)':28s} {n:9d} {np.diag(k).mean():13.4f}")
