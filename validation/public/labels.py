#!/usr/bin/env python3
"""Labels of the individuals of a PLINK fileset, in the order of its sample file.

  labels.py BFILE SAMPLES_TABLE OUT_PREFIX

SAMPLES_TABLE is the sample table of the 1000 Genomes 30x release (columns SampleID,
Population, Superpopulation). Writes OUT_PREFIX.pop.txt and OUT_PREFIX.super.txt, one label
per line."""
import sys
bfile, table, out = sys.argv[1:4]
rows = [l.split() for l in open(table)]
head = rows[0]
i_id, i_pop, i_sup = head.index("SampleID"), head.index("Population"), head.index("Superpopulation")
pop = {r[i_id]: (r[i_pop], r[i_sup]) for r in rows[1:]}
ids = [l.split()[1] for l in open(bfile + ".fam") if l.strip()]
with open(out + ".pop.txt", "w") as f, open(out + ".super.txt", "w") as g:
    for i in ids:
        f.write(pop[i][0] + "\n"); g.write(pop[i][1] + "\n")
print(len(ids), "individuals,", len({pop[i][0] for i in ids}), "populations,", len({pop[i][1] for i in ids}), "superpopulations")
