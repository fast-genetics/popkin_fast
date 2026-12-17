#!/usr/bin/env python3
"""Tables in Markdown from the output of campaign.py, for docs/VALIDATION.md and docs/BENCHMARKS.md.

  summarise.py identity DIR     what was compared in every run, and the result
  summarise.py times DIR        CPU time, wall time and peak memory of every program of every run
DIR holds runs.tsv and compare.tsv."""
import collections, sys
from campaign import comparisons, passed


def read(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


def num(x):
    x = float(x)
    return f"{x:,.0f}" if x >= 100 else f"{x:.1f}" if x >= 10 else f"{x:.2f}"


kind, d = sys.argv[1], sys.argv[2]
runs = read(d + "/runs.tsv")
order = list(collections.OrderedDict((r["id"], 1) for r in runs))
by = collections.defaultdict(dict)
for r in runs:
    by[r["id"]][r["program"]] = r
if kind == "identity":
    comp = read(d + "/compare.tsv")
    print("| Run | Individuals | Loci | Estimator | Labels | Files identical to popkin's | Default mode against exact | popkin-suite against popkin_fast (floats) |")
    print("|---|---:|---:|---|---|---|---|---|")
    tot_ok = tot = 0
    errors = []
    if not runs or len(runs) != sum(map(len, by.values())):
        errors.append("No runs or duplicate program rows")
    for r in runs:
        if r["exit"] != "0":
            errors.append(f"{r['id']} {r['program']} exited {r['exit']}")
    for c in comp:
        if c["id"] not in by:
            errors.append(f"{c['id']}: comparison without run")
    for rid in order:
        r = next(iter(by[rid].values()))
        mine = [c for c in comp if c["id"] == rid]
        n = int(r["individuals"])
        required = {(f"{left} against {right}", ext) for left, right, ext in comparisons(by[rid], n)}
        for c in mine:
            name, ext = c["comparison"], c["file"]
            if (name, ext) not in required:
                errors.append(f"{rid}: unexpected or repeated {name} {ext}")
            elif not passed(name, ext, c["result"], n):
                errors.append(f"{rid}: {name} {ext}: {c['result']}")
            required.discard((name, ext))
        for name, ext in sorted(required):
            errors.append(f"{rid}: missing {name} {ext}")
        vsr = [c for c in mine if c["comparison"] == "exact against R"]
        ok = sum(c["result"] == "identical" for c in vsr)
        tot_ok += ok; tot += len(vsr)
        dflt = [c for c in mine if c["comparison"] in ("default against exact", "plain against exact")]
        suite = [c["result"] for c in mine if c["comparison"] == "suite against default" and c["file"] == "grm.bin"]
        lab = "none" if r["labels"] == "-" else "superpopulations" if "super" in r["labels"] else "populations"
        print(f"| {rid} | {int(r['individuals']):,} | {int(r['loci']):,} | {'mean of ratios' if r['estimator'] == 'mor' else 'ratio of means'} | {lab} | "
              f"{f'{ok} of {len(vsr)}' if vsr else 'not run in R'} | {'identical' if dflt and all(c['result'] == 'identical' for c in dflt) else '-' if not dflt else 'DIFFERENT'} | {suite[0] if suite else '-'} |")
    print(f"\nFiles compared with popkin's: {tot}; identical: {tot_ok}; different: {tot - tot_ok}.")
    if errors:
        sys.exit("\n".join(errors))
else:
    print("| Run | Individuals | Loci | Threads | Program | CPU time (s) | Wall time (s) | Peak memory (MB) | CPU time of popkin / of this |")
    print("|---|---:|---:|---:|---|---:|---:|---:|---:|")
    names = {"R": "popkin 1.3.23 in R", "suite": "popkin-suite", "exact": "popkin_fast --exact", "default": "popkin_fast", "plain": "popkin_fast --plain"}
    failures = []
    for rid in order:
        p = by[rid]
        base = float(p["R"]["cpu_s"]) if "R" in p and p["R"]["exit"] == "0" else None
        for prog in ("R", "suite", "exact", "default", "plain"):
            if prog not in p:
                continue
            r = p[prog]
            if r["exit"] != "0":
                status = "interrupted" if r["exit"] == "130" else "failed"
                reason = f"{names[prog]} {status} (exit {r['exit']})"
                failures.append(f"{rid}: {reason}")
                print(f"| {rid} | {int(r['individuals']):,} | {int(r['loci']):,} | {r['threads']} | {reason} | | | | |")
                continue
            ratio = f"{base / max(float(r['cpu_s']), 0.01):,.0f}" if base and prog != "R" else ""
            print(f"| {rid} | {int(r['individuals']):,} | {int(r['loci']):,} | {r['threads']} | {names[prog]} | {num(r['cpu_s'])} | {num(r['wall_s'])} | {float(r['peak_mb']):,.0f} | {ratio} |")
    if failures:
        sys.exit("\n".join(failures))
