"""Compare the complete saved result directories, including errors and notes."""
from pathlib import Path
import sys, re
from collections import Counter

def data(f):
    b = f.read_bytes()
    if f.suffix==".stderr":
        b = re.sub(rb"^popkin_fast [0-9.]+: ",b"popkin_fast: ",b)
        b = re.sub(rb"^Wrote .*$",b"Wrote",b,flags=re.M)
    return b

def collect(d):
    groups = {}
    for f in Path(d).iterdir():
        groups.setdefault(f.name[:5],{})[f.name[5:]] = f
    assert len(groups)==11057
    return groups

for mode in ["exact","default"]:
    before,after = [collect(Path(d)/mode) for d in sys.argv[1:]]
    assert before.keys()==after.keys()
    changed = Counter()
    for case in sorted(before):
        a,b = before[case],after[case]
        diff = [k for k in sorted(a.keys()|b.keys()) if k not in a or k not in b or data(a[k])!=data(b[k])]
        if diff:
            changed[",".join(diff)] += 1
            print(mode,case,",".join(diff),sep="\t")
    print(mode,changed,file=sys.stderr)
