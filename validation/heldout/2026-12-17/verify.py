"""Verify call order, contents, and membership before a replay."""
from pathlib import Path
import hashlib
import sys

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

manifest = Path("manifest")
assert sha(manifest) == sys.argv[1], "unexpected manifest"
lines = manifest.read_text().splitlines()
calls = Path("frozen/calls.tsv").read_text().splitlines()
assert lines[:len(calls)] == [s.rstrip() for s in calls]
found = set()
for line in lines[len(calls):]:
    digest,name = line.split("  ",1)
    path = Path(name)
    assert path not in found and sha(path)==digest, name
    found.add(path)
assert {p for p in found if p.parts[0]=="frozen"} == {
    p for p in Path("frozen").rglob("*") if p.is_file()}
print(len(calls),"calls and",len(found),"hashes verified")
