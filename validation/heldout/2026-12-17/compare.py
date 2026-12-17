"""Compare saved outputs. No execution of the port. Offsets are zero-based."""
import csv
import math
from pathlib import Path
import re
import struct
import sys
from collections import Counter

def difference(expected, actual, what):
    if expected == actual:
        return
    i = next((i for i, (a,b) in enumerate(zip(expected,actual)) if a != b),
             min(len(expected),len(actual)))
    return f"{what}@{i} {expected[i:i+8].hex()}>{actual[i:i+8].hex()}"

def check_log(cmd,log,counts,a,got,checks):
    n,m,fixed,miss = counts
    fields = [n,m,m-fixed-miss,fixed,miss]
    if "-q" in cmd.split():
        if log:
            checks.append("quiet")
    else:
        expected = f"{n} individuals, {m} loci ({m-fixed-miss} used, {fixed} fixed, {miss} without any observed genotype)"
        if expected.encode() not in log:
            checks.append("counts")
        value = log.partition(b"A_min = ")[2].splitlines()
        if not value or not same_scalar(value[0],a):
            checks.append("logged-min")
    if "--f64" in cmd:
        info = dict(line.split() for line in got(".info.tsv").decode().splitlines())
        if [info.get(k) for k in ("n","loci","loci_used","loci_fixed","loci_all_missing")] != list(map(str,fields)):
            checks.append("info")

def same_scalar(val,a):
    if math.isnan(a):
        return val.strip() in [b"NA",b"NaN"]
    return float(val)==a

def numbers(data):
    return b"".join(bytes.fromhex("a20700000000f07f") if x==b"NA" else struct.pack("<d",float(x)) for x in data.split())

def compare(base,kind,cmd,folder):
    prefix = str(folder / Path(base).name)
    def want(s):
        return Path(base+"."+s).read_bytes()
    def got(s):
        return Path(prefix+s).read_bytes()
    log = got(".stderr")
    notes = [x for x in log.splitlines() if x.startswith(b"Note:")]
    checks = []
    def check(name,ref,out):
        d = difference(ref,out,name)
        if d:
            checks.append(d)
    check("exit",want("exit"),got(".exit"))
    if want("exit").startswith(b"1"):
        if got(".exit").startswith(b"1"):
            error = got(".err") if kind=="R" else log.partition(b"Error: ")[2]
            check("error",want("err"),error)
    elif got(".exit").startswith(b"0"):
        if kind=="grm":
            for suffix in ["grm.bin","grm.N.bin","grm.id"]:
                check(suffix,want(suffix),got("."+suffix))
            if "--f64" in cmd:
                for suffix in ["kinship.f64","M.f64","A_min.f64"]:
                    check(suffix,want(suffix),got("."+suffix))
            a = struct.unpack("<d",want("amin"))[0]
            printed = got(".Amin.txt").strip()
            if not same_scalar(printed,float(format(a,".6g"))):
                checks.append(f"Amin {a:.6g}>{printed}")
            counts = list(map(int,want("counts").split()))
            check_log(cmd,log,counts,a,got,checks)
        elif kind=="number":
            check("stdout",want("val"),numbers(got(".stdout")))
        elif kind=="R":
            check("R",want("rds"),got(".rds"))
        else:
            check("file",want("val"),got(""))
            if kind=="labels":
                check("labels",want("labels"),got(".labels"))
    if notes and folder.name=="exact":
        checks.append("unexpected Note")
    return "|".join(checks) or "=",len(notes)

def main(folder):
    totals = Counter()
    with open("calls.tsv") as calls, open(str(folder.parent)+"-"+folder.name+".tsv","w") as result:
        print("case","command","differences","notes",sep="\t",file=result)
        for base,kind,cmd in csv.reader(calls,delimiter="\t"):
            try:
                diffs,notes = compare(base,kind,cmd,folder)
            except (OSError,ValueError) as exc:
                diffs,notes = str(exc),-1
            print(Path(base).name,cmd.split()[0],diffs,notes,sep="\t",file=result)
            totals["same" if diffs=="=" else "different"] += 1
            totals["with Note"] += notes>0
    print(folder,totals)

if __name__=="__main__":
    assert difference(b"abc",b"abd","trial")=="trial@2 63>64"
    for arg in sys.argv[1:]:
        main(Path(arg))
