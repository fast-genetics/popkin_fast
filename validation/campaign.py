#!/usr/bin/env python3
"""Run popkin (R), popkin-suite and popkin_fast on a list of filesets, time them and compare
what they write.

  campaign.py --runs RUNS.tsv --root DATA_DIR --out DIR --bin popkin_fast [--jobs N] [--only ID,ID] [--keep]

RUNS.tsv (tab-separated, with a header): id, bfile, labs (a file with one label per individual,
or -; both relative to DATA_DIR), estimator (rom or mor), loci (all, or a number: the first loci only), programs (comma
separated, of R, exact, default, plain, suite), threads.

Every program runs under /usr/bin/time. DIR/runs.tsv gets one row per program (wall and CPU
seconds, peak memory), DIR/compare.tsv one row per comparison:
  exact against R      kinship and M (every double), inbr, pwfst, fst, and the GRM files
  default against exact, plain against exact      kinship and M
  suite against default   the floats of the .grm.bin files: how many differ and by how much
--jobs N runs N of the runs side by side (each program uses the threads of its run).
The large outputs of a run are deleted after its comparisons unless --keep is given.
Needs R with popkin, BEDMatrix and genio for the program R, and popkin_suite on the PATH for suite."""
import argparse, array, os, shutil, subprocess, sys, threading
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
LOCK = threading.Lock()


def timed(cmd, log):
    tfile = log + ".time"
    with open(log, "w") as f:
        rc = subprocess.run(["/usr/bin/time", "-f", "%e\t%U\t%S\t%M", "-o", tfile] + cmd, stdout=f, stderr=subprocess.STDOUT).returncode
    wall, user, system, rss = open(tfile).read().strip().split("\n")[-1].split("\t")
    os.unlink(tfile)
    return rc, float(wall), float(user) + float(system), int(rss) / 1024


def same_file(a, b):
    if not (os.path.exists(a) and os.path.exists(b)):
        return "missing"
    if os.path.getsize(a) != os.path.getsize(b):
        return "different size"
    with open(a, "rb") as f, open(b, "rb") as g:
        pos = 0
        while True:
            x, y = f.read(1 << 22), g.read(1 << 22)
            if x != y:
                at = next(i for i in range(len(x)) if x[i] != y[i])
                return f"differs at byte {pos + at}"
            if not x:
                return "identical"
            pos += len(x)


def floats(a, b):
    """Two files of floats: how many differ, and the largest difference."""
    if not (os.path.exists(a) and os.path.exists(b)) or os.path.getsize(a) != os.path.getsize(b):
        return "missing or different size"
    n_diff, worst, total = 0, 0.0, 0
    try:
        import numpy as np
    except ImportError:
        np = None
    with open(a, "rb") as f, open(b, "rb") as g:
        while True:
            x, y = f.read(1 << 22), g.read(1 << 22)
            if not x:
                break
            total += len(x) // 4
            if x == y:
                continue
            if np is not None:
                u, v = np.frombuffer(x, dtype="<f4"), np.frombuffer(y, dtype="<f4")
                d = (u != v) & ~(np.isnan(u) & np.isnan(v))
                if d.any():
                    n_diff += int(d.sum())
                    worst = max(worst, float(np.abs(u[d].astype("f8") - v[d].astype("f8")).max()))
                continue
            u, v = array.array("f"), array.array("f")
            u.frombytes(x); v.frombytes(y)
            for p, q in zip(u, v):
                if p != q and not (p != p and q != q):
                    n_diff += 1
                    d = abs(p - q)
                    if d > worst or d != d:
                        worst = d
    return f"{n_diff} of {total} floats differ, largest difference {worst:.3g}"


def one(run, a):
    rid, bfile, labs, est, loci, programs, threads = (run[k] for k in ("id", "bfile", "labs", "estimator", "loci", "programs", "threads"))
    d = os.path.join(a.out, rid)
    os.makedirs(d, exist_ok=True)
    bfile = os.path.join(a.root, bfile)
    if labs != "-":
        labs = os.path.join(a.root, labs)
    if loci != "all":
        first = os.path.join(d, "first")
        subprocess.run([sys.executable, os.path.join(HERE, "public", "first_loci.py"), bfile, loci, first], check=True)
        bfile = first
    n = sum(1 for l in open(bfile + ".fam") if l.strip())
    m = (os.path.getsize(bfile + ".bed") - 3) // ((n + 3) // 4)
    lab = [] if labs == "-" else ["-l", labs]
    mor = ["--mean-of-ratios"] if est == "mor" else []
    rows, comps = [], []
    for prog in programs.split(","):
        o = os.path.join(d, prog)
        if prog == "R":
            cmd = ["Rscript", os.path.join(HERE, "orig_popkin.R"), bfile, o, "grm=1"] + ([] if labs == "-" else ["labs=" + labs]) + (["mor=1"] if mor else [])
            t = 1
        elif prog == "suite":
            cmd = ["popkin_suite", "-i", bfile, "-o", o, "-t", threads] + lab
            t = threads
        else:
            extra = {"exact": ["--exact"], "default": [], "plain": ["--exact", "--plain"]}[prog]
            t = "1" if prog == "plain" else threads
            # the matrices of doubles (two of n x n) are written up to 30,000 individuals
            f64 = ["--f64"] if n <= 30000 else []
            cmd = [a.bin, "popkin", "-i", bfile, "-o", o, "-t", t, "--overwrite"] + f64 + lab + mor + extra
        rc, wall, cpu, rss = timed(cmd, o + ".log")
        rows.append([rid, n, m, est, "-" if labs == "-" else os.path.basename(labs), prog, t, f"{wall:.2f}", f"{cpu:.2f}", f"{rss:.0f}", rc])
    progs = programs.split(",")
    p = lambda prog, ext: os.path.join(d, prog + "." + ext)
    if "R" in progs and "exact" in progs:
        for ext in ("kinship.f64", "M.f64", "grm.bin", "grm.N.bin", "grm.id"):
            comps.append([rid, "exact against R", ext, same_file(p("exact", ext), p("R", ext))])
        # the functions on the finished matrix, each program on its own kinship matrix
        subprocess.run(["Rscript", os.path.join(HERE, "orig_stats.R"), p("R", "kinship.f64"), labs, p("R", "")], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        k = p("exact", "kinship.f64")
        subprocess.run([a.bin, "inbr", "-k", k, "-o", p("exact", "inbr.f64")])
        subprocess.run([a.bin, "pwfst", "-k", k, "-o", p("exact", "pwfst.f64")])
        subprocess.run([a.bin, "fst", "-k", k, "-o", p("exact", "fst.f64")] + lab, stdout=subprocess.DEVNULL)
        for ext in ("inbr.f64", "pwfst.f64", "fst.f64"):
            comps.append([rid, "exact against R", ext, same_file(p("exact", ext), p("R", ext))])
    for other in ("default", "plain"):
        if other in progs and "exact" in progs:
            for ext in ("kinship.f64", "M.f64"):
                comps.append([rid, other + " against exact", ext, same_file(p(other, ext), p("exact", ext))])
    if "suite" in progs and "default" in progs:
        comps.append([rid, "suite against default", "grm.bin", floats(p("suite", "grm.bin"), p("default", "grm.bin"))])
        comps.append([rid, "suite against default", "grm.N.bin", same_file(p("suite", "grm.N.bin"), p("default", "grm.N.bin"))])
        comps.append([rid, "suite against default", "Amin.txt", same_file(p("suite", "Amin.txt"), p("default", "Amin.txt"))])
    if not a.keep:
        for f in os.listdir(d):
            if not f.endswith(".log"):
                os.unlink(os.path.join(d, f))
    with LOCK:
        with open(os.path.join(a.out, "runs.tsv"), "a") as f:
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
        with open(os.path.join(a.out, "compare.tsv"), "a") as f:
            for c in comps:
                f.write("\t".join(c) + "\n")
        print(rid, "done:", "; ".join(f"{r[5]} {r[8]} s" for r in rows), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True); ap.add_argument("--root", default="."); ap.add_argument("--out", required=True); ap.add_argument("--bin", required=True)
    ap.add_argument("--jobs", type=int, default=1); ap.add_argument("--only", default=""); ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lines = [l.rstrip("\n").split("\t") for l in open(a.runs) if l.strip() and not l.startswith("#")]
    runs = [dict(zip(lines[0], l)) for l in lines[1:]]
    if a.only:
        runs = [r for r in runs if r["id"] in a.only.split(",")]
    if not os.path.exists(os.path.join(a.out, "runs.tsv")):
        open(os.path.join(a.out, "runs.tsv"), "w").write("id\tindividuals\tloci\testimator\tlabels\tprogram\tthreads\twall_s\tcpu_s\tpeak_mb\texit\n")
        open(os.path.join(a.out, "compare.tsv"), "w").write("id\tcomparison\tfile\tresult\n")
    with ThreadPoolExecutor(a.jobs) as ex:
        for f in [ex.submit(one, r, a) for r in runs]:
            f.result()


if __name__ == "__main__":
    main()
