"""From frozen/, capture each CLI invocation exactly once per mode."""
from pathlib import Path
import subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor

exe, dest = sys.argv[1:]
os.environ.update(LC_ALL="C.UTF-8", OMP_NUM_THREADS="1")
def invoke(row):
    base, kind, cmd = row.split("\t")
    if kind == "R":
        return
    out = folder / Path(base).name
    args = [exe] + cmd.replace("OUT",str(out)).split()
    if mode == "exact":
        args += ["--exact"]
    p = subprocess.run(args,capture_output=True,timeout=90)
    Path(str(out)+".stdout").write_bytes(p.stdout)
    Path(str(out)+".stderr").write_bytes(p.stderr)
    Path(str(out)+".exit").write_text(str(p.returncode)+"\n")

for mode in ["exact","default"]:
    folder = Path(dest) / mode
    folder.mkdir(parents=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(invoke,Path("calls.tsv").read_text().splitlines()))
