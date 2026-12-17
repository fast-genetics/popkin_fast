#!/bin/bash
set -euo pipefail
# run.py expresses the two modes uniformly. The matrix utilities have
# only one mode, so omit the switch on those subcommands.
cd frozen
python3 - "$1" "$2" <<'PY'
import subprocess
import runpy
import sys
original = subprocess.run
def adapted(argv,**kw):
    if argv[1]!="popkin" and argv[-1]=="--exact":
        argv=argv[:-1]
    return original(argv,**kw)
subprocess.run=adapted
runpy.run_path("../run.py",run_name="__main__")
PY
for mode in exact default; do
    Rscript ../wrapper.R "$3" "$1" "$2/$mode" "$mode"
done
