#!/usr/bin/env python3
"""Run in the original image with python3 validation/test_campaign.py PROGRAM."""
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def check(script, *args, success=True):
    result = subprocess.run([sys.executable, HERE / script, *args], capture_output=True, text=True)
    if (result.returncode == 0) != success:
        raise AssertionError(f"{script} returned {result.returncode}\n{result.stdout}\n{result.stderr}")

    return result.stdout


def main(program):
    with tempfile.TemporaryDirectory() as tmp:
        runs = Path(tmp) / "cases.tsv"
        runs.write_text("id\tbfile\tlabs\testimator\tloci\tprograms\tthreads\n"
                        "probe\tn33_m101_rom/in\t-\trom\tall\texact,default\t1\n")
        for name, binary in [("failed", "/bin/false"), ("missing", "/bin/true"), ("ok", program)]:
            out = Path(tmp) / name
            args = ["--runs", runs, "--root", HERE.parent / "tests/key/cases", "--bin", binary, "--out", out]
            check("campaign.py", *args, success=name == "ok")
            check("summarise.py", "identity", out, success=name == "ok")
        # Reusing an existing ID must not let stale files stand in for fresh ones.
        check("campaign.py", *args, success=False)
        comparisons = out / "compare.tsv"
        good = comparisons.read_text()
        comparisons.write_text(good.replace("identical", "differs at byte 2", 1))
        check("summarise.py", "identity", out, success=False)
        comparisons.write_text(good.rsplit("\n", 2)[0] + "\n")
        check("summarise.py", "identity", out, success=False)

        # An interrupted baseline must not supply a ratio for a completed run.
        timings = out / "runs.tsv"
        header = timings.read_text().splitlines()[0]
        data = (header + "\nprobe\t33\t101\trom\t-\tR\t1\t11\t10\t2\t130\n"
                "probe\t33\t101\trom\t-\texact\t1\t2\t1\t2\t0\n")
        timings.write_text(data)
        table = check("summarise.py", "times", out, success=False)
        assert "interrupted (exit 130)" in table and "| 10 |" not in table
        timings.write_text(data.replace("\t130\n", "\t0\n"))
        assert "| 10 |" in check("summarise.py", "times", out)


if __name__ == "__main__":
    main(sys.argv[1])
