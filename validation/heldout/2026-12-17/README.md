# Spent set for popkin_fast 0.1.0

[Lock](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813799333) ·
[First result](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813870656) ·
[Replay](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814073020) ·
[Findings and interpretation](../../../docs/VALIDATION.md#held-out-review)

Use new data for the next independent review. The manifest lists the commands
followed by SHA-256 hashes. The generated inputs and original outputs take
about 273 MiB. The first three panels ran twice before the full run. The
11,057 calls were batched into one R session for generation, avoiding the
startup cost of thousands of Rscript and package loads.

## Reproduce

Use the original image specified by `container/original/popkin_original.def`
from v0.1.0. This review ran its installation and tests in Docker on
Ubuntu 24.04, copying in the seven archives and checking their pinned
hashes. Rscript SHA-256 was
`62cee2a9080acf9a05ecbe78d4fde7460cbc94967f3bbcb636e113dfb6a9e461`.
Use NumPy 1.26.4 and the included copy of the fast-genetics simulator.
The public panel comes from popkin's hgdp_subset. The seed selects people
and loci, reverses every third allele coding and replaces sample identifiers.

Copy this directory's files into a clean writable directory in that image.
Set OLD and NEW to absolute executable paths for the published v0.1.0 binary
and the candidate, and OLD_R and NEW_R to the corresponding r/popkin_fast.R
files. Save the recorded outputs separately before generating any files.

```bash
set -e
mkdir recorded
cp manifest *.tsv recorded/
bash make.sh
cmp manifest recorded/manifest
python3 verify.py a481dac178e63f04ad74a3377bc943da8ede66b30752fc3ff50ba63fbea8d0c4
bash capture.sh "$OLD" ../first "$OLD_R"
bash capture.sh "$NEW" ../candidate "$NEW_R"
(
  cd frozen
  python3 ../compare.py ../first/exact ../first/default ../candidate/exact ../candidate/default
  Rscript ../supplement.R "$OLD" ../first
  Rscript ../supplement.R "$NEW" ../candidate
)
python3 delta.py first candidate > delta.tsv
for f in recorded/*.tsv; do cmp "$f" "${f#recorded/}"; done
```

The interface adapter in capture.sh removes the exact switch on the
single-mode commands. R and BED entries in the manifest call wrapper.R.
The initial runner and generation scripts are included in the manifest.
The saved comparison was used unchanged on both captures. See plan.md for
the criteria. In the result tables, `=` means a match. Other rows show the
field, zero-based byte position and up to eight bytes of original and actual
data in hex. The exit record includes warnings after the first line.
A copy of 00012.kinship.f64 with byte 72 flipped reported offset 72.

delta.tsv lists every changed field across the two binaries, ignoring the
version and output paths in progress messages. supplement.R repeats the
local FST checks using square matrices, checks nonfinite scalars as binary
doubles and checks the 86 corrections against a local copy of popkin_A
with missing variances excluded and matrix dimensions retained. These
supplementary comparisons never replace the results of the frozen calls.

## Recheck the public panel

From the repository root in the original image, with a fresh results directory,
run the following two campaigns together.

```bash
printf 'id\tbfile\tlabs\testimator\tloci\tprograms\tthreads\nhgdp\thgdp_subset\thgdp_subset.labs.txt\trom\tall\tR,exact,default,suite,plain\t1\nhgdp_mor\thgdp_subset\thgdp_subset.labs.txt\tmor\tall\tR,exact,default,plain\t1\n' > hgdp.tsv
python3 validation/campaign.py --root examples --bin "$NEW" --runs hgdp.tsv --out hgdp-results
python3 validation/summarise.py identity hgdp-results
Rscript validation/call_from_r.R "$NEW" examples/hgdp_subset examples/hgdp_subset.labs.txt
Rscript validation/check_wrapper.R "$NEW"
python3 validation/test_campaign.py "$NEW"
```
