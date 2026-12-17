# popkin_fast (notes for people, scripts and AI agents)

popkin_fast computes what the R package popkin 1.3.23 computes (the kinship matrix of the
individuals of a genotype file, and from it inbreeding coefficients, FST and pairwise FST,
for a population of any structure) and gives the same numbers. Part 1 is how to use it, part 2
how to work on this repository.

# Part 1: using the tool

## What of the original is here, and what is not

popkin_fast is not all of the R package popkin 1.3.23, and not all of popkin-suite. It covers
the kinship matrix and the numbers computed from it.

| Here | As |
|---|---|
| `popkin()`, both estimators, from a PLINK fileset | `popkin`, `popkin_fast()` in R |
| `inbr()`, `inbr_diag()`, `fst()`, `pwfst()`, `mean_kinship()`, `rescale_popkin()`, `avg_kinship_subpops()`, `popkin_A_min_subpops()`, `weights_subpops()` | the commands of those names |
| The GRM files and the options `-i -o -l -s -c -d -t` of popkin-suite | `popkin` |

| Not here | Why |
|---|---|
| The plots | presentation; popkin's own work on the result |
| `n_eff()`, `popkin_af()` | not ported so far |
| Genotypes given as an R function | not ported so far; a fileset, a BEDMatrix or a matrix is read |
| popkin-suite's `--parallel` (the matrix in parts) and `popkinpca` | not ported so far; use popkin-suite |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of popkin is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## When to use it, and when popkin is fine

* **A genotype file of a real study** (thousands of individuals, hundreds of thousands to
  tens of millions of loci): use `popkin_fast popkin`. popkin in R needs about 5 CPU seconds
  per 1,000 loci at 3,200 individuals (a day for a genome of common variants, days for a
  sequenced one); popkin_fast needs seconds to minutes. Numbers: `docs/BENCHMARKS.md`.
* **From R:** `popkin_fast()` of `r/popkin_fast.R` takes the arguments of `popkin()` and
  returns what it returns. The rest of popkin (`fst()`, `inbr()`, `pwfst()`, the plots) works
  on the result as before, and is fast enough in R.
* **A few hundred individuals and a few thousand loci in an R session:** popkin itself takes
  a tenth of a second; nothing is gained.
* **popkin-suite**, the authors' own C++ program for `popkin()`, is fast too: popkin_fast is a
  few times faster on processors with AVX2 and scales better with threads, and it gives popkin's doubles where
  popkin-suite gives single precision (its kinship agrees with popkin's to about 1e-6). For
  the matrix in parts on several machines (`--parallel`) and for the eigenvectors
  (`popkinpca`), use popkin-suite.
* **More than about 200,000 individuals:** the matrix does not fit: popkin_fast keeps 4 bytes
  per pair in memory (8 when genotypes are missing) and writes 4 (the GRM file) or 16 (the
  doubles) per pair.
* Not here: the plots, `n_eff()`, `popkin_af()`, genotypes given as an R function.

## Get it

```bash
curl -L -o popkin_fast https://github.com/fast-genetics/popkin_fast/releases/latest/download/popkin_fast-x86_64-linux
chmod +x popkin_fast && ./popkin_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is released.
Build from source, which needs a Rust toolchain, and run `selftest`:

```bash
git clone https://github.com/fast-genetics/popkin_fast && cd popkin_fast
cargo build --release && target/release/popkin_fast selftest
```

Containers: `ghcr.io/fast-genetics/popkin_fast:X.Y.Z` and `popkin_fast-X.Y.Z-x86_64.sif` on
the release page.

## The two modes

* **Default:** popkin's numbers, bit for bit, wherever popkin gives numbers. Where popkin
  stops or returns a matrix of NA because of a locus without any observed genotype, or
  because one locus is left in a chunk of 1,000 after the fixed ones are dropped (see
  "Errors of popkin that are fixed here" in the README), the default mode treats the locus
  like every other and says so in a line that starts with `Note:`.
* **`--exact`:** popkin 1.3.23 exactly, those stops and the matrix of NA included. Use it to
  reproduce an existing analysis.

Both modes use the same kernels; `--plain` turns the shortcuts and the vector instructions
off (same results; it is how they are tested).

## `popkin`: the kinship matrix

```bash
popkin_fast popkin -i mydata -o out -l labels.txt             # GCTA's GRM files: out.grm.bin, .grm.N.bin, .grm.id
popkin_fast popkin -i mydata -o out -l labels.txt --f64       # also the doubles: out.kinship.f64, out.M.f64
popkin_fast popkin -i mydata -o out -l labels.txt -d          # twice the kinship, for GCTA
```

* Input: the PLINK fileset `mydata.bed`, `.bim`, `.fam` (variant-major, as PLINK writes it).
  Genotypes are read as BEDMatrix gives them to popkin; the alleles' names are not used.
* `-l labels.txt` (popkin's `subpops`): one label per individual, a line each, in the order
  of the `.fam` file. The kinship is scaled so that the least related pair of
  subpopulations has a mean kinship of 0. Without it the least related pair of individuals
  has 0, which overestimates the minimum when the sample has close relatives or few loci:
  give labels when there are any (a coarse grouping, continents or regions, is enough, and
  at least two labels are needed).
* Options: `-s file` keeps a subset of the individuals (indexes from 0, one per line; fixed
  loci are still found from all, as popkin-suite does); `-c` puts inbreeding coefficients on
  the diagonal of the GRM file (`inbr_diag()`); `-d` writes twice the kinship (GCTA's scale);
  `-t N` threads (default all; the result does not depend on it); `--mean-of-ratios` is
  `popkin(mean_of_ratios = TRUE)`, with `--m-chunk N` for `m_chunk_max` (the only place where
  the chunk size changes a digit); `--overwrite` replaces existing output (without it the
  program stops, as popkin-suite does).
* Choose at most one of `-c` and `-d`.
* Output:
  * `out.grm.bin`: the lower triangle with the diagonal, by rows, as floats; `out.grm.N.bin`:
    the number of loci both individuals of a pair have, the same way; `out.grm.id`: family
    and individual. These are the files `genio::write_grm(name, kinship, M, fam)` and
    popkin-suite write, and GCTA reads (with `-d`).
  * `out.Amin.txt`: the minimum used for the scaling, six digits (as popkin-suite).
  * with `--f64`: `out.kinship.f64` and `out.M.f64`, n x n doubles by columns, exactly the
    matrices `popkin(X, subpops, want_M = TRUE)` returns; `out.A_min.f64`; `out.info.tsv`
    (the counts of loci). In R: `matrix(readBin("out.kinship.f64", "double", n * n), n, n)`.
* The log (standard error) gives the individuals, the loci used, fixed and without any
  observed genotype, and `A_min`. `-q` silences it.

## The functions on a finished matrix

Each takes `-k file` (a matrix of doubles as `--f64` writes it) and writes doubles to `-o`;
the ones that return one number print it.

```bash
popkin_fast inbr -k out.kinship.f64 -o inbr.f64                       # inbr(): 2 * diagonal - 1
popkin_fast fst -k out.kinship.f64 -l labels.txt                      # fst(kinship, weights_subpops(labels))
popkin_fast fst -k out.kinship.f64 -w weights.f64 --local local.f64   # fst(kinship, weights, x_local)
popkin_fast pwfst -k out.kinship.f64 -o pwfst.f64                     # pwfst()
popkin_fast inbr-diag -k out.kinship.f64 -o coancestry.f64            # inbr_diag()
popkin_fast mean-kinship -k out.kinship.f64 [-w weights.f64]
popkin_fast rescale -k out.kinship.f64 -l labels2.txt -o rescaled.f64   # rescale_popkin(); or --min-kinship x
popkin_fast avg-kinship-subpops -k out.kinship.f64 -l labels.txt -o means.f64   # and means.f64.labels
popkin_fast a-min -k A.f64 [-l labels.txt]                            # popkin_A_min_subpops()
popkin_fast weights -l labels.txt [--sublabs sublabels.txt] -o weights.f64      # weights_subpops()
popkin_fast show inbr.f64                                             # a file of doubles as text; --matrix for a square one
```

For `fst --local`, supply a square matrix of local kinship doubles in the same
sample order as `-k`. Local inbreeding vectors are supported only in R's `fst()`.

These read the whole matrix into memory (8 bytes per pair of individuals, twice that while
it is checked for symmetry), as R does.

## From R

```r
source("r/popkin_fast.R")                              # base R only; needs the program on the PATH
kinship <- popkin_fast("mydata", subpops)              # or a BEDMatrix, or a matrix of 0, 1, 2, NA
fst(kinship, weights_subpops(subpops))                 # popkin's own functions, as before
```

`popkin_fast()` has the arguments of `popkin()` plus `exact`, `threads` and `program`. With
`exact = TRUE` its value is `identical()` to popkin's, names included, and it stops with
popkin's message on the tested R stops. The memory arguments select popkin's
chunk sizes. They do not impose a memory cap on the executable. The wrapper
forwards correction notices as R messages.

## Exit status, warnings, errors

* 0: done. 1: stopped, with `Error: <message>` on standard error. Where popkin stops, the
  message is popkin's (for example `At least two subpopulations are required (K = 1)!`).
* Malformed files can get a reader-specific diagnostic, including the expected dimensions for a truncated BED.
* `Note:` lines on standard error say where the default mode did not follow popkin.
* A pair of individuals without a locus that both have gets NaN, and then the minimum and
  the whole matrix are NaN, as in popkin: remove such individuals first.

## Do not

* Do not give a fileset with one individual: at least two are needed.
* Do not read `out.grm.bin` as kinship in GCTA without `-d`: GCTA expects twice the kinship.
* Do not compare `--mean-of-ratios` results with popkin run on a machine with very little
  free memory: popkin then takes chunks of fewer than 1,000 loci, and its last digits change
  (give that chunk size with `--m-chunk`). The default estimator does not depend on it.
* Do not expect popkin-suite's files to be identical: it computes in single precision.
* popkin_fast reads no table of statistics and no p-value: nothing here depends on one.

# Part 2: improving this repository

## Build and test

```bash
bash build.sh                      # cargo build --release, then selftest
cargo test --release            # the bundled answer key (tests/key/cases): 70 cases, every bit, at every level of vector instructions
```

No R is needed for the tests. The key is rebuilt, inside the container of the original
(`container/original/popkin_original.def`), with `Rscript tests/key/make_key.R tests/key/cases`;
nothing in `tests/key/cases` is edited by hand.

## Which file holds what

| File | Holds |
|---|---|
| `src/bed.rs` | the PLINK fileset as BEDMatrix reads it; a locus as rows of bits; the transposition to rows of bits per individual |
| `src/kernel.rs` | the pair counts of the default estimator from bit planes: plain words, popcnt, AVX2, AVX-512, all with the same counts |
| `src/popkin.rs` | `popkin_A` (the scan, popkin's chunks and where it stops, the loci taken pair by pair, the counts of missing genotypes), `popkin_A_min_subpops`, `avg_kinship_subpops`, the kinship |
| `src/mor.rs` | `mean_of_ratios = TRUE`: sums of doubles in the order of the reference BLAS |
| `src/stats.rs` | `inbr`, `inbr_diag`, `fst`, `pwfst`, `mean_kinship`, `weights_subpops`, `rescale_popkin` on a matrix in memory |
| `src/run.rs`, `src/io.rs`, `src/main.rs` | the command `popkin` and its files; the other commands; `selftest` |
| `r/popkin_fast.R` | the function for R |
| `tests/key.rs`, `tests/key/` | the answer key and the script that makes it |
| `validation/` | `campaign.py` (R, popkin-suite and popkin_fast on a list of filesets, timed and compared), `orig_popkin.R` (popkin as users call it), `call_from_r.R`, `public/` (the 1000 Genomes campaign), `synthetic/` (simulated cohorts and the scaling runs) |
| `examples/` | the example of popkin's vignette as files, with what popkin returns |
| `container/` | the images of the tool; `container/original/` the recipe of the originals |
| `docs/` | VALIDATION, BENCHMARKS, POPKIN_NOTES (what a result rests on, the errors of popkin); `releases/vX.Y.Z.md` the notes of each version |

R's own arithmetic comes from [fast_core](https://github.com/fast-genetics/fast_core):
`fast_base` (long-double sums, the NaN results of x86-64), `fast_rstats` (`mean`, `%*%`,
`isSymmetric`, numbers as text), `fast_rlib` (`signif`).

## Rules for a change

* **A change to a code path that affects results comes with the validation rerun:** `cargo
  test --release`, and for `src/popkin.rs`, `src/kernel.rs`, `src/mor.rs` and `src/bed.rs` the
  public campaign (`docs/VALIDATION.md`, "Running it"). The exact mode must stay identical;
  do not loosen a comparison.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* **The default estimator is integer arithmetic:** any kernel that counts the same pairs
  gives the same bits, so a faster kernel belongs to both modes. Add it as a level or a
  switch that `--plain` turns off, and to the loops of `tests/key.rs` and of the unit test in
  `src/kernel.rs` that compare every level.
* **`mean_of_ratios` is floating-point arithmetic in a fixed order:** per pair, the loci of a
  chunk from the first to the last, the chunks one after the other. Tiles and threads may
  change which pair is computed when, never the order within a pair.
* **A correction** (a place where popkin stops or returns NA and should not) goes into the
  default mode only, is recorded by `Chunks` and reported in a `Note:` line, has its case in
  `tests/key/make_key.R` and its paragraph in `docs/POPKIN_NOTES.md` and in the README's
  folded section. Every error written down in `docs/POPKIN_NOTES.md`, corrected or not,
  gets its **Upstream:** line there (report it to popkin's maintainers or not, and why), by
  the rule of the `port-tool` skill, step 7; no agent files a report on its own.
* **Never call `f64::exp`, `ln`, `powf` or another function of the system's maths library in
  code that produces results** (`sqrt` is exact and allowed). Use fast_core's; a function
  that is missing there is added there, with its own answer key.
* **Vector instructions sit behind `#[cfg(target_arch = "x86_64")]` and a run-time check**,
  with the plain path beside them, which the tests run on every machine. Check the other
  targets before pushing: `cargo check --release --tests --target aarch64-apple-darwin` (and
  `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), after `rustup target add`. That is
  weaker than running the tests there.
* **Adding a bundled case:** a line `add(...)` at the end of the list in
  `tests/key/make_key.R` (the seed of a case is its place in the list, so earlier cases keep
  their data), then rebuild the key.
* **Releasing:** raise `version` in `Cargo.toml` and add `docs/releases/vX.Y.Z.md` in a pull
  request; the release is made when it is merged. See
  [CONTRIBUTING.md](CONTRIBUTING.md) and the organisation's rules linked there.

## What must never be written here

This repository is public, or will be made public with its whole history at once: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
