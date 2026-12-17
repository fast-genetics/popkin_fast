<h1 align="center">popkin_fast</h1>

<p align="center"><b>Kinship, inbreeding and FST for a population of any structure, from a PLINK fileset.<br>popkin's numbers, bit for bit, at 340× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/popkin_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/popkin_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-336%20files%20identical-1baf7a"></a>
</p>

| 340× | 0 of 336 | 1 file |
|:---:|:---:|:---:|
| less CPU time than popkin in R over the 14 runs of the public campaign with the default estimator (156 to 700× per run; 7 to 10× with `mean_of_ratios`) | result files differ from popkin 1.3.23 in R, on 1000 Genomes data and simulated cohorts | no dependencies, Linux, macOS, Windows |

popkin_fast is a rewrite of the R package [popkin](https://github.com/StoreyLab/popkin)
(Ochoa and Storey): the kinship matrix of the individuals of a genotype file, and from it
inbreeding coefficients, FST and pairwise FST, without assuming that the individuals come
from separate populations. The method is unchanged and the output is the same, to the last
bit of every double: popkin's sums are sums of whole numbers, and popkin_fast counts the same
numbers from bits instead of multiplying matrices of doubles. The authors' own C++ program,
[popkin-suite](https://github.com/OchoaLab/popkin-suite), is fast too, in single precision;
in the public AVX2 campaign it used 3 to 12 times as much CPU time as popkin_fast, which returns popkin's doubles. For a few
hundred individuals in an R session, popkin itself is fine.

It covers `popkin()` and the functions on a kinship matrix, not the plots, `n_eff()` or `popkin_af()`: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="CPU time of popkin in R, popkin-suite and popkin_fast on 1000 Genomes data: chromosome 22 with common variants: 24 min, 24.8 s, 5.76 s; chromosome 22 with every variant: 82 min, 84.2 s, 7.02 s; 633 Europeans, every variant: 98.8 s, 1.71 s, 0.43 s; mean_of_ratios: 277 s, not run, 41.7 s" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Each group is one run on public data of the 1000 Genomes Project, one thread, from the PLINK fileset to the written matrix: grey, popkin 1.3.23 in R (BEDMatrix, `popkin()`, the reference BLAS); orange, popkin-suite; blue, popkin_fast. Times are CPU seconds in one cloud container (AMD Zen 3). Details and more sizes: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).</sub>

## Install

```bash
curl -L -o popkin_fast https://github.com/fast-genetics/popkin_fast/releases/latest/download/popkin_fast-x86_64-linux
chmod +x popkin_fast && ./popkin_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform, where results are identical to popkin in R. On other systems build it from
source, which needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/popkin_fast && cd popkin_fast
cargo build --release && target/release/popkin_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | expected identical (integer counts, and R's arithmetic from fast_core, which is tested there); not run by us |
| macOS on Apple silicon | expected identical, as above; not run by us |
| Windows, x86-64 | expected identical, as above; not run by us |

`selftest` compares six bundled cases with popkin's results, bit for bit, on your machine and
names the platform it checked. Containers: `docker run ghcr.io/fast-genetics/popkin_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/popkin_fast:latest`), or the Apptainer image
of the release, `popkin_fast-X.Y.Z-x86_64.sif`.

## Quick start

```bash
popkin_fast popkin -i mydata -o out -l labels.txt --f64
```

In: the PLINK fileset `mydata.bed/.bim/.fam` and one label per individual (a coarse grouping
such as continents; popkin's `subpops`). Out: GCTA's GRM files (`out.grm.bin`, `.grm.N.bin`,
`.grm.id`; add `-d` for GCTA's scale of twice the kinship) and, with `--f64`, the matrices of
doubles that `popkin()` returns. From R, `popkin_fast("mydata", subpops)` of
[`r/popkin_fast.R`](r/popkin_fast.R) takes the arguments of `popkin()` and returns its value;
`fst()`, `inbr()` and the plots of popkin work on it as before. A runnable example with its
expected output is in [`examples/`](examples/) (`examples/run.sh`).

By default popkin_fast runs with the corrections listed under
[Errors of popkin that are fixed here](#errors-that-are-fixed). `--exact` gives
popkin's results exactly, errors included, for reproducing an existing analysis.

## Is it really the same?

| What was compared with popkin 1.3.23 in R 4.3.3 | How much | Different |
|---|---:|---:|
| Bundled cases (2 to 260 individuals, both estimators, missing genotypes, fixed and empty loci, subsets): kinship, M, A_min, every function on the matrix, the GRM files, or the message popkin stops with | 70 cases, 700 runs | **0** |
| 1000 Genomes 30x, 3,202 people: chromosomes 20, 21 and 22 with common variants and chromosome 22 with every variant; chromosome 22 also per continent; both estimators: the matrices of doubles, the GRM files, `inbr`, `pwfst`, `fst` | 25 runs, 200 files | **0** |
| Simulated cohorts of 1,000 to 20,000 people with families and missing genotypes | 17 runs, 136 files | **0** |
| `popkin_fast()` called from R: `identical()` value, names, messages | 299 bundled calls and 3 public calls | **0** |

The comparison is of the exact mode on Linux x86-64, the reference platform; the default
mode is identical to it wherever popkin returns numbers. Everything in this table can be
reproduced from public data and the scripts in [`validation/`](validation/); see
[docs/VALIDATION.md](docs/VALIDATION.md). Nothing in the method is random.

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of popkin that are fixed here</b></summary>

* **A locus without any observed genotype stops popkin** (`missing value where TRUE/FALSE
  needed`), unless the same chunk of 1,000 loci happens to hold a fixed locus. popkin_fast
  drops such a locus like a fixed one, which is the result popkin gives when it runs. Easy to
  meet after cutting a variant table to a subset of people or merging two arrays. Changed
  the result in 2 of the 70 bundled cases, in none of the public or simulated runs.
* **One locus left in a chunk stops popkin** (`non-conformable arrays`): a chunk of 1,000 loci
  with fixed loci and exactly one polymorphic one, typically the last chunk. popkin_fast
  takes the locus like every other. 5 bundled cases, no public or simulated run.
* **With `mean_of_ratios`, a locus without genotypes can turn the whole matrix to NA.**
  popkin_fast drops the locus. 2 bundled cases.

In each case popkin_fast writes a line that starts with `Note:` and names what popkin would
have done. No speed-up of the default mode leaves popkin's arithmetic: both modes use the
same kernels and give the same bits. `--exact` turns the three corrections off. Long form,
with the responsible lines of popkin: [docs/POPKIN_NOTES.md](docs/POPKIN_NOTES.md).

Not an error of popkin, but worth knowing: **popkin-suite's kinship values are not popkin's.**
It computes in single precision, and with labels its minimum is a sum of floats that loses
accuracy as the subpopulations grow: the largest difference to popkin was 0.0001 on the
1000 Genomes runs and 0.023 for 20,000 simulated people ([docs/VALIDATION.md](docs/VALIDATION.md)).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Does | popkin |
|---|---|---|
| `popkin -i B -o O [-l labels] [-s subset] [-c or -d] [-t N] [--mean-of-ratios] [--m-chunk N] [--f64] [--exact]` | the kinship matrix of a fileset | `popkin()`, `popkin_A()`, `popkin_A_min_subpops()` |
| `inbr`, `inbr-diag`, `pwfst`, `fst`, `mean-kinship`, `rescale`, `avg-kinship-subpops`, `a-min`, `weights` | the functions on a finished matrix (`-k file`) | `inbr()`, `inbr_diag()`, `pwfst()`, `fst()`, `mean_kinship()`, `rescale_popkin()`, `avg_kinship_subpops()`, `popkin_A_min_subpops()`, `weights_subpops()` |
| `show file [--matrix]` | a file of doubles as text | |
| `selftest` | checks this build against bundled results of popkin | |

Use either `-c` or `-d` if changing the GRM scale. For `fst --local`, supply a
square kinship matrix in the same sample order as the main matrix.

The options `-i -o -l -s -c -d -t` and the GRM files are those of popkin-suite, so its
command line works with `popkin_fast popkin` in front. Not available: popkin-suite's
`--parallel` (the matrix in parts) and `popkinpca`; popkin's plots, `n_eff()`, `popkin_af()`
and genotypes given as an R function. An option that is not there stops the program with a
message. Every option, with the files it reads and writes: [AGENTS.md](AGENTS.md).

</details>

<details>
<summary><b>How it was validated</b></summary>

The [independent held-out review](docs/VALIDATION.md#held-out-review) of 0.1.0 matched 9,928 of 11,057 calls in exact mode and 9,842 in default mode, including invalid calls and documented corrections in the totals.

The original is popkin 1.3.23 from CRAN in R 4.3.3 with the reference BLAS, reading genotypes
through BEDMatrix 2.0.4 and writing GRM files with genio 1.1.2 (recipe:
`container/original/`). A bundled answer key of 70 small filesets holds what popkin returns
for every one of them, including the 9 where it stops, and `cargo test` compares every double
at every level of vector instructions. The public campaign runs popkin, popkin-suite and
popkin_fast on the 1000 Genomes 30x panel (3,202 people who include parents and children;
common variants and every variant; everyone and one continent at a time) and compares eight
result files per run. Simulated cohorts with families and missing genotypes do the same up
to 20,000 people. popkin's default estimator does not depend on the BLAS; `mean_of_ratios`
does, and is reproduced for the reference BLAS and popkin's chunks of 1,000 loci. Odd but
intended behaviour of popkin is kept in both modes (a pair of people who share no locus makes
the whole matrix NaN; fixed loci are found from all individuals of the file).

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_n_common_time-dark.svg">
  <img alt="CPU time by number of individuals, 100,000 common loci: popkin in R, popkin-suite and popkin_fast" src="docs/img/bench_n_common_time-light.svg" width="760">
</picture>

Simulated cohorts with population structure, families and duplicates (so that the kinship values range from 0 to 0.5), 100,000 loci, one thread. All three programs grow with the square of the number of individuals.

| Individuals | popkin in R | popkin-suite | popkin_fast | R / popkin_fast | Memory: R | popkin-suite | popkin_fast |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 58.6 s | 1.11 s | 0.46 s | 127 | 0.3 GB | 10 MB | 12 MB |
| 2,000 | 219 s | 3.94 s | 1.61 s | 136 | 0.5 GB | 22 MB | 25 MB |
| 5,000 | 22 min | 24.1 s | 10.2 s | 129 | 2.0 GB | 103 MB | 85 MB |
| 10,000 | 91 min (estimate) | 91.2 s | 39.9 s | 137 | 7.6 GB | 391 MB | 263 MB |
| 20,000 | 6.7 h (estimate) | 359 s | 157 s | 154 | 29.8 GB | 1,538 MB | 902 MB |

* **Population size:** 100,000 individuals by 100,000 common loci took 309 s on 16 threads and 31 GB; 200,000 individuals 20 min and 123 GB. popkin in R cannot be run there.
* **A whole genome:** the 22 chromosomes of the 3,202 people of 1000 Genomes: see [docs/BENCHMARKS.md](docs/BENCHMARKS.md), section 2.
* **Missing genotypes** double popkin's time at any rate; popkin_fast's is unchanged up to 1% and 1.5 times at 5%.
* **When popkin is fine:** a few hundred individuals and a few thousand loci take it a tenth of a second.

More sizes, the number of loci, threads and memory: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* **Bits instead of doubles.** popkin centres the genotypes at 1 and multiplies matrices of
  doubles; the products are -1, 0 or 1. For two people, their sum over the loci is
  [both homozygous] - 2 [both homozygous and different]: two population counts on rows of
  bits, 256 loci at a time with AVX2. Whole numbers, so the same bits as popkin's sum.
* **Rare variants pair by pair.** Where few people differ from the common homozygote, every
  other pair contributes the same known amount, and only the pairs among the few are
  visited. In sequencing data that is most loci.
* **Missing genotypes the same way:** the count of loci a pair shares is the total minus
  what each misses plus what both miss, and "both miss" is listed per locus when few do.
* **The genotype file is read once, in blocks,** and never held as a matrix of doubles: memory
  is 4 bytes per pair of people (8 with missing genotypes) plus a few megabytes.
* **Threads** share the pairs, and the result does not depend on their number.
* `mean_of_ratios` is sums of doubles in a fixed order and stays one: it is computed in tiles
  with vector instructions in exactly popkin's order, which gives about 7 to 10 times, not hundreds.

</details>

<details>
<summary><b>Limitations</b></summary>

* The released binary is for Linux x86-64; other platforms build from source.
* Input is a PLINK 1 fileset (`.bed` in variant-major mode). From R, a matrix of 0, 1, 2 and
  NA is accepted and written to a temporary fileset first.
* Memory grows with the square of the number of people: about 31 GB for 100,000
  people. A matrix for several hundred thousand people does not fit in one machine this way;
  popkin-suite's `--parallel` splits it.
* The speed comparisons use AVX2. The [AVX-512 comparison](docs/BENCHMARKS.md)
  was interrupted before popkin-suite finished.
* `mean_of_ratios` reproduces popkin with the reference BLAS and chunks of 1,000 loci; an R
  linked to another BLAS, or with very little free memory, gives other last digits itself.
* A fileset with one individual is refused.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [popkin](https://github.com/StoreyLab/popkin) 1.3.23, by Alejandro Ochoa and John D. Storey; compared also with [popkin-suite](https://github.com/OchoaLab/popkin-suite) (commit `040f63a`), by Alejandro Ochoa |
| Licence of the original | GPL-3 (both) |
| What was ported | `popkin()`, `popkin_A()`, `popkin_A_min_subpops()`, `avg_kinship_subpops()`, `inbr()`, `inbr_diag()`, `fst()`, `pwfst()`, `mean_kinship()`, `weights_subpops()`, `rescale_popkin()` from the R source; the command line and output files of popkin-suite as an interface (none of its code) |
| Other code followed | BEDMatrix 2.0.4 (MIT) for how genotypes are read, genio 1.1.2 (GPL-3) for the GRM files, R 4.3.3 (GPL-2 or later) through fast_core (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of popkin_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): time and memory, from 1,000 to 200,000 people
- [docs/POPKIN_NOTES.md](docs/POPKIN_NOTES.md): what a result of popkin rests on, and where popkin fails
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

popkin is the work of Alejandro Ochoa and John D. Storey. Please cite their paper:

* Ochoa A, Storey JD (2021). [Estimating FST and kinship for arbitrary population
  structures](https://doi.org/10.1371/journal.pgen.1009241). *PLoS Genetics* 17:e1009241.

A sentence to copy if you have used popkin_fast:

**With `--exact`:**

> Kinship and FST were estimated with popkin ([Ochoa and Storey, 2021](https://doi.org/10.1371/journal.pgen.1009241)) using popkin_fast v0.1.1, a reimplementation of popkin 1.3.23 that, run with `--exact` as here, reproduces its results exactly.

**Without `--exact` (the default mode):**

> Kinship and FST were estimated with popkin ([Ochoa and Storey, 2021](https://doi.org/10.1371/journal.pgen.1009241)) using popkin_fast v0.1.1, a reimplementation of popkin 1.3.23 that, in the default mode used here, gives the results of popkin apart from three documented corrections, which concern loci without any observed genotype or alone in a chunk, where popkin stops or returns NA.
