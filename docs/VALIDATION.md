# Validation of popkin_fast

What was compared with popkin 1.3.23, on what, with which result, and how to repeat it.
Speed and memory are in [BENCHMARKS.md](BENCHMARKS.md); what a result of popkin rests on and
where popkin itself fails in [POPKIN_NOTES.md](POPKIN_NOTES.md).

## The original, pinned

| | |
|---|---|
| popkin | 1.3.23, the release on CRAN (pure R) |
| R | 4.3.3 of Ubuntu 24.04, with the reference BLAS and LAPACK 3.12.0, glibc 2.39 |
| Genotypes | read through BEDMatrix 2.0.4 |
| GRM files | written by genio 1.1.2 (`write_grm`) |
| popkin-suite | commit `040f63a` (11 March 2026), built with its own flags (`g++ -O3 -fopenmp -mavx2`) |
| Recipe | `container/original/popkin_original.def` (every package with its checksum) |

**What "reproduced" means.** `popkin(X, subpops, want_M = TRUE)` returns two matrices of
doubles. popkin_fast with `--exact --f64` writes the same two matrices, and every double has
the same bits. The same holds for what `inbr`, `inbr_diag`, `pwfst`, `fst`, `mean_kinship`,
`weights_subpops`, `rescale_popkin`, `avg_kinship_subpops` and `popkin_A_min_subpops` return,
and the GRM files are byte for byte the files `genio::write_grm` writes for popkin's
matrices. The key checks popkin's stop messages. Malformed files may produce reader-specific diagnostics.

**popkin against itself.** With the default estimator the result is a sum of whole numbers:
it was identical with the reference BLAS and with OpenBLAS, and does not depend on the chunk
size. With `mean_of_ratios = TRUE` it depends on the BLAS and on the chunk size
(POPKIN_NOTES.md): identity is asked against R with the reference BLAS and chunks of 1,000
loci, which is what popkin takes when there is enough free memory. Nothing is random.

## Held-out review

On 17 December 2026 a maintainer directed a new GPT-6 session in Codex to
review v0.1.0 (`883bc01`, ported by Claude Fable 5.2 in Claude Code).
The reviewer generated the [set and replay instructions](../validation/heldout/2026-12-17/)
before seeing the implementation, previous reviews or bundled answers.
Separate agents made the fixes. The reviewer checked the changes and replayed
the original set in both modes.

The [manifest](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813799333)
covers 512 panels, two simulation seeds, public HGDP subsets, shuffled samples
and loci, reversed alleles, missing and fixed loci, duplicates, chunk boundaries,
subsets, malformed inputs, both estimators, the matrix commands and the R API.
Of 11,057 calls, six used the same matrix and arguments as the bundled
`n3_m1_mor` case (09571–09574, 09579 and 09581). No BED file matched.
An all-zero weight vector matched the bytes of an unrelated count matrix.

| Comparison with unmodified popkin 1.3.23 | Exact | Default |
|---|---:|---:|
| [First run on 0.1.0](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813870656) | 9,928 / 11,057 | 9,842 / 11,057 |
| [Replay on 0.1.1](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814073020) | 10,006 / 11,057 | 9,920 / 11,057 |

Linux x86-64 SHA-256 for the published 0.1.0 binary was
`d4d57af861610062de62b44f0487f6060586592aa8b7b4d9dd8af084ee67e49c`.
For the local 0.1.1 candidate it was
`c7e6738a1a155daca4e9535f74ffd2d110d8b6e520f842a590e9c9a09c3c9a91`.
All 41,916 hashes verified before and after replay. No matching case regressed.

### Accounting for the differences

* The R wrapper ignored memory limits. On a separate 31 by 10 example,
  `mem_lim=5e-6` changed the last bits of 61 of 100 mean-of-ratios entries.
  The wrapper now follows R's chunk sizing, validates the memory arguments,
  warns about a mismatched sample count and reports zero loci correctly.
  Four frozen calls now match. Of 30 targeted checks, 22 failed before and
  all passed after the fix.
* Two `fst -l` errors now match R's weight-length diagnostics. The first
  matrix is checked before the local matrix, fixing error precedence on
  another 72 calls.
* The reviewer used 1,024 local inbreeding vectors where the CLI requires
  square matrices. They accounted for 1,010 differences initially and 938
  on replay. All 1,024 separate calls with local matrices matched pinned R.
  Another 73 calls combined mutually exclusive `-c` and `-d`. One truncated
  BED was rejected by both readers with different file-size messages.
* Printed NA and NaN values cannot preserve the quiet bit or sign in 39
  cases. All 39 matched byte for byte with binary scalar output.
* Default mode made 86 documented corrections in each run. All 76 CLI
  results and 10 R results agreed with the independent correction check.
  The 72 non-quiet CLI calls gave notes. Four used `-q`. The wrapper had
  suppressed all ten notices and now forwards them.

### Other checks

The regenerated bundled key matched the repository. Missing answer files
could silently reduce coverage, and a failed CLI probe could skip every
level. The tests now require the expected files and reject failed probes.
Removing an inbreeding file or altering one kinship byte now fails.
Campaign and summary scripts reject failed programs and missing or changed
identity evidence. Two interrupted popkin-suite runs had exit 130, so we
withdrew the whole-genome eight-thread timing and AVX-512 comparison.
The original timing tables remain available.

The candidate passed `cargo test --release --locked`, 48 selftest runs,
all four levels in `bash validation/check_levels.sh`, and compile checks
for the other three targets. The public HGDP example gave 16 matching
files across both estimators and 302 matching R calls including three on
HGDP. The 1000 Genomes tables below are historical. The patch changes
the wrapper, command validation and tests. It leaves the four core files
that require a full public rerun unchanged.

## 1. The bundled answer key (in `cargo test`, without R)

`tests/key/make_key.R` makes 70 small filesets with R's generator and stores what popkin
returns for each: 2 to 260 individuals, 1 to 9,000 loci, both estimators, with and without
labels, with missing genotypes from none to 40%, fixed loci, loci without any observed
genotype, loci where everyone is heterozygous, rare variants, pairs of individuals that share
no locus, subsets (as popkin-suite's `--subset`, also naming an individual twice), one label
only, labels held by one individual, chunk sizes of 7, 300 and 1,000, and the sizes around
the boundaries of the port's words, tiles and blocks. In 9 of the cases popkin stops; the key
then holds its message.

| What is compared with popkin 1.3.23 | How much | Different |
|---|---:|---:|
| Kinship, M and A_min (also A on the 55 small successes), or the message popkin stops with: every case at every level of vector instructions (plain, popcnt, AVX2, AVX-512), 1 and 3 threads, two block sizes, with and without the kernel for rare variants | 700 runs of 70 cases (560 on a machine without AVX-512) | **0** |
| `inbr`, `inbr_diag`, `pwfst`, `fst` (no weights, given weights, `weights_subpops`, with sub-subpopulations, `x_local`), `mean_kinship` (with and without weights), `rescale_popkin` (three ways), `avg_kinship_subpops`, `popkin_A_min_subpops`, `weights_subpops` | 55 successful small cases, including 45 with labels | **0** |
| GRM files (`.grm.bin`, `.grm.N.bin`, `.grm.id`) against `genio::write_grm`: kinship, `-c` and `-d`; `.Amin.txt` | 165 sets of files | **0** |
| The default mode against the exact mode: identical where popkin returns numbers (59 cases) or stops because there is one label only (2) | 61 cases | **0** |
| The default mode where popkin stops (7 cases) or returns a matrix of NA (2): a matrix of numbers and a note that names popkin's behaviour | 9 cases | all 9 as intended |
| Called from R (`validation/call_from_r.R`): `identical()` value with names, both list elements of `want_M`, popkin's messages; from a path, a BEDMatrix, and matrices with loci in rows or columns, integer or double, with and without names | 299 bundled plus 3 with a public panel | **0** |

`popkin_fast selftest` runs six of the cases at every level of the machine it runs on.
`validation/check_levels.sh` runs all of them through the program itself.

**AVX-512.** None of the campaign machines had AVX-512, so the campaigns below ran the AVX2
kernel. The AVX-512 kernel is compared with popkin by the tests wherever they run on a
processor that has it: the CI runner of the first release had, and all 700 runs of the key
there (the 560 above plus the 140 of that level) were identical.

**One individual.** The tool requires at least two individuals.

## 2. The public campaign: 1000 Genomes

The 30x phased panel of the 1000 Genomes Project, 3,202 people of 26 populations in 5
superpopulations (it includes 602 trios, so parents and children are in it), in two forms:
the variants with a frequency of 0.5% or more ("common": 313 thousand on chromosome 22) and
every biallelic variant ("all": 1.07 million on chromosome 22, most of them rare, as a
sequencing study has them). Each of the two also cut to one superpopulation at a time, as a
study of one continent has it: most rare variants are then fixed, which is the path of
popkin where loci are dropped.

Every run below was made three times in one container: popkin in R (`validation/orig_popkin.R`:
`BEDMatrix`, `popkin(X, subpops, want_M = TRUE)`, the matrices written as doubles and through
`genio::write_grm`), popkin_fast `--exact`, and popkin_fast in its default mode. The eight
files compared per run are the kinship matrix and M as doubles, the three GRM files, and
`inbr`, `pwfst` and `fst` (with `weights_subpops` of the labels) computed by each program from
its own kinship matrix.

| Run | Individuals | Loci | Estimator | Labels | Files identical to popkin's | Default mode against exact | popkin-suite against popkin_fast (floats) |
|---|---:|---:|---|---|---|---|---|
| common21_super | 3,202 | 297,081 | ratio of means | superpopulations | 8 of 8 | identical | 5128003 of 5128003 floats differ, largest difference 0.000139 |
| common22_pop | 3,202 | 312,958 | ratio of means | populations | 8 of 8 | identical | 5128003 of 5128003 floats differ, largest difference 1.74e-06 |
| common22_pop_plain | 3,202 | 40,000 | ratio of means | populations | not run in R | identical | - |
| common22_pop_mor | 3,202 | 60,000 | mean of ratios | populations | 8 of 8 | identical | - |
| common22_AFR | 893 | 312,958 | ratio of means | populations | 8 of 8 | identical | 399171 of 399171 floats differ, largest difference 2.85e-06 |
| common22_AFR_mor | 893 | 312,958 | mean of ratios | populations | 8 of 8 | identical | - |
| common20_nolabs | 3,202 | 477,348 | ratio of means | none | 8 of 8 | identical | 4058453 of 5128003 floats differ, largest difference 7.45e-08 |
| wgs22_AFR | 893 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 399171 of 399171 floats differ, largest difference 7.75e-07 |
| wgs22_AFR_mor | 893 | 200,000 | mean of ratios | populations | 8 of 8 | identical | - |
| common22_AMR | 490 | 312,958 | ratio of means | populations | 8 of 8 | identical | 120222 of 120295 floats differ, largest difference 2.53e-07 |
| common22_AMR_mor | 490 | 312,958 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_AMR_mor | 490 | 200,000 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_AMR | 490 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 120295 of 120295 floats differ, largest difference 8.49e-07 |
| common22_EAS | 585 | 312,958 | ratio of means | populations | 8 of 8 | identical | 171405 of 171405 floats differ, largest difference 5.07e-07 |
| common22_EAS_mor | 585 | 312,958 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_EAS_mor | 585 | 200,000 | mean of ratios | populations | 8 of 8 | identical | - |
| common22_EUR | 633 | 312,958 | ratio of means | populations | 8 of 8 | identical | 200661 of 200661 floats differ, largest difference 3.1e-06 |
| wgs22_EAS | 585 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 171323 of 171405 floats differ, largest difference 1.97e-07 |
| common22_EUR_mor | 633 | 312,958 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_EUR_mor | 633 | 200,000 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_EUR | 633 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 200661 of 200661 floats differ, largest difference 9.98e-07 |
| common22_SAS | 601 | 312,958 | ratio of means | populations | 8 of 8 | identical | 180901 of 180901 floats differ, largest difference 5.29e-07 |
| common22_SAS_mor | 601 | 312,958 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_SAS_mor | 601 | 200,000 | mean of ratios | populations | 8 of 8 | identical | - |
| wgs22_SAS | 601 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 180901 of 180901 floats differ, largest difference 7.97e-07 |
| wgs22_pop | 3,202 | 1,066,407 | ratio of means | populations | 8 of 8 | identical | 5128003 of 5128003 floats differ, largest difference 1.49e-06 |

Files compared with popkin's: 200; identical: 200; different: 0.

25 runs were made in R, 200 files compared, none different. The default mode gave the exact mode's matrices in every run, and so did `--plain` (no shortcut, no vector instruction) on the 40,000 loci it was run on. No run met one of popkin's three errors: the loci that are fixed in a continent share their chunk of 1,000 with polymorphic ones, and the panel has no missing genotype.

## 3. Simulated cohorts

Cohorts simulated by `validation/synthetic/simulate.py` (subpopulations with admixture,
families of three generations, duplicates; see BENCHMARKS.md), where popkin in R was run on
all loci up to 5,000 individuals and on the first loci from 10,000 individuals on. They are
there for time and memory; the comparisons that were made on the way are listed for
completeness, and add missing genotypes at four rates, which the 1000 Genomes panel does not
have.

| Run | Individuals | Loci | Estimator | Labels | Files identical to popkin's | Default mode against exact | popkin-suite against popkin_fast (floats) |
|---|---:|---:|---|---|---|---|---|
| common_n1000 | 1,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 500500 of 500500 floats differ, largest difference 5.5e-07 |
| common_n10000 | 10,000 | 100,000 | ratio of means | populations | not run in R | - | 50005000 of 50005000 floats differ, largest difference 0.00297 |
| seq_n1000 | 1,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 500500 of 500500 floats differ, largest difference 4.32e-07 |
| common_n2000 | 2,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 2001000 of 2001000 floats differ, largest difference 2.02e-06 |
| seq_n2000 | 2,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 2001000 of 2001000 floats differ, largest difference 1.3e-06 |
| seq_n10000 | 10,000 | 100,000 | ratio of means | populations | not run in R | - | 50005000 of 50005000 floats differ, largest difference 0.00567 |
| common_n20000 | 20,000 | 100,000 | ratio of means | populations | not run in R | - | 200010000 of 200010000 floats differ, largest difference 0.0226 |
| common_n10000_R | 10,000 | 10,000 | ratio of means | populations | 8 of 8 | - | - |
| common_n20000_R | 20,000 | 2,000 | ratio of means | populations | 8 of 8 | - | - |
| seq_n5000_m10k | 5,000 | 10,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 7.46e-05 |
| seq_n10000_R | 10,000 | 10,000 | ratio of means | populations | 8 of 8 | - | - |
| seq_n20000 | 20,000 | 100,000 | ratio of means | populations | not run in R | - | 200010000 of 200010000 floats differ, largest difference 0.0226 |
| seq_n5000_m1M | 5,000 | 1,000,000 | ratio of means | populations | not run in R | - | 12502500 of 12502500 floats differ, largest difference 0.000648 |
| seq_n20000_R | 20,000 | 2,000 | ratio of means | populations | 8 of 8 | - | - |
| seq_n5000 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 4.86e-05 |
| common_n5000 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 0.000712 |
| common_n5000_mor | 5,000 | 20,000 | mean of ratios | populations | 8 of 8 | identical | - |
| common_n5000_miss0.01_mor | 5,000 | 20,000 | mean of ratios | populations | 8 of 8 | identical | - |
| seq_n5000_miss0.01 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 3.1e-05 |
| common_n5000_miss0.001 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 0.000871 |
| common_n5000_miss0.01 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 0.000869 |
| common_n5000_miss0.05 | 5,000 | 100,000 | ratio of means | populations | 8 of 8 | identical | 12502500 of 12502500 floats differ, largest difference 0.000831 |

Files compared with popkin's: 136; identical: 136; different: 0.

## popkin-suite

popkin-suite was run beside the others wherever the default estimator was used. Its
`.grm.N.bin` (the counts) is identical to popkin's in every completed comparison. Its kinship values are
single precision, and its minimum over subpopulations is a sum of floats, so they differ from
popkin's: by about 1e-6 for a few thousand individuals, and by more as the subpopulations
grow.

| Run | Largest difference between popkin-suite's kinship and popkin_fast's |
|---|---:|
| common21_super | 0.00014 |
| common22_pop | 1.7e-06 |
| common20_nolabs | 7.4e-08 |
| wgs22_pop | 1.5e-06 |
| common_n1000 | 5.5e-07 |
| common_n10000 | 0.003 |
| common_n20000 | 0.023 |
| seq_n20000 | 0.023 |
| common_n5000 | 0.00071 |
| common_n100000_suite_t16 | 0.28 |
| seq_n100000_suite_t16 | 0.098 |

The runs without labels agree to single precision; with labels the difference grows with the size of the subpopulations, because popkin-suite sums the counts of a pair of subpopulations in one float (POPKIN_NOTES.md, "popkin-suite"). Up to 20,000 individuals popkin_fast is identical to popkin in these runs, so the difference is popkin-suite's.

## The other platforms

Linux x86-64 is the reference platform, where everything above was run. The default
estimator is integer counts and three floating-point operations per pair; the means are
long-double sums taken from fast_core, which computes them in integers where the processor
has no 80-bit arithmetic; `mean_of_ratios` uses `sqrt`, sums and products of doubles in a
fixed order and no fused operation. So the results are expected to be identical on Linux
arm64, macOS on Apple silicon and Windows x86-64, and `selftest` compares them with popkin's
bits on the machine it runs on. What was done here: `cargo check --release --tests` passes for
the three targets, and the plain path, which those platforms use, is run by the tests on
Linux x86-64. No test was run on those platforms themselves (fast_core's routines are tested
there by fast_core's own CI).

## Running it

```bash
cargo test --release                                   # part 1; no R needed
bash validation/check_levels.sh target/release/popkin_fast  # every case through the program, every level

# parts 2 and 3 need the originals: build container/original/popkin_original.def, and inside it
bash validation/public/01_wgs_chr.sh 22 data/               # chromosome 22 with every variant, from the 1000 Genomes server
#   the "common" filesets (kg38_all_chr<N>: the same panel, variants of frequency 0.5% and more) are made by
#   validation/public/01c_build_1000g_panel.sh of https://github.com/fast-genetics/cojo_fast
bash validation/public/02_prepare.sh data/common_chr data/kg_wgs_chr samples.txt work/
python3 validation/campaign.py --runs validation/public/runs.tsv --root work --out results --bin target/release/popkin_fast --jobs 3
python3 validation/summarise.py identity results
Rscript validation/call_from_r.R target/release/popkin_fast examples/hgdp_subset examples/hgdp_subset.labs.txt

bash validation/synthetic/make_cohorts.sh validation/synthetic/cohorts.tsv sim/
python3 validation/campaign.py --runs validation/synthetic/runs_scaling.tsv --root sim --out results_sim --bin target/release/popkin_fast --jobs 6
```

`samples.txt` is the sample table of the panel
(`20130606_g1k_3202_samples_ped_population.txt` of the 1000 Genomes high-coverage collection).
The tables of every run are in `docs/results/`.
