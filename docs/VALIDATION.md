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
matrices. Where popkin stops, popkin_fast `--exact` stops with popkin's message.

**popkin against itself.** With the default estimator the result is a sum of whole numbers:
it was identical with the reference BLAS and with OpenBLAS, and does not depend on the chunk
size. With `mean_of_ratios = TRUE` it depends on the BLAS and on the chunk size
(POPKIN_NOTES.md): identity is asked against R with the reference BLAS and chunks of 1,000
loci, which is what popkin takes when there is enough free memory. Nothing is random.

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
| Kinship, M, A and A_min, or the message popkin stops with: every case at every level of vector instructions (plain, popcnt, AVX2, AVX-512), 1 and 3 threads, two block sizes, with and without the kernel for rare variants | 700 runs of 70 cases (560 on a machine without AVX-512) | **0** |
| `inbr`, `inbr_diag`, `pwfst`, `fst` (no weights, given weights, `weights_subpops`, with sub-subpopulations, `x_local`), `mean_kinship` (with and without weights), `rescale_popkin` (three ways), `avg_kinship_subpops`, `popkin_A_min_subpops`, `weights_subpops` | in each of the 54 cases that are not marked large | **0** |
| GRM files (`.grm.bin`, `.grm.N.bin`, `.grm.id`) against `genio::write_grm`: kinship, `-c` and `-d`; `.Amin.txt` | 165 sets of files | **0** |
| The default mode against the exact mode: identical where popkin returns numbers (59 cases) or stops because there is one label only (2) | 61 cases | **0** |
| The default mode where popkin stops (7 cases) or returns a matrix of NA (2): a matrix of numbers and a note that names popkin's behaviour | 9 cases | all 9 as intended |
| Called from R (`validation/call_from_r.R`): `identical()` value with names, both list elements of `want_M`, popkin's messages; from a path, a BEDMatrix, and matrices with loci in rows or columns, integer or double, with and without names | 302 calls | **0** |

`popkin_fast selftest` runs six of the cases at every level of the machine it runs on.
`validation/check_levels.sh` runs all of them through the program itself.

**AVX-512.** None of the campaign machines had AVX-512, so the campaigns below ran the AVX2
kernel. The AVX-512 kernel is compared with popkin by the tests wherever they run on a
processor that has it: the CI runner of the first release had, and all 700 runs of the key
there (the 560 above plus the 140 of that level) were identical.

**One individual** is the one input where `--exact` does not follow popkin: popkin fails on
it in several ways, popkin_fast asks for two individuals.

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
`.grm.N.bin` (the counts) is identical to popkin's in every run. Its kinship values are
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
validation/check_levels.sh target/release/popkin_fast  # every case through the program, every level

# parts 2 and 3 need the originals: build container/original/popkin_original.def, and inside it
validation/public/01_wgs_chr.sh 22 data/               # chromosome 22 with every variant, from the 1000 Genomes server
#   the "common" filesets (kg38_all_chr<N>: the same panel, variants of frequency 0.5% and more) are made by
#   validation/public/01c_build_1000g_panel.sh of https://github.com/fast-genetics/cojo_fast
validation/public/02_prepare.sh data/common_chr data/kg_wgs_chr samples.txt work/
python3 validation/campaign.py --runs validation/public/runs.tsv --root work --out results --bin target/release/popkin_fast --jobs 3
python3 validation/summarise.py identity results
Rscript validation/call_from_r.R target/release/popkin_fast

validation/synthetic/make_cohorts.sh validation/synthetic/cohorts.tsv sim/
python3 validation/campaign.py --runs validation/synthetic/runs_scaling.tsv --root sim --out results_sim --bin target/release/popkin_fast --jobs 6
```

`samples.txt` is the sample table of the panel
(`20130606_g1k_3202_samples_ped_population.txt` of the 1000 Genomes high-coverage collection).
The tables of every run are in `docs/results/`.
