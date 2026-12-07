# Benchmarks of popkin_fast

Time and memory of popkin 1.3.23 in R, of popkin-suite (the authors' C++ program for
`popkin()`) and of popkin_fast, on the same machine and the same input. Every number can be
made again with the scripts of `validation/` (see [VALIDATION.md](VALIDATION.md), "Running
it"); the tables of all runs are in `docs/results/`.

## How it was measured

* **CPU time** (user plus system, of the whole process, by `/usr/bin/time`) is what is
  compared; wall time and peak memory stand beside it. One thread per program unless a table
  says otherwise.
* **What a run is.** popkin in R: one `Rscript` that opens the fileset with BEDMatrix, calls
  `popkin(X, subpops, want_M = TRUE)` and writes the kinship matrix and M as doubles and as
  GRM files through genio. popkin_fast: one command that reads the same fileset and writes
  the same files. popkin-suite: one command that writes the GRM files (floats only).
* **Machines.** Rented cloud containers; the processor's name is hidden there, so it is
  given by its family: AMD Zen 3 (EPYC Milan, AVX2, no AVX-512) in every campaign (one
  repeated run on a Zen 4 with AVX-512 is in section 5). The data
  were copied to the container's local disk first. Each campaign ran in one container, so
  the programs of a table were on the same machine; times of different campaigns are not
  compared with each other (between such machines, absolute times vary by about 10%).

  | Campaign | Container | Runs at once |
  |---|---|---|
  | 1000 Genomes | 4 cores, AMD Zen 3, Google Cloud eu-west | 3 runs side by side, one thread each; the runs with several threads alone |
  | A whole genome | 8 cores, AMD Zen 3, Azure us-west | one at a time |
  | Simulated cohorts up to 50,000 individuals | 8 cores, AMD Zen 3, Azure ap-northeast | 6 side by side, one thread each; the runs with several threads alone |
  | Simulated cohorts of 100,000 and 200,000 | 16 cores, AMD Zen 3, Azure us-west | one at a time, 16 threads |

* **popkin in R is not run for hours.** Where it would need more than about an hour and a
  half, it was run on the first loci of the same fileset and the time scaled with the number
  of loci (its cost per 1,000 loci is constant: it works chunk by chunk). Such numbers are
  marked "estimate". popkin_fast and popkin-suite were run on everything, except
  popkin-suite on the cohorts of 100,000, which is marked.
* **R's BLAS.** The pinned R uses the reference BLAS, which is what `apt install r-base` and
  CRAN's R give. popkin's time is `crossprod` of a 1,000 x n block, so an R that is linked to
  an optimised, multi-threaded BLAS (OpenBLAS, MKL) is several times faster than the R of
  these tables, at the price of results that depend on that library for `mean_of_ratios`.
  It was not measured here.

## 1. The public campaign: 1000 Genomes, 3,202 people

| Run | Individuals | Loci | Threads | Program | CPU time (s) | Wall time (s) | Peak memory (MB) | CPU time of popkin / of this |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| common21_super | 3,202 | 297,081 | 1 | popkin 1.3.23 in R | 1,355 | 1,375 | 1,329 |  |
| common21_super | 3,202 | 297,081 | 1 | popkin-suite | 23.6 | 24.2 | 46 | 57 |
| common21_super | 3,202 | 297,081 | 1 | popkin_fast --exact | 5.84 | 6.04 | 58 | 232 |
| common21_super | 3,202 | 297,081 | 1 | popkin_fast | 5.73 | 5.95 | 58 | 237 |
| common22_pop | 3,202 | 312,958 | 1 | popkin 1.3.23 in R | 1,435 | 1,456 | 1,329 |  |
| common22_pop | 3,202 | 312,958 | 1 | popkin-suite | 24.8 | 25.5 | 46 | 58 |
| common22_pop | 3,202 | 312,958 | 1 | popkin_fast --exact | 5.91 | 6.14 | 58 | 243 |
| common22_pop | 3,202 | 312,958 | 1 | popkin_fast | 5.76 | 6.04 | 57 | 249 |
| common22_pop_plain | 3,202 | 40,000 | 1 | popkin_fast --exact | 0.88 | 1.00 | 55 |  |
| common22_pop_plain | 3,202 | 40,000 | 1 | popkin_fast | 0.89 | 1.05 | 54 |  |
| common22_pop_plain | 3,202 | 40,000 | 1 | popkin_fast --plain | 4.29 | 4.52 | 43 |  |
| common22_pop_mor | 3,202 | 60,000 | 1 | popkin 1.3.23 in R | 277 | 280 | 970 |  |
| common22_pop_mor | 3,202 | 60,000 | 1 | popkin_fast --exact | 34.5 | 35.6 | 71 | 8 |
| common22_pop_mor | 3,202 | 60,000 | 1 | popkin_fast | 41.7 | 42.7 | 71 | 7 |
| common22_AFR | 893 | 312,958 | 1 | popkin 1.3.23 in R | 117 | 119 | 426 |  |
| common22_AFR | 893 | 312,958 | 1 | popkin-suite | 2.21 | 2.24 | 9 | 53 |
| common22_AFR | 893 | 312,958 | 1 | popkin_fast --exact | 0.68 | 0.71 | 15 | 171 |
| common22_AFR | 893 | 312,958 | 1 | popkin_fast | 0.69 | 0.71 | 16 | 169 |
| common22_AFR_mor | 893 | 312,958 | 1 | popkin 1.3.23 in R | 121 | 125 | 437 |  |
| common22_AFR_mor | 893 | 312,958 | 1 | popkin_fast --exact | 17.6 | 18.9 | 22 | 7 |
| common22_AFR_mor | 893 | 312,958 | 1 | popkin_fast | 15.0 | 15.9 | 21 | 8 |
| common20_nolabs | 3,202 | 477,348 | 1 | popkin 1.3.23 in R | 2,205 | 2,239 | 1,359 |  |
| common20_nolabs | 3,202 | 477,348 | 1 | popkin-suite | 37.8 | 38.8 | 46 | 58 |
| common20_nolabs | 3,202 | 477,348 | 1 | popkin_fast --exact | 8.97 | 9.35 | 59 | 246 |
| common20_nolabs | 3,202 | 477,348 | 1 | popkin_fast | 8.86 | 9.34 | 60 | 249 |
| wgs22_AFR | 893 | 1,066,407 | 1 | popkin 1.3.23 in R | 261 | 265 | 1,137 |  |
| wgs22_AFR | 893 | 1,066,407 | 1 | popkin-suite | 4.99 | 5.06 | 9 | 52 |
| wgs22_AFR | 893 | 1,066,407 | 1 | popkin_fast --exact | 0.93 | 0.95 | 40 | 281 |
| wgs22_AFR | 893 | 1,066,407 | 1 | popkin_fast | 0.92 | 0.93 | 40 | 284 |
| wgs22_AFR_mor | 893 | 200,000 | 1 | popkin 1.3.23 in R | 52.8 | 54.7 | 391 |  |
| wgs22_AFR_mor | 893 | 200,000 | 1 | popkin_fast --exact | 7.56 | 8.73 | 19 | 7 |
| wgs22_AFR_mor | 893 | 200,000 | 1 | popkin_fast | 6.55 | 6.65 | 18 | 8 |
| common22_AMR | 490 | 312,958 | 1 | popkin 1.3.23 in R | 38.0 | 38.2 | 428 |  |
| common22_AMR | 490 | 312,958 | 1 | popkin-suite | 0.78 | 0.79 | 7 | 49 |
| common22_AMR | 490 | 312,958 | 1 | popkin_fast --exact | 0.21 | 0.22 | 15 | 181 |
| common22_AMR | 490 | 312,958 | 1 | popkin_fast | 0.21 | 0.22 | 15 | 181 |
| common22_AMR_mor | 490 | 312,958 | 1 | popkin 1.3.23 in R | 39.3 | 41.2 | 429 |  |
| common22_AMR_mor | 490 | 312,958 | 1 | popkin_fast --exact | 4.95 | 6.50 | 15 | 8 |
| common22_AMR_mor | 490 | 312,958 | 1 | popkin_fast | 4.93 | 6.40 | 16 | 8 |
| wgs22_AMR_mor | 490 | 200,000 | 1 | popkin 1.3.23 in R | 15.2 | 16.7 | 348 |  |
| wgs22_AMR_mor | 490 | 200,000 | 1 | popkin_fast --exact | 1.45 | 1.96 | 11 | 10 |
| wgs22_AMR_mor | 490 | 200,000 | 1 | popkin_fast | 1.46 | 1.68 | 11 | 10 |
| wgs22_AMR | 490 | 1,066,407 | 1 | popkin 1.3.23 in R | 78.8 | 80.3 | 1,021 |  |
| wgs22_AMR | 490 | 1,066,407 | 1 | popkin-suite | 1.38 | 1.57 | 7 | 57 |
| wgs22_AMR | 490 | 1,066,407 | 1 | popkin_fast --exact | 0.34 | 0.36 | 40 | 232 |
| wgs22_AMR | 490 | 1,066,407 | 1 | popkin_fast | 0.35 | 0.35 | 40 | 225 |
| common22_EAS | 585 | 312,958 | 1 | popkin 1.3.23 in R | 36.3 | 38.6 | 430 |  |
| common22_EAS | 585 | 312,958 | 1 | popkin-suite | 0.70 | 0.71 | 8 | 52 |
| common22_EAS | 585 | 312,958 | 1 | popkin_fast --exact | 0.24 | 0.52 | 15 | 151 |
| common22_EAS | 585 | 312,958 | 1 | popkin_fast | 0.23 | 0.23 | 15 | 158 |
| common22_EAS_mor | 585 | 312,958 | 1 | popkin 1.3.23 in R | 37.0 | 37.2 | 428 |  |
| common22_EAS_mor | 585 | 312,958 | 1 | popkin_fast --exact | 4.38 | 4.63 | 15 | 8 |
| common22_EAS_mor | 585 | 312,958 | 1 | popkin_fast | 4.10 | 4.17 | 15 | 9 |
| wgs22_EAS_mor | 585 | 200,000 | 1 | popkin 1.3.23 in R | 15.5 | 17.1 | 351 |  |
| wgs22_EAS_mor | 585 | 200,000 | 1 | popkin_fast --exact | 1.65 | 2.10 | 13 | 9 |
| wgs22_EAS_mor | 585 | 200,000 | 1 | popkin_fast | 1.66 | 1.71 | 13 | 9 |
| common22_EUR | 633 | 312,958 | 1 | popkin 1.3.23 in R | 46.9 | 47.7 | 435 |  |
| common22_EUR | 633 | 312,958 | 1 | popkin-suite | 0.94 | 0.96 | 8 | 50 |
| common22_EUR | 633 | 312,958 | 1 | popkin_fast --exact | 0.28 | 0.29 | 15 | 167 |
| common22_EUR | 633 | 312,958 | 1 | popkin_fast | 0.28 | 0.28 | 15 | 167 |
| wgs22_EAS | 585 | 1,066,407 | 1 | popkin 1.3.23 in R | 81.5 | 83.9 | 1,055 |  |
| wgs22_EAS | 585 | 1,066,407 | 1 | popkin-suite | 1.39 | 1.40 | 8 | 59 |
| wgs22_EAS | 585 | 1,066,407 | 1 | popkin_fast --exact | 0.39 | 0.39 | 40 | 209 |
| wgs22_EAS | 585 | 1,066,407 | 1 | popkin_fast | 0.38 | 0.39 | 40 | 214 |
| common22_EUR_mor | 633 | 312,958 | 1 | popkin 1.3.23 in R | 49.1 | 51.3 | 430 |  |
| common22_EUR_mor | 633 | 312,958 | 1 | popkin_fast --exact | 5.71 | 7.32 | 15 | 9 |
| common22_EUR_mor | 633 | 312,958 | 1 | popkin_fast | 6.01 | 7.01 | 16 | 8 |
| wgs22_EUR_mor | 633 | 200,000 | 1 | popkin 1.3.23 in R | 18.9 | 19.8 | 354 |  |
| wgs22_EUR_mor | 633 | 200,000 | 1 | popkin_fast --exact | 2.00 | 2.22 | 14 | 9 |
| wgs22_EUR_mor | 633 | 200,000 | 1 | popkin_fast | 1.91 | 1.95 | 14 | 10 |
| wgs22_EUR | 633 | 1,066,407 | 1 | popkin 1.3.23 in R | 98.8 | 102 | 1,067 |  |
| wgs22_EUR | 633 | 1,066,407 | 1 | popkin-suite | 1.71 | 1.74 | 8 | 58 |
| wgs22_EUR | 633 | 1,066,407 | 1 | popkin_fast --exact | 0.45 | 0.45 | 40 | 220 |
| wgs22_EUR | 633 | 1,066,407 | 1 | popkin_fast | 0.43 | 0.44 | 40 | 230 |
| common22_SAS | 601 | 312,958 | 1 | popkin 1.3.23 in R | 42.2 | 44.5 | 433 |  |
| common22_SAS | 601 | 312,958 | 1 | popkin-suite | 0.83 | 0.99 | 8 | 51 |
| common22_SAS | 601 | 312,958 | 1 | popkin_fast --exact | 0.27 | 0.29 | 15 | 156 |
| common22_SAS | 601 | 312,958 | 1 | popkin_fast | 0.27 | 0.27 | 15 | 156 |
| common22_SAS_mor | 601 | 312,958 | 1 | popkin 1.3.23 in R | 42.9 | 44.8 | 428 |  |
| common22_SAS_mor | 601 | 312,958 | 1 | popkin_fast --exact | 5.03 | 5.81 | 15 | 9 |
| common22_SAS_mor | 601 | 312,958 | 1 | popkin_fast | 5.30 | 5.50 | 15 | 8 |
| wgs22_SAS_mor | 601 | 200,000 | 1 | popkin 1.3.23 in R | 18.7 | 20.4 | 350 |  |
| wgs22_SAS_mor | 601 | 200,000 | 1 | popkin_fast --exact | 2.02 | 2.48 | 13 | 9 |
| wgs22_SAS_mor | 601 | 200,000 | 1 | popkin_fast | 1.94 | 2.17 | 12 | 10 |
| wgs22_SAS | 601 | 1,066,407 | 1 | popkin 1.3.23 in R | 97.4 | 100 | 1,044 |  |
| wgs22_SAS | 601 | 1,066,407 | 1 | popkin-suite | 1.69 | 1.71 | 8 | 58 |
| wgs22_SAS | 601 | 1,066,407 | 1 | popkin_fast --exact | 0.44 | 0.44 | 40 | 221 |
| wgs22_SAS | 601 | 1,066,407 | 1 | popkin_fast | 0.43 | 0.42 | 40 | 226 |
| wgs22_pop | 3,202 | 1,066,407 | 1 | popkin 1.3.23 in R | 4,899 | 4,971 | 2,226 |  |
| wgs22_pop | 3,202 | 1,066,407 | 1 | popkin-suite | 84.2 | 86.0 | 46 | 58 |
| wgs22_pop | 3,202 | 1,066,407 | 1 | popkin_fast --exact | 6.91 | 7.81 | 53 | 709 |
| wgs22_pop | 3,202 | 1,066,407 | 1 | popkin_fast | 7.02 | 8.11 | 53 | 698 |

**Totals over the runs that were made in R.** Default estimator (14 runs): popkin 3.0 h of CPU time, popkin_fast 31.6 s (342 times less; per run 156 to 698 times), `--exact` 31.9 s. `mean_of_ratios` (11 runs): popkin 11 min, popkin_fast 90.5 s (7.6 times less; per run 6.6 to 10.4). Against popkin-suite, popkin_fast used 3.0 to 12.0 times less CPU time.

The two modes take the same time: they run the same kernels. Peak memory: popkin in R 0.4 to 1.4 GB here (it grows with the square of the number of individuals: section 3), popkin_fast and popkin-suite tens of megabytes.

**The known hard case** for popkin is sequencing data: every variant of a chromosome for all 3,202 people (`wgs22_pop`) took popkin 82 min and popkin_fast 7.02 s. Most of the 1.07 million loci are rare, and popkin_fast visits only the pairs of their carriers.

## 2. A whole genome

All 22 chromosomes of the 3,202 people as one fileset, with the labels of the 26 populations: the analysis as a study runs it. popkin in R was not run: its time is its measured cost per locus on chromosome 22 of the same set (section 1) times the number of loci, and is an estimate.

| Fileset | Loci | Threads | Program | CPU time | Wall time | Peak memory (MB) |
|---|---:|---:|---|---:|---:|---:|
| common variants | 20,548,664 | 1 | popkin in R (estimate) | 26.2 h | | |
| common variants | 20,548,664 | 1 | popkin_fast | 434 s | 441 s | 745 |
| common variants | 20,548,664 | 1 | popkin-suite | 32 min | 33 min | 46 |
| common variants | 20,548,664 | 8 | popkin_fast | 11 min | 140 s | 745 |
| common variants | 20,548,664 | 8 | popkin-suite | 79 min | 10 min | 47 |
| every variant | 70,682,995 | 1 | popkin in R (estimate) | 3.8 days | | |
| every variant | 70,682,995 | 1 | popkin_fast | 575 s | 585 s | 2,328 |
| every variant | 70,682,995 | 8 | popkin_fast | 17 min | 245 s | 2,328 |
| every variant | 70,682,995 | 8 | popkin-suite | 3.6 h | 28 min | 47 |

The build that was timed read the table of variants into memory to count its lines, which is most of its peak memory here; the released build counts them in pieces. Measured again with it on the common variants, in another container of the same kind: 74 MB with 1 and with 8 threads, in the same time.

## 3. As the cohort grows (simulated)

The cohorts are made by `validation/synthetic/simulate.py` from a seed: 10 subpopulations
with FST 0.1, 30% of the individuals admixed, 20% in families of eight over three
generations (parents and children, siblings, grandparents, uncles and aunts, first cousins)
and one in a thousand a copy of another individual, so that the kinship values range from 0
to 0.5 as in a real cohort. "Common" draws allele frequencies between 5% and 50% (a
genotyping array); "sequencing" draws them with a density proportional to 1/frequency, so
that most variants are rare. They support claims about time and memory only.

### Individuals

100,000 loci, one thread. From 10,000 individuals on popkin in R was run on the first 10,000 or 2,000 loci and scaled (estimate); its memory is as measured there.

**Common variants**

| Individuals | popkin in R | popkin-suite | popkin_fast | R / popkin_fast | Memory: R | popkin-suite | popkin_fast |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 58.6 s | 1.11 s | 0.46 s | 127 | 0.3 GB | 10 MB | 12 MB |
| 2,000 | 219 s | 3.94 s | 1.61 s | 136 | 0.5 GB | 22 MB | 25 MB |
| 5,000 | 22 min | 24.1 s | 10.2 s | 129 | 2.0 GB | 103 MB | 85 MB |
| 10,000 | 91 min (estimate) | 91.2 s | 39.9 s | 137 | 7.6 GB | 391 MB | 263 MB |
| 20,000 | 6.7 h (estimate) | 359 s | 157 s | 154 | 29.8 GB | 1,538 MB | 902 MB |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_n_common_time-dark.svg">
  <img alt="CPU time by number of individuals, 100,000 common loci: popkin in R, popkin-suite and popkin_fast" src="img/bench_n_common_time-light.svg" width="760">
</picture>

**The frequencies of sequencing**

| Individuals | popkin in R | popkin-suite | popkin_fast | R / popkin_fast | Memory: R | popkin-suite | popkin_fast |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 42.7 s | 0.88 s | 0.28 s | 153 | 0.3 GB | 10 MB | 14 MB |
| 2,000 | 147 s | 2.78 s | 0.79 s | 186 | 0.5 GB | 22 MB | 28 MB |
| 5,000 | 14 min | 15.7 s | 3.88 s | 218 | 2.0 GB | 103 MB | 91 MB |
| 10,000 | 57 min (estimate) | 57.1 s | 16.6 s | 205 | 7.6 GB | 391 MB | 285 MB |
| 20,000 | 4.4 h (estimate) | 216 s | 53.7 s | 292 | 29.8 GB | 1,538 MB | 944 MB |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_n_seq_time-dark.svg">
  <img alt="CPU time by number of individuals, 100,000 loci with the frequencies of sequencing: popkin in R, popkin-suite and popkin_fast" src="img/bench_n_seq_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_n_common_memory-dark.svg">
  <img alt="Peak memory by number of individuals: popkin in R, popkin-suite and popkin_fast" src="img/bench_n_common_memory-light.svg" width="760">
</picture>

All three grow with the square of the number of individuals. popkin in R holds several n x n matrices of doubles (30 GB at 20,000 individuals); popkin_fast holds 4 bytes per pair (0.9 GB at 20,000), popkin-suite 8.

### Loci

5,000 individuals, the frequencies of sequencing, one thread.

| Loci | popkin in R | popkin-suite | popkin_fast | R / popkin_fast |
|---|---:|---:|---:|---:|
| 10,000 loci | 92.4 s | 2.01 s | 0.85 s | 109 |
| 100,000 loci | 14 min | 15.7 s | 3.88 s | 218 |
| 1,000,000 loci | not run | 151 s | 32.5 s |  |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_m_time-dark.svg">
  <img alt="CPU time by number of loci, 5,000 individuals: popkin in R, popkin-suite and popkin_fast" src="img/bench_m_time-light.svg" width="760">
</picture>

### Missing genotypes

5,000 individuals, 100,000 loci, one thread. popkin computes a second matrix product for every chunk that has a missing genotype, so any rate above zero doubles its time; popkin_fast lists the few individuals that miss a locus.

| Missing genotypes | popkin in R | popkin-suite | popkin_fast | R / popkin_fast |
|---|---:|---:|---:|---:|
| common, none | 22 min | 24.1 s | 10.2 s | 129 |
| common, 0.1% | 43 min | 35.7 s | 9.71 s | 267 |
| common, 1% | 43 min | 35.6 s | 10.1 s | 257 |
| common, 5% | 43 min | 35.0 s | 15.2 s | 170 |
| sequencing, none | 14 min | 15.7 s | 3.88 s | 218 |
| sequencing, 1% | 27 min | 23.8 s | 4.60 s | 353 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_missing_time-dark.svg">
  <img alt="CPU time by share of missing genotypes: popkin in R, popkin-suite and popkin_fast" src="img/bench_missing_time-light.svg" width="760">
</picture>

### `mean_of_ratios`

5,000 individuals, the first 20,000 common loci, one thread.

| Cohort | popkin in R | popkin-suite | popkin_fast | R / popkin_fast |
|---|---:|---:|---:|---:|
| no missing genotype | 269 s | - | 43.2 s | 6 |
| 1% missing | 13 min | - | 84.6 s | 9 |

### Threads

100,000 loci, each run alone on 8 cores. CPU time is what the run costs, wall time what the user waits.

| Cohort | Threads | Program | Wall time | CPU time | Peak memory (MB) |
|---|---:|---|---:|---:|---:|
| common, 10,000 individuals | 1 | popkin_fast | 39.4 s | 37.6 s | 263 |
| common, 10,000 individuals | 1 | popkin-suite | 89.8 s | 88.2 s | 391 |
| common, 10,000 individuals | 2 | popkin_fast | 21.9 s | 38.9 s | 263 |
| common, 10,000 individuals | 2 | popkin-suite | 69.1 s | 94.9 s | 391 |
| common, 10,000 individuals | 4 | popkin_fast | 12.3 s | 38.1 s | 264 |
| common, 10,000 individuals | 4 | popkin-suite | 42.7 s | 108 s | 391 |
| common, 10,000 individuals | 8 | popkin_fast | 8.31 s | 40.2 s | 279 |
| common, 10,000 individuals | 8 | popkin-suite | 25.3 s | 135 s | 391 |
| sequencing, 10,000 individuals | 2 | popkin_fast | 8.56 s | 12.8 s | 285 |
| sequencing, 10,000 individuals | 2 | popkin-suite | 43.1 s | 58.7 s | 391 |
| sequencing, 10,000 individuals | 4 | popkin_fast | 5.72 s | 12.9 s | 286 |
| sequencing, 10,000 individuals | 4 | popkin-suite | 26.9 s | 67.0 s | 391 |
| sequencing, 10,000 individuals | 8 | popkin_fast | 5.00 s | 14.0 s | 285 |
| sequencing, 10,000 individuals | 8 | popkin-suite | 15.9 s | 82.6 s | 391 |
| common, 50,000 individuals | 8 | popkin_fast | 137 s | 15 min | 6,416 |
| common, 50,000 individuals | 8 | popkin-suite | 545 s | 36 min | 9,558 |
| sequencing, 50,000 individuals | 8 | popkin_fast | 51.0 s | 256 s | 6,465 |
| sequencing, 50,000 individuals | 8 | popkin-suite | 320 s | 20 min | 9,558 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_threads_wall-dark.svg">
  <img alt="Wall time by number of threads, 10,000 individuals: popkin-suite and popkin_fast" src="img/bench_threads_wall-light.svg" width="760">
</picture>

### A cohort of population size

100,000 and 200,000 simulated individuals with 16 threads on 16 cores. popkin in R cannot be run at this size (it would need about 0.8 TB of memory at 100,000). popkin-suite was run on the first 10,000 loci of the cohorts of 100,000; with labels its kinship values are wrong at this size (VALIDATION.md, "popkin-suite"), so its rows are times only.

| Cohort | Loci | Program | Wall time, 16 threads | CPU time | Peak memory |
|---|---:|---|---:|---:|---:|
| 100,000, common | 100,000 | popkin_fast | 309 s | 71 min | 31 GB |
| 100,000, common, the first 10,000 loci | 10,000 | popkin_fast | 86.2 s | 14 min | 31 GB |
| 100,000, common, the first 10,000 loci | 10,000 | popkin-suite | 259 s | 18 min | 37 GB |
| 100,000, sequencing | 100,000 | popkin_fast | 125 s | 22 min | 31 GB |
| 100,000, sequencing, the first 10,000 loci | 10,000 | popkin_fast | 63.5 s | 507 s | 31 GB |
| 100,000, sequencing, the first 10,000 loci | 10,000 | popkin-suite | 189 s | 588 s | 37 GB |
| 100,000, common, 0.5% missing | 100,000 | popkin_fast | 305 s | 70 min | 50 GB |
| 200,000, common | 100,000 | popkin_fast | 20 min | 4.6 h | 123 GB |

This is the size a single machine can hold: the matrix of 200,000 individuals is 80 GB in memory and 80 GB per GRM file. A cohort of several hundred thousand needs the matrix in parts, which popkin_fast does not have (popkin-suite's `--parallel` does).

## 4. When popkin itself is fine

For a few hundred individuals and a few thousand loci in an R session (the vignette's
example: 159 individuals, 5,000 loci) popkin takes a tenth of a second, and starting another
program gains nothing (section 6). The gain becomes worth having from about a thousand individuals and
a hundred thousand loci (a minute in R), and decides whether the analysis is done at all
from a few thousand individuals with sequencing data (hours to days in R).

## 5. Where popkin-suite is the better choice

* It can compute the matrix in parts on several machines (`--parallel`) and has
  `popkinpca` for the eigenvectors of very large cohorts; popkin_fast has neither.
* **On a processor with AVX-512 the gap is small.** Both programs use AVX-512 where the
  processor has it, and popkin-suite gains far more from it. The campaigns ran on processors
  without it, but the cloud restarted the whole-genome campaign in a container with an AMD
  Zen 4, and one run was repeated there before it was stopped: the 22 chromosomes of common
  variants, one thread, popkin_fast 269 s of CPU time (434 s with AVX2), popkin-suite 397 s
  (1,927 s with AVX2). So 1.5 times less instead of 4.4. popkin_fast's AVX-512 kernel gives
  the same bits (the tests ran on such a processor in CI) but was not tuned on one.

In every run popkin_fast used less CPU time than popkin-suite (2.3 to 12.0 times less on one thread with AVX2, 1.5 with AVX-512),
and its values are popkin's doubles where popkin-suite's are single precision (VALIDATION.md).

## 6. Called from R

`popkin_fast()` of `r/popkin_fast.R` against `popkin()` in one R session, one thread, the
value compared with `identical()` (`validation/bench_call.R`). For a fileset the function
starts the program and reads the matrix back; for a matrix in memory it first writes a
temporary fileset in R, which is most of its time there.

| Input | Given as | Individuals | Loci | popkin(): CPU s | popkin_fast(): CPU s | Identical |
|---|---|---:|---:|---:|---:|---|
| vignette example | fileset (BEDMatrix) | 159 | 5,000 | 0.10 | 0.06 | yes |
| vignette example | matrix in memory | 159 | 5,000 | 0.08 | 0.15 | yes |
| 1000 Genomes, Europeans | fileset (BEDMatrix) | 633 | 50,000 | 7.13 | 0.10 | yes |
| 1000 Genomes, Europeans | matrix in memory | 633 | 50,000 | 6.66 | 1.35 | yes |
| 1000 Genomes, everyone, 5,000 loci | fileset (BEDMatrix) | 3,202 | 5,000 | 24.7 | 0.38 | yes |
| 1000 Genomes, everyone, 5,000 loci | matrix in memory | 3,202 | 5,000 | 24.4 | 1.09 | yes |
| 1000 Genomes, everyone | fileset (BEDMatrix) | 3,202 | 20,000 | 97.3 | 0.58 | yes |
| 1000 Genomes, everyone | matrix in memory | 3,202 | 20,000 | 98.0 | 2.63 | yes |

The command line stays the main route for a large job; from R the gain is the same once the
genotypes are in a fileset.

