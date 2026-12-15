# Notes on popkin 1.3.23

What a result of popkin rests on, where popkin stops or returns NA without reason (and what
popkin_fast does there), and what else was learned while reproducing it. File names are those
of the package's source.

## What a result rests on

`popkin(X, subpops)` is three steps.

1. `popkin_A` walks the loci in chunks of 1,000 (`m_chunk_max`; fewer when memory is short,
   see below). In a chunk it computes each locus's allele frequency `p = rowMeans(x) / 2`
   over the observed genotypes and drops the loci with `p (1 - p) = 0` (fixed: every observed
   genotype the same homozygote). It centres the genotypes at 1, sets missing ones to 0, and
   adds `crossprod` of the chunk to `A` and the number of loci both individuals have to `M`.
   At the end `A <- A / M - 1`.
2. `popkin_A_min_subpops` takes the smallest element of `A` below the diagonal, or, with
   `subpops`, the smallest mean of `A` over a pair of subpopulations (`mean()` of each block).
3. `kinship <- 1 - A / A_min`.

**The default estimator is integer arithmetic.** A centred genotype is -1, 0 or 1, so every
cross product is a whole number, exact in a double, and the sum over all loci is exact
whatever the order, the chunk size, the BLAS or the number of threads. Two R installations
with different BLAS libraries give identical results (checked with the reference BLAS and
OpenBLAS). popkin_fast counts the same whole numbers from bits: for two individuals,
`sum (x_j - 1)(x_k - 1) = [both homozygous] - 2 [both homozygous and different]`. The only
floating-point operations are `A / M - 1`, the means of step 2 (long double, two passes, as
R's `mean()`) and `1 - A / A_min`, each done once per pair in R's order.

**`mean_of_ratios = TRUE` is floating-point arithmetic in a fixed order.** Each locus gets the
weight `v = 1 / sqrt(p (1 - p))`, the genotypes become `(x - 1) v`, and `crossprod` (the
routine `dsyrk` of the BLAS) sums, for every pair, the products over the loci of the chunk
from the first to the last. A product is `+v*v`, `-v*v` or 0, the same rounded number for
every pair. The result depends on the BLAS (the reference BLAS sums in this order; an
optimised one does not) and on the chunk size. popkin_fast reproduces R with the reference
BLAS and chunks of 1,000; `--m-chunk` gives another chunk size.

**The chunk size depends on free memory.** `popkin_A` asks the system for its free memory
(`/proc/meminfo`; 1 GB is assumed where that fails, on macOS and Windows) and takes fewer
than 1,000 loci per chunk when 70% of it is less than about 8 n^2 + 12,000 n bytes, n the
number of individuals (30 GB of free memory for 50,000 individuals). With the default
estimator this changes nothing; with `mean_of_ratios` it changes last digits, so a
`mean_of_ratios` result of popkin is reproducible only on a machine with that much memory.

**`M` has names only when a genotype was missing.** With `want_M = TRUE`, `M` carries the
individuals' names if some chunk had a missing genotype (it is then a sum with a cross
product, which has names) and no names otherwise. `popkin_fast()` in R reproduces this.

## What is reported to popkin's maintainers

Checked on 14 December 2026: the head of StoreyLab/popkin is `a5d45b5` (27 January 2026),
version 1.3.25.9000; the release on CRAN is 1.3.23 (7 January 2023), the version pinned here.
The seven issues of the repository were read; one, #6, is error 1.

| Error | Mark |
|---|---|
| 1. A locus without any observed genotype stops popkin | already reported by others: StoreyLab/popkin#6 |
| 2. One locus left in a chunk stops popkin | not reported: a stop |
| 3. With `mean_of_ratios`, a whole matrix of NA | reported: <https://github.com/StoreyLab/popkin/issues/8> |

The rule is in the port-tool skill (`references/UPSTREAM_REPORT.md`). Error 3 was reported on
15 December 2026, from a maintainer's account, after the maintainer approved it. Its suggested
fix (a locus without data dropped with the fixed loci) also ends the stop of error 1, and the
report says so.

## Errors of popkin that are fixed here

The default mode of popkin_fast gives a result in these three cases and says so in a `Note:`
line; `--exact` does what popkin does.

### 1. A locus without any observed genotype stops popkin

`R/popkin_A.R`: `Vi <- rowMeans(Xi, na.rm = TRUE) / 2` is NaN for a locus where every genotype
is missing, `indexes_not_fixed <- Vi > 0` is NA there, and `if (any(!indexes_not_fixed))` is
then NA unless the same chunk has a fixed locus: R stops with

    Error in if (any(!indexes_not_fixed)) { : missing value where TRUE/FALSE needed

Whether popkin stops therefore depends on what else is among the 1,000 loci around the empty
one. The bundled case `allna_nofixed_rom` shows it: 1,500 loci of 16 individuals, locus 1,200
without genotypes, no fixed locus in its chunk. In `allna_withfixed_rom` locus 1,300 is
fixed, and popkin runs: the empty locus is indexed with NA, becomes a row of NA, counts for
no pair, and the result is the one without it. popkin_fast drops a locus without genotypes
like a fixed one, which gives that same result in both cases.

Such loci are easy to get: a variant table cut to a subset of the individuals, or a merge of
two genotyping arrays.

**Upstream:** already reported by others: StoreyLab/popkin#6 (November 2023, open), with this
message; popkin's maintainer named the cause there (a locus with every value missing) and
advised filtering. Not reported again. The lines are unchanged on the default branch
(`a5d45b5`, version 1.3.25.9000).

### 2. One locus left in a chunk stops popkin

`R/popkin_A.R`: `Xi <- Xi[indexes_not_fixed, ]` has no `drop = FALSE`. When a chunk has
fixed loci and exactly one locus is left, the matrix becomes a vector, its cross product is
1 x 1, and the sum with `A` stops with

    Error in A + crossprod(Xi) : non-conformable arrays

The bundled cases `oneleft_rom` (1,002 loci: the last chunk has two, one of them fixed) and
`n5_m2_rom` show it. It needs a chunk with fixed loci and a single polymorphic one: the last
chunk when the number of loci is just above a multiple of 1,000, or a chunk of rare variants
in a small sample. popkin_fast takes the locus like every other.

**Upstream:** not reported: a stop, with R's message; no wrong number is returned. The line
is unchanged on the default branch.

### 3. With `mean_of_ratios`, a locus without genotypes can turn the whole matrix to NA

In the case of error 1 where popkin runs (a fixed locus in the same chunk), the row of NA has
the weight NA, `crossprod((!is.na(Xi)) * Vi)` is NA in every element, and so are `A` and the
kinship matrix (bundled case `allna_withfixed_mor`). popkin_fast drops the locus.

**Upstream:** reported: <https://github.com/StoreyLab/popkin/issues/8> (15 December 2026).
A matrix of NA returned without a stop or a warning, through a
documented option (rule 1). StoreyLab/popkin#6 is about the stop of error 1 on the default
estimator and does not name this; the report links it. The lines are unchanged on the default
branch.

## What is odd but intended, and reproduced in both modes

* **A pair of individuals that share no locus** (`M = 0`) has `A = NaN`; the minimum is then
  NaN and so is every element of the kinship matrix (bundled case `neverjoint_rom`).
* **One subpopulation only** stops with `At least two subpopulations are required (K = 1)!`.
  popkin finds this after all loci were read; the default mode of popkin_fast says it at the
  start.
* **Fixed loci are found from all individuals of the file.** A locus that is polymorphic
  only among people who are later dropped still counts. popkin-suite's `--subset` (and
  `-s` here) keeps this on purpose.
* **`fst()` with weights does not check that they sum to 1**, and `mean_kinship()` rescales
  them.

## One individual

popkin fails in several ways on a single individual, depending on which loci are
heterozygous. popkin_fast asks for at least two individuals in both modes, with its own
message. This is the one place where `--exact` does not give popkin's message.

## popkin-suite

The authors' C++ program computes the same estimator in single precision. Its counts are
exact (up to 16.7 million per pair, so up to about 8 million loci), and its `M` file was
identical to popkin's and to popkin_fast's in every run that was compared. Its kinship values
are not popkin's:

* **Without labels** they agree with popkin's to single precision (the largest difference on
  chromosome 20 of 1000 Genomes, 3,202 people: 7e-8).
* **With labels the difference grows with the size of the subpopulations.** The minimum is
  the largest mean of the counts over a pair of subpopulations, and popkin-suite adds the
  counts of all pairs of a block into one `float` (`Amin_labs` in `src/popkin_core.cpp`). A
  float holds 24 bits: once the sum is some millions of times a typical count, adding one more
  count rounds it, and in the end hardly changes the sum. The mean comes out too small, and
  since every kinship value is `1 - A / A_min`, all of them shift. Measured against
  popkin_fast (which is identical to popkin wherever popkin could be run, up to 20,000
  individuals):

  | Individuals | Largest subpopulation | Largest difference in kinship |
  |---:|---:|---:|
  | 3,202 (1000 Genomes, 26 populations) | 179 | 2e-6 |
  | 3,202 (1000 Genomes, 5 superpopulations) | 893 | 1e-4 |
  | 10,000 (simulated, 10 subpopulations) | 1,000 | 0.003 to 0.006 |
  | 20,000 | 2,000 | 0.02 |
  | 100,000 | 10,000 | 0.1 to 0.28 |

  A kinship of 0.25 is a parent and child, so at 100,000 individuals with labels the values
  are not usable. `.Amin.txt` shows it: its six digits differ from popkin's from a few
  thousand individuals on. Running popkin-suite without labels avoids the sum (the minimum is
  then the largest single count, which is exact), at the price of the estimate the labels
  are there to improve.

popkin_fast writes the floats that R's doubles round to, which is what `genio::write_grm`
writes for popkin's matrix.
