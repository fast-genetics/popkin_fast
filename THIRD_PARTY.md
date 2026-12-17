# Third-party work this tool is built on

popkin_fast is distributed under the GNU General Public License, version 3 or (at your
option) any later version (see `LICENSE`). It follows the code of the original operation for
operation. This file lists, per source file, what was followed.

## popkin 1.3.23 (GPL-3, Alejandro Ochoa and John D. Storey)

https://github.com/StoreyLab/popkin, the release 1.3.23 on CRAN (6 January 2023). The method:
Ochoa A, Storey JD. Estimating FST and kinship for arbitrary population structures.
PLoS Genetics 17(1): e1009241 (2021). doi:10.1371/journal.pgen.1009241

* `src/popkin.rs`: `R/popkin.R`, `R/popkin_A.R` (the chunks, the fixed loci, the counts M),
  `R/popkin_A_min_subpops.R`, `R/avg_kinship_subpops.R`.
* `src/mor.rs`: the `mean_of_ratios` branch of `R/popkin_A.R`.
* `src/stats.rs`: `R/inbr.R`, `R/inbr_diag.R`, `R/fst.R`, `R/pwfst.R`, `R/mean_kinship.R`,
  `R/weights_subpops.R`, `R/rescale_popkin.R`, `R/validate_kinship.R`.
* `r/popkin_fast.R`: argument checks and locus chunk sizes from `R/popkin.R`,
  `R/popkin_A.R`, `R/get_mem_lim.R` and `R/solve_m_mem_lim.R`.
* `examples/hgdp_subset.*`: the sample data `hgdp_subset` of the package (which took it from
  the Bioconductor package lfa: a subset of the Human Genome Diversity Project), written as a
  PLINK fileset.

## popkin-suite (GPL-3, Alejandro Ochoa)

https://github.com/OchoaLab/popkin-suite, commit `040f63a` (11 March 2026), the authors' C++
program for `popkin()`.

* `src/run.rs`, `src/main.rs`: the options `-i`, `-o`, `-l`, `-s`, `-c`, `-d`, `-t` and the
  output files (`.grm.bin`, `.grm.N.bin`, `.grm.id`, `.Amin.txt`) are its interface, and the
  meaning of `--subset` is the one of its reference script `tests/popkin.R`. No code of its
  kernels is followed: the bit counts of `src/kernel.rs` were written from popkin's formula.

## BEDMatrix 2.0.4 and genio 1.1.2

* `src/bed.rs` reads a PLINK fileset as BEDMatrix (MIT, Alexander Grueneberg and Gustavo de
  los Campos) hands it to popkin: the dosage of the first allele, and the names of the
  individuals as family and individual joined by `_` (in `r/popkin_fast.R`).
* `src/io.rs` writes GCTA's GRM files as `genio::write_grm` does (GPL-3, Alejandro Ochoa).

## What comes through fast_core

R's own arithmetic is that of [fast_core](https://github.com/fast-genetics/fast_core)
(GPL-3.0-or-later), whose `THIRD_PARTY.md` holds the notices of what it follows:

* `fast_base`, `fast_rstats`, `fast_rlib`: R 4.3.3 (GPL-2 or later, the R Core Team and
  contributors): sums and means in long double, `min`, `%*%` with the reference BLAS
  (BSD-3-Clause, the LAPACK authors), `isSymmetric`, `signif`, numbers as text.
* `fast_libm` (through `fast_rlib`): `log10` of the GNU C Library 2.39
  (LGPL-2.1-or-later), for `signif`.
