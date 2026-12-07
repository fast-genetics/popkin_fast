// SPDX-License-Identifier: GPL-3.0-or-later
//! The number of the file `.Amin.txt`, which popkin-suite's reference script writes as
//! `as.character(signif(A_min))`.

/// `as.character(signif(x))`.
pub fn signif_text(x: f64) -> String { fast_rstats::text::as_character(fast_rlib::nmath::signif(x, 6.0)) }
