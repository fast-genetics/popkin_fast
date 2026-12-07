// SPDX-License-Identifier: GPL-3.0-or-later
//! The functions of popkin 1.3.23 that work on a finished kinship matrix: `inbr`, `inbr_diag`,
//! `fst`, `pwfst`, `mean_kinship`, `weights_subpops`, `rescale_popkin`, `avg_kinship_subpops`
//! and `popkin_A_min_subpops`, each with R's arithmetic in R's order.
use crate::popkin::{a_min_of, block_means, label_index};
use fast_base::x86;
use fast_rstats::linalg::{self, Matrix};
use fast_rstats::stats::summary;

/// A square matrix of doubles, by columns.
#[derive(Clone, Debug, PartialEq)]
pub struct Sq { pub n: usize, pub d: Vec<f64> }
impl Sq {
    pub fn new(n: usize, d: Vec<f64>) -> Sq { assert_eq!(d.len(), n * n); Sq { n, d } }
    pub fn from_file(path: &str, name: &str) -> Result<Sq, String> {
        let d = crate::io::read_f64(path)?;
        let n = (d.len() as f64).sqrt().round() as usize;
        if n * n != d.len() { return Err(format!("`{name}` must be a square matrix!  ({path} holds {} numbers)", d.len())); }
        Ok(Sq { n, d })
    }
    #[inline(always)]
    pub fn get(&self, r: usize, c: usize) -> f64 { self.d[r + c * self.n] }
    pub fn diag(&self) -> Vec<f64> { (0..self.n).map(|i| self.get(i, i)).collect() }
}

/// `isSymmetric(x)` of a numeric matrix without names, as R 4.3.3 decides it.
pub fn is_symmetric(m: &Sq) -> bool { linalg::is_symmetric(&Matrix::new(m.n, m.n, m.d.clone())) }

/// `validate_kinship`.
pub fn validate(m: &Sq, name: &str) -> Result<(), String> {
    if !is_symmetric(m) { return Err(format!("`{name}` must be a symmetric matrix!")); }
    Ok(())
}

/// `inbr(kinship)`: `2 * diag(kinship) - 1`.
pub fn inbr(k: &Sq) -> Result<Vec<f64>, String> {
    validate(k, "kinship")?;
    Ok(inbr_of_diag(&k.diag()))
}
pub fn inbr_of_diag(diag: &[f64]) -> Vec<f64> { diag.iter().map(|&d| x86::sub(x86::mul(2.0, d), 1.0)).collect() }

/// `inbr_diag(kinship)`: the kinship matrix with inbreeding coefficients on its diagonal.
pub fn inbr_diag(k: &Sq) -> Result<Sq, String> {
    let f = inbr(k)?;
    let mut out = k.clone();
    for (i, v) in f.into_iter().enumerate() { out.d[i + i * k.n] = v; }
    Ok(out)
}

/// `pwfst(kinship)`.
pub fn pwfst(k: &Sq) -> Result<Sq, String> {
    validate(k, "kinship")?;
    let kd = inbr_diag(k)?;
    let f = kd.diag();
    let n = k.n;
    let mut d = Vec::with_capacity(n * n);
    for c in 0..n { for r in 0..n {
        let kk = kd.get(r, c);
        d.push(x86::div(x86::sub(x86::div(x86::add(f[r], f[c]), 2.0), kk), x86::sub(1.0, kk)));
    } }
    Ok(Sq { n, d })
}

/// `x %*% y` of two vectors of the same length (R takes the first as a row and the second as
/// a column): one number.
pub fn dot_r(x: &[f64], y: &[f64]) -> f64 {
    linalg::matprod(&Matrix::row_vector(x), &Matrix::col_vector(y)).expect("vectors of the same length").data[0]
}

/// `w %*% K` of a vector and a square matrix: a row.
pub fn row_times_matrix(w: &[f64], k: &Sq) -> Vec<f64> {
    linalg::matprod(&Matrix::row_vector(w), &Matrix::new(k.n, k.n, k.d.clone())).expect("a vector as long as the matrix").data
}

/// `fst(x, weights, x_local)` where `x` and `x_local` are vectors of inbreeding coefficients.
pub fn fst(x: &[f64], weights: Option<&[f64]>, x_local: Option<&[f64]>) -> Result<f64, String> {
    let mut x = x.to_vec();
    if let Some(l) = x_local {
        if l.len() != x.len() { return Err(format!("the number of individuals differs between inbreeding vector ({}) and local inbreeding vector ({})", x.len(), l.len())); }
        for (v, &b) in x.iter_mut().zip(l) { *v = x86::div(x86::sub(*v, b), x86::sub(1.0, b)); }
    }
    match weights {
        None => Ok(summary::mean(&x)),
        Some(w) => {
            if w.len() != x.len() { return Err(format!("the number of individuals differs between inbreeding vector ({}) and weight vector ({})", x.len(), w.len())); }
            Ok(dot_r(&x, w))
        }
    }
}

/// `mean_kinship(kinship, weights)`.
pub fn mean_kinship(k: &Sq, weights: Option<&[f64]>) -> Result<f64, String> {
    validate(k, "kinship")?;
    match weights {
        None => Ok(summary::mean(&k.d)),
        Some(w) => {
            if w.len() != k.n { return Err(format!("number of individuals in `kinship` and `weights` differ: {} != {}", k.n, w.len())); }
            let total = summary::sum(w, false);
            let w: Vec<f64> = w.iter().map(|&v| x86::div(v, total)).collect();
            Ok(dot_r(&row_times_matrix(&w, k), &w))
        }
    }
}

/// `weights_subpops(subpops, subsubpops)`.
pub fn weights_subpops(subpops: &[String], subsubpops: Option<&[String]>) -> Result<Vec<f64>, String> {
    let (order, idx) = label_index(subpops);
    let k = order.len() as i64;
    match subsubpops {
        None => {
            let mut counts = vec![0i64; order.len()];
            for &g in &idx { counts[g] += 1; }
            Ok(idx.iter().map(|&g| 1.0 / (k * counts[g]) as f64).collect())
        }
        Some(sub) => {
            if sub.len() != subpops.len() { return Err(format!("The length of `subpops` ({}) and `subsubpops` ({}) must match!", subpops.len(), sub.len())); }
            let (sub_order, sub_idx) = label_index(sub);
            let mut sub_counts = vec![0i64; sub_order.len()];
            for &g in &sub_idx { sub_counts[g] += 1; }
            // the distinct (subpopulation, sub-subpopulation) pairs, counted per subpopulation
            let mut pairs = std::collections::HashSet::new();
            let mut per_pop = vec![0i64; order.len()];
            for (&g, &s) in idx.iter().zip(&sub_idx) { if pairs.insert((g, s)) { per_pop[g] += 1; } }
            if pairs.len() != sub_order.len() {
                return Err(format!("The number of unique sub-subpopulations ({}) does not match the total number of sub-subpopulations summed over subpopulations ({}), which implies that there is at least one sub-subpopulation with membership in more than one subpopulation!  This is not allowed since procedure assumes sub-subpopulations are nested within subpopulations!", sub_order.len(), pairs.len()));
            }
            Ok(idx.iter().zip(&sub_idx).map(|(&g, &s)| 1.0 / (k * per_pop[g] * sub_counts[s]) as f64).collect())
        }
    }
}

/// `avg_kinship_subpops(kinship, subpops)`: the labels in order and the K x K means.
pub fn avg_kinship_subpops(k: &Sq, labs: &[String], threads: usize) -> Result<(Vec<String>, Sq), String> {
    validate(k, "kinship")?;
    if labs.len() != k.n { return Err(format!("Number of individuals in `subpops` ({}) and `kinship` ({}) disagree!", labs.len(), k.n)); }
    let (order, means) = block_means(k.n, labs, threads, |r, c| k.get(r, c))?;
    let kk = order.len();
    Ok((order, Sq { n: kk, d: means }))
}

/// `popkin_A_min_subpops(A, subpops)`.
pub fn a_min(a: &Sq, labs: Option<&[String]>, threads: usize) -> Result<f64, String> {
    validate(a, "A")?;
    if let Some(l) = labs { if l.len() != a.n { return Err(format!("Number of individuals in `subpops` ({}) and `kinship` ({}) disagree!", l.len(), a.n)); } }
    a_min_of(a.n, labs, threads, |r, c| a.get(r, c))
}

/// `rescale_popkin(kinship, subpops, min_kinship)`.
pub fn rescale(k: &Sq, labs: Option<&[String]>, min_kinship: Option<f64>, threads: usize) -> Result<Sq, String> {
    validate(k, "kinship")?;
    let min = match min_kinship { Some(v) => v, None => a_min(k, labs, threads)? };
    let den = x86::sub(1.0, min);
    Ok(Sq { n: k.n, d: k.d.iter().map(|&v| x86::div(x86::sub(v, min), den)).collect() })
}
