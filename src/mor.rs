// SPDX-License-Identifier: GPL-3.0-or-later
//! popkin_A with `mean_of_ratios = TRUE`: sums of doubles, in the order of R and of the
//! reference BLAS.
//!
//! For a chunk of loci (1,000 unless `m_chunk_max` says otherwise) popkin computes, per
//! retained locus, p = rowMeans(x) / 2 (the mean in long double), the variance p (1 - p) and
//! the weight v = 1 / sqrt(variance); the genotypes become (x - 1) v, with 0 where one is
//! missing; and
//!     A <- A - sum(v^2)                       (a chunk without missing genotypes; long double)
//!     A <- A - crossprod((!is.na(x)) * v)     (a chunk with one)
//!     A <- A + crossprod((x - 1) v)
//! `crossprod` is `dsyrk` of the reference BLAS: for every pair, the products summed over the
//! loci of the chunk from the first to the last, in double. A product is +v^2, -v^2 or 0 (the
//! same rounded v * v for every pair), so the sum of a pair is its loci taken in order, and
//! the pairs can be taken in any order and in tiles: that is all that is done differently here.
use crate::bed::{self, Fileset};
use crate::kernel::{tri, Level};
use crate::popkin::{Chunks, Estimate, Loci, MissAcc, Opts, Sums};
use fast_base::f80::F80;
use fast_base::ld;
use std::sync::atomic::{AtomicUsize, Ordering};

/// individuals per tile
const T: usize = 64;

/// acc[j][k] += sum over the loci, in order, of (yj[l][j] * w[l]) * yk[l][k].
#[inline(always)]
fn tile_generic(yj: &[f64], yk: &[f64], w: &[f64], acc: &mut [f64]) {
    for (l, &wl) in w.iter().enumerate() {
        let rj = &yj[l * T..(l + 1) * T];
        let rk: &[f64; T] = yk[l * T..(l + 1) * T].try_into().unwrap();
        for j in 0..T {
            let c = rj[j];
            if c != 0.0 {
                let cw = c * wl;
                let a: &mut [f64; T] = (&mut acc[j * T..(j + 1) * T]).try_into().unwrap();
                for k in 0..T { a[k] += cw * rk[k]; }
            }
        }
    }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn tile_avx2(yj: &[f64], yk: &[f64], w: &[f64], acc: &mut [f64]) { tile_generic(yj, yk, w, acc) }
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn tile_avx512(yj: &[f64], yk: &[f64], w: &[f64], acc: &mut [f64]) { tile_generic(yj, yk, w, acc) }

fn tile(level: Level, yj: &[f64], yk: &[f64], w: &[f64], acc: &mut [f64]) {
    match level {
        #[cfg(target_arch = "x86_64")]
        Level::Avx512 => unsafe { tile_avx512(yj, yk, w, acc) },
        #[cfg(target_arch = "x86_64")]
        Level::Avx2 => unsafe { tile_avx2(yj, yk, w, acc) },
        _ => tile_generic(yj, yk, w, acc),
    }
}

/// The weight of a locus: v * v with v = 1 / sqrt(p (1 - p)), p = rowMeans(x) / 2.
pub fn weight(sum: u32, n_obs: u32) -> f64 {
    let mean = F80::from_f64(sum as f64).div(F80::from_f64(n_obs as f64)).to_f64();
    let p = mean / 2.0;
    let v = 1.0 / (p * (1.0 - p)).sqrt();
    v * v
}

struct Shared(*mut f64);
unsafe impl Sync for Shared {}

pub fn scan(fs: &mut Fileset, subset: Option<&[usize]>, opts: &Opts) -> Result<Estimate, String> {
    let n_all = fs.n;
    let all: Vec<usize>;
    let sel: &[usize] = match subset { Some(s) => s, None => { all = (0..n_all).collect(); &all } };
    let n = sel.len();
    let nw = n_all.div_ceil(64);
    let nt = n.div_ceil(T);
    let mut a = vec![0f64; n * (n + 1) / 2];
    let mut ma = MissAcc::new(n_all, n, subset);
    let mut loci = Loci::default();
    let mut chunks = Chunks::new(opts.chunk, opts.exact);
    let (mut raw, mut loc_h, mut loc_t, mut loc_m) = (Vec::new(), Vec::<u64>::new(), Vec::<u64>::new(), Vec::<u64>::new());
    let (mut y, mut o, mut w) = (Vec::<f64>::new(), Vec::<f64>::new(), Vec::<f64>::new());
    let mut first = 0usize;
    while first < fs.m {
        let cnt = opts.chunk.min(fs.m - first);
        fs.read_raw(first, cnt, &mut raw)?;
        loc_h.clear(); loc_h.resize(cnt * nw, 0);
        loc_t.clear(); loc_t.resize(cnt * nw, 0);
        loc_m.clear(); loc_m.resize(cnt * nw, 0);
        w.clear();
        let mut r = 0usize;
        let mut any_missing = false;
        for l in 0..cnt {
            let st = bed::decode_locus(&raw[l * fs.bpl..(l + 1) * fs.bpl], n_all, &mut loc_h[r * nw..(r + 1) * nw], &mut loc_t[r * nw..(r + 1) * nw], &mut loc_m[r * nw..(r + 1) * nw]);
            chunks.push(first + l, st.class)?;
            loci.count(st.class);
            if st.class != bed::RETAINED { continue; }
            let c = n_all - st.n_obs as usize;
            ma.push(&loc_m[r * nw..(r + 1) * nw], c);
            any_missing |= c > 0;
            w.push(weight(st.sum, st.n_obs));
            r += 1;
        }
        first += cnt;
        chunks.close()?;
        ma.flush(subset, opts);
        if r == 0 || chunks.na_matrix { continue; }
        // the centred genotypes as -1, 0, 1 and "observed" as 0, 1: per tile, per locus, T individuals
        y.clear(); y.resize(nt * r * T, 0.0);
        if any_missing { o.clear(); o.resize(nt * r * T, 0.0); }
        for l in 0..r {
            let (h, t, ms) = (&loc_h[l * nw..(l + 1) * nw], &loc_t[l * nw..(l + 1) * nw], &loc_m[l * nw..(l + 1) * nw]);
            for (pos, &i) in sel.iter().enumerate() {
                let (wi, b) = (i / 64, i % 64);
                let at = (pos / T) * r * T + l * T + pos % T;
                if (h[wi] >> b) & 1 == 1 { y[at] = if (t[wi] >> b) & 1 == 1 { 1.0 } else { -1.0 }; }
                if any_missing && (ms[wi] >> b) & 1 == 0 { o[at] = 1.0; }
            }
        }
        // sum(Vi^2) of a chunk without missing genotypes, in long double
        let c0 = ld::sum(&w).to_f64();
        let next = AtomicUsize::new(0);
        let shared = Shared(a.as_mut_ptr());
        let (y, o, w) = (&y, &o, &w);
        let work = || {
            let shared = &shared;
            let mut acc = vec![0f64; T * T];
            let mut acc2 = vec![0f64; T * T];
            loop {
                let jt = next.fetch_add(1, Ordering::Relaxed);
                if jt >= nt { break; }
                let jt = nt - 1 - jt;
                let yj = &y[jt * r * T..(jt + 1) * r * T];
                for kt in 0..=jt {
                    acc.fill(0.0);
                    tile(opts.level, yj, &y[kt * r * T..(kt + 1) * r * T], w, &mut acc);
                    if any_missing {
                        acc2.fill(0.0);
                        tile(opts.level, &o[jt * r * T..(jt + 1) * r * T], &o[kt * r * T..(kt + 1) * r * T], w, &mut acc2);
                    }
                    for j in 0..T {
                        let gj = jt * T + j;
                        if gj >= n { break; }
                        for k in 0..T {
                            let gk = kt * T + k;
                            if gk > gj { break; }
                            // rows of the triangle of tile jt belong to this thread
                            let p = unsafe { &mut *shared.0.add(tri(gj, gk)) };
                            let sub = if any_missing { acc2[j * T + k] } else { c0 };
                            *p = (*p - sub) + acc[j * T + k];
                        }
                    }
                }
            }
        };
        let threads = opts.threads.clamp(1, nt);
        if threads == 1 { work(); } else { std::thread::scope(|s| { for _ in 0..threads { s.spawn(work); } }); }
    }
    let na_matrix = chunks.na_matrix;
    let corrected = chunks.corrections(true);
    Ok(Estimate { n, sums: Sums::Mor(a), m_ret: loci.retained, miss: ma.miss, co_miss: ma.co_miss, na_matrix, loci, m_named: ma.any || na_matrix, corrected })
}
