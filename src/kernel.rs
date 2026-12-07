// SPDX-License-Identifier: GPL-3.0-or-later
//! The pair counts of the default estimator, from bit planes.
//!
//! For two individuals j and k and a block of loci, with x - 1 in {-1, 0, 1} the centred
//! genotypes and 0 where one is missing, popkin's cross product is
//!     sum (x_j - 1)(x_k - 1) = [both homozygous] - 2 [both homozygous and different]
//!                            = popcount(H_j & H_k) - 2 popcount((T_j ^ T_k) & H_j & H_k),
//! with H the plane "a homozygote is observed" and T the plane "the dosage is 2". These are
//! integers, so the sum is exact whatever the order, and every level below (plain words, the
//! popcnt instruction, AVX2, AVX-512) gives the same numbers.
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Level { Plain, Popcnt, Avx2, Avx512 }

impl Level {
    pub fn name(self) -> &'static str { match self { Level::Plain => "plain", Level::Popcnt => "popcnt", Level::Avx2 => "avx2", Level::Avx512 => "avx512" } }
    pub fn parse(s: &str) -> Option<Level> { match s { "plain" => Some(Level::Plain), "popcnt" => Some(Level::Popcnt), "avx2" => Some(Level::Avx2), "avx512" => Some(Level::Avx512), _ => None } }
    pub fn available(self) -> bool {
        match self {
            Level::Plain => true,
            #[cfg(target_arch = "x86_64")]
            Level::Popcnt => is_x86_feature_detected!("popcnt"),
            #[cfg(target_arch = "x86_64")]
            Level::Avx2 => is_x86_feature_detected!("avx2"),
            #[cfg(target_arch = "x86_64")]
            Level::Avx512 => is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512vpopcntdq"),
            #[cfg(not(target_arch = "x86_64"))]
            _ => false,
        }
    }
    /// The level used when none is asked for: the fastest of this machine up to AVX2.
    /// AVX-512 (`--simd avx512`) is not chosen by itself yet: the campaigns ran on machines
    /// without it, so it has only the unit test below and `selftest` behind it.
    pub fn best() -> Level {
        for l in [Level::Avx2, Level::Popcnt] { if l.available() { return l; } }
        Level::Plain
    }
}

/// Which of the two sums a kernel computes.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum What {
    /// popcount(H_j & H_k) - 2 popcount((T_j ^ T_k) & H_j & H_k), from two planes
    Cross,
    /// popcount(A_j & A_k), from one plane
    And,
}

// One row: individual j against the individuals k0..k1 (k1 <= j + 1); out[k] += the sum.
// h and t point to the planes, n rows of w words (for And only h is read).
type RowFn = unsafe fn(*const u64, *const u64, usize, usize, usize, usize, *mut i32);

macro_rules! scalar_rows {
    ($cross:ident, $and:ident $(, $feat:literal)?) => {
        $(#[target_feature(enable = $feat)])?
        unsafe fn $cross(h: *const u64, t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
            let hj = std::slice::from_raw_parts(h.add(j * w), w);
            let tj = std::slice::from_raw_parts(t.add(j * w), w);
            for k in k0..k1 {
                let hk = std::slice::from_raw_parts(h.add(k * w), w);
                let tk = std::slice::from_raw_parts(t.add(k * w), w);
                let (mut c1, mut c2) = (0u64, 0u64);
                for v in 0..w {
                    let a = hj[v] & hk[v];
                    c1 += a.count_ones() as u64;
                    c2 += ((tj[v] ^ tk[v]) & a).count_ones() as u64;
                }
                *out.add(k) += (c1 as i64 - 2 * c2 as i64) as i32;
            }
        }
        $(#[target_feature(enable = $feat)])?
        unsafe fn $and(h: *const u64, _t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
            let hj = std::slice::from_raw_parts(h.add(j * w), w);
            for k in k0..k1 {
                let hk = std::slice::from_raw_parts(h.add(k * w), w);
                let mut c = 0u64;
                for v in 0..w { c += (hj[v] & hk[v]).count_ones() as u64; }
                *out.add(k) += c as i32;
            }
        }
    };
}
scalar_rows!(cross_plain, and_plain);
#[cfg(target_arch = "x86_64")]
scalar_rows!(cross_popcnt, and_popcnt, "popcnt");

#[cfg(target_arch = "x86_64")]
mod x86 {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn bytes(v: __m256i, lut: __m256i, low: __m256i) -> __m256i {
        _mm256_add_epi8(_mm256_shuffle_epi8(lut, _mm256_and_si256(v, low)), _mm256_shuffle_epi8(lut, _mm256_and_si256(_mm256_srli_epi16(v, 4), low)))
    }
    #[inline(always)]
    unsafe fn hsum(v: __m256i) -> i64 {
        let s = _mm_add_epi64(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
        _mm_cvtsi128_si64(s).wrapping_add(_mm_extract_epi64(s, 1))
    }

    /// w is a multiple of 4.
    #[target_feature(enable = "avx2")]
    pub unsafe fn cross_avx2(h: *const u64, t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
        let lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
        let low = _mm256_set1_epi8(0x0f);
        let zero = _mm256_setzero_si256();
        let nv = w / 4;
        let hj = h.add(j * w) as *const __m256i;
        let tj = t.add(j * w) as *const __m256i;
        for k in k0..k1 {
            let hk = h.add(k * w) as *const __m256i;
            let tk = t.add(k * w) as *const __m256i;
            let (mut c1, mut c2) = (zero, zero);
            let mut v = 0;
            while v < nv {
                // 15 vectors add at most 120 to a byte
                let end = (v + 15).min(nv);
                let (mut a8, mut b8) = (zero, zero);
                while v < end {
                    let a = _mm256_and_si256(_mm256_loadu_si256(hj.add(v)), _mm256_loadu_si256(hk.add(v)));
                    let b = _mm256_and_si256(_mm256_xor_si256(_mm256_loadu_si256(tj.add(v)), _mm256_loadu_si256(tk.add(v))), a);
                    a8 = _mm256_add_epi8(a8, bytes(a, lut, low));
                    b8 = _mm256_add_epi8(b8, bytes(b, lut, low));
                    v += 1;
                }
                c1 = _mm256_add_epi64(c1, _mm256_sad_epu8(a8, zero));
                c2 = _mm256_add_epi64(c2, _mm256_sad_epu8(b8, zero));
            }
            *out.add(k) += hsum(_mm256_sub_epi64(c1, _mm256_slli_epi64(c2, 1))) as i32;
        }
    }

    #[target_feature(enable = "avx2")]
    pub unsafe fn and_avx2(h: *const u64, _t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
        let lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
        let low = _mm256_set1_epi8(0x0f);
        let zero = _mm256_setzero_si256();
        let nv = w / 4;
        let hj = h.add(j * w) as *const __m256i;
        for k in k0..k1 {
            let hk = h.add(k * w) as *const __m256i;
            let mut c1 = zero;
            let mut v = 0;
            while v < nv {
                let end = (v + 15).min(nv);
                let mut a8 = zero;
                while v < end {
                    a8 = _mm256_add_epi8(a8, bytes(_mm256_and_si256(_mm256_loadu_si256(hj.add(v)), _mm256_loadu_si256(hk.add(v))), lut, low));
                    v += 1;
                }
                c1 = _mm256_add_epi64(c1, _mm256_sad_epu8(a8, zero));
            }
            *out.add(k) += hsum(c1) as i32;
        }
    }

    /// w is a multiple of 8.
    #[target_feature(enable = "avx512f,avx512vpopcntdq")]
    pub unsafe fn cross_avx512(h: *const u64, t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
        let nv = w / 8;
        let hj = h.add(j * w) as *const __m512i;
        let tj = t.add(j * w) as *const __m512i;
        for k in k0..k1 {
            let hk = h.add(k * w) as *const __m512i;
            let tk = t.add(k * w) as *const __m512i;
            let (mut c1, mut c2) = (_mm512_setzero_si512(), _mm512_setzero_si512());
            for v in 0..nv {
                let a = _mm512_and_si512(_mm512_loadu_si512(hj.add(v)), _mm512_loadu_si512(hk.add(v)));
                let b = _mm512_and_si512(_mm512_xor_si512(_mm512_loadu_si512(tj.add(v)), _mm512_loadu_si512(tk.add(v))), a);
                c1 = _mm512_add_epi64(c1, _mm512_popcnt_epi64(a));
                c2 = _mm512_add_epi64(c2, _mm512_popcnt_epi64(b));
            }
            *out.add(k) += _mm512_reduce_add_epi64(_mm512_sub_epi64(c1, _mm512_slli_epi64(c2, 1))) as i32;
        }
    }

    #[target_feature(enable = "avx512f,avx512vpopcntdq")]
    pub unsafe fn and_avx512(h: *const u64, _t: *const u64, w: usize, j: usize, k0: usize, k1: usize, out: *mut i32) {
        let nv = w / 8;
        let hj = h.add(j * w) as *const __m512i;
        for k in k0..k1 {
            let hk = h.add(k * w) as *const __m512i;
            let mut c1 = _mm512_setzero_si512();
            for v in 0..nv {
                c1 = _mm512_add_epi64(c1, _mm512_popcnt_epi64(_mm512_and_si512(_mm512_loadu_si512(hj.add(v)), _mm512_loadu_si512(hk.add(v)))));
            }
            *out.add(k) += _mm512_reduce_add_epi64(c1) as i32;
        }
    }
}

fn row_fn(level: Level, what: What) -> RowFn {
    assert!(level.available(), "this processor has no {}", level.name());
    match (level, what) {
        (Level::Plain, What::Cross) => cross_plain,
        (Level::Plain, What::And) => and_plain,
        #[cfg(target_arch = "x86_64")]
        (Level::Popcnt, What::Cross) => cross_popcnt,
        #[cfg(target_arch = "x86_64")]
        (Level::Popcnt, What::And) => and_popcnt,
        #[cfg(target_arch = "x86_64")]
        (Level::Avx2, What::Cross) => x86::cross_avx2,
        #[cfg(target_arch = "x86_64")]
        (Level::Avx2, What::And) => x86::and_avx2,
        #[cfg(target_arch = "x86_64")]
        (Level::Avx512, What::Cross) => x86::cross_avx512,
        #[cfg(target_arch = "x86_64")]
        (Level::Avx512, What::And) => x86::and_avx512,
        #[cfg(not(target_arch = "x86_64"))]
        _ => unreachable!(),
    }
}

/// Index of the pair (j, k), k <= j, in a lower triangle stored by rows.
#[inline(always)]
pub fn tri(j: usize, k: usize) -> usize { j * (j + 1) / 2 + k }

struct Shared(*mut i32);
unsafe impl Sync for Shared {}

/// Adds the sums of one block of loci to the lower triangle `acc` (n (n + 1) / 2 entries, by
/// rows). `h` and `t` are n rows of `w` words (a multiple of 8); for `What::And`, `t` is not read.
pub fn accumulate(level: Level, what: What, threads: usize, n: usize, w: usize, h: &[u64], t: &[u64], acc: &mut [i32]) {
    assert!(w % 8 == 0 && h.len() >= n * w && acc.len() == n * (n + 1) / 2);
    if what == What::Cross { assert!(t.len() >= n * w); }
    if n == 0 || w == 0 { return; }
    let f = row_fn(level, what);
    // tiles of individuals whose planes stay in the second-level cache while they are paired
    let planes = if what == What::Cross { 2 } else { 1 };
    let tile = ((96 * 1024) / (planes * w * 8)).clamp(8, 512);
    let nt = n.div_ceil(tile);
    let next = AtomicUsize::new(nt);
    let shared = Shared(acc.as_mut_ptr());
    let (hp, tp) = (h.as_ptr() as usize, t.as_ptr() as usize);
    let work = || {
        let shared = &shared;
        loop {
            // from the last tile down: the rows there are the longest
            let jt = next.fetch_sub(1, Ordering::Relaxed);
            // the counter runs below zero (wraps) once the tiles are taken
            if jt == 0 || jt > nt { break; }
            let jt = jt - 1;
            let (j0, j1) = (jt * tile, ((jt + 1) * tile).min(n));
            for kt in 0..=jt {
                let k0 = kt * tile;
                for j in j0..j1 {
                    let k1 = ((kt + 1) * tile).min(j + 1);
                    if k0 >= k1 { continue; }
                    // row j of the triangle belongs to the thread that took tile jt
                    unsafe { f(hp as *const u64, tp as *const u64, w, j, k0, k1, shared.0.add(tri(j, 0))); }
                }
            }
        }
    };
    let threads = threads.clamp(1, nt);
    if threads == 1 { work(); } else {
        std::thread::scope(|s| { for _ in 0..threads { s.spawn(work); } });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn planes(n: usize, w: usize, seed: u64) -> (Vec<u64>, Vec<u64>) {
        let mut s = seed;
        let mut r = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s };
        let h: Vec<u64> = (0..n * w).map(|_| r() | r()).collect();
        let t: Vec<u64> = h.iter().map(|&x| x & r()).collect();
        (h, t)
    }
    #[test]
    fn every_level_gives_the_same_counts() {
        for &(n, w) in &[(1usize, 8usize), (7, 8), (70, 16), (131, 40), (300, 136)] {
            let (h, t) = planes(n, w, 7 + n as u64);
            let mut want = vec![0i32; n * (n + 1) / 2];
            let mut want_and = want.clone();
            for j in 0..n { for k in 0..=j {
                let (mut c, mut a) = (0i64, 0i64);
                for v in 0..w {
                    let x = h[j * w + v] & h[k * w + v];
                    a += x.count_ones() as i64;
                    c += x.count_ones() as i64 - 2 * ((t[j * w + v] ^ t[k * w + v]) & x).count_ones() as i64;
                }
                want[tri(j, k)] = c as i32; want_and[tri(j, k)] = a as i32;
            } }
            for level in [Level::Plain, Level::Popcnt, Level::Avx2, Level::Avx512] {
                if !level.available() { continue; }
                for threads in [1, 3] {
                    let mut got = vec![0i32; want.len()];
                    accumulate(level, What::Cross, threads, n, w, &h, &t, &mut got);
                    assert_eq!(got, want, "cross {} n {n} w {w}", level.name());
                    let mut got = vec![0i32; want.len()];
                    accumulate(level, What::And, threads, n, w, &h, &[], &mut got);
                    assert_eq!(got, want_and, "and {} n {n} w {w}", level.name());
                }
            }
        }
    }
}
