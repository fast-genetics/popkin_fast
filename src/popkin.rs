// SPDX-License-Identifier: GPL-3.0-or-later
//! popkin(): the sums over the loci (`popkin_A`), the minimum (`popkin_A_min_subpops`) and the
//! kinship matrix, as popkin 1.3.23 computes them from a BEDMatrix.
//!
//! popkin_A walks the loci in chunks of 1,000 (`m_chunk_max`). In a chunk it drops the loci
//! whose variance estimate is 0 (every observed genotype the same homozygote), centres the
//! genotypes at 1, puts 0 where one is missing and adds the cross product of the chunk to A
//! and the count of jointly observed loci to M. With the default estimator every term is a
//! small integer, so the sums are exact and are counted here from bit planes (kernel.rs);
//! with `mean_of_ratios` they are sums of doubles in the order of the reference BLAS (mor.rs).
use crate::bed::{self, Fileset, LocusStat};
use crate::kernel::{self, tri, Level, What};
use fast_base::x86;
use fast_rstats::stats::summary;

#[derive(Clone, Debug)]
pub struct Opts {
    /// reproduce popkin's two stops (see `Chunks`) and, with `mor`, its matrix of NA
    pub exact: bool,
    pub mor: bool,
    /// loci per chunk of popkin_A (`m_chunk_max`)
    pub chunk: usize,
    pub threads: usize,
    pub level: Level,
    /// loci read at a time
    pub block: usize,
    /// take the loci where few individuals differ from the common homozygote pair by pair
    /// (same counts; off for the plain path)
    pub rare: bool,
    /// such a locus: at most one individual in this many is not the common homozygote
    /// (0: chosen from the level of vector instructions)
    pub rare_per: usize,
}
impl Opts {
    /// Where the pair-by-pair kernel is as fast as the bit counts (measured).
    pub fn rare_threshold(&self) -> usize {
        if self.rare_per > 0 { return self.rare_per; }
        match self.level { Level::Avx512 => 16, Level::Avx2 => 10, Level::Popcnt => 6, Level::Plain => 4 }
    }
}
impl Default for Opts {
    fn default() -> Opts { Opts { exact: false, mor: false, chunk: 1000, threads: 1, level: Level::best(), block: 8192, rare: true, rare_per: 0 } }
}

pub const E_TRUE_FALSE: &str = "missing value where TRUE/FALSE needed";
pub const E_CONFORM: &str = "non-conformable arrays";

/// popkin_A's chunks, for the cases where it stops or returns NA.
///
/// A locus without any observed genotype has the variance NaN. popkin tests `any(!(Vi > 0))`:
/// with such a locus and no fixed locus in the chunk that is NA and R stops ("missing value
/// where TRUE/FALSE needed"). With a fixed locus in the chunk the rows are subset, the locus
/// stays as a row of NA, and (a) if one row is left the matrix has become a vector and the sum
/// stops ("non-conformable arrays"), (b) with `mean_of_ratios` the NA weight makes every
/// element of A NA. The default mode of popkin_fast drops such loci like the fixed ones.
pub struct Chunks {
    size: usize,
    exact: bool,
    cur: usize,
    fixed: u32,
    nan: u32,
    ret: u32,
    /// set by a chunk that keeps a locus without observations as a row of NA
    pub na_matrix: bool,
    /// outside the exact mode: the first message popkin would have stopped with
    pub would_stop: Option<&'static str>,
    /// outside the exact mode: popkin's matrix would have been NA (mean_of_ratios)
    pub would_be_na: bool,
}
impl Chunks {
    pub fn new(size: usize, exact: bool) -> Chunks { Chunks { size, exact, cur: 0, fixed: 0, nan: 0, ret: 0, na_matrix: false, would_stop: None, would_be_na: false } }
    pub fn push(&mut self, locus: usize, class: u8) -> Result<(), String> {
        let c = locus / self.size;
        if c != self.cur { self.close()?; self.cur = c; }
        match class { bed::FIXED => self.fixed += 1, bed::ALL_MISSING => self.nan += 1, _ => self.ret += 1 }
        Ok(())
    }
    pub fn close(&mut self) -> Result<(), String> {
        let (fixed, nan, ret) = (self.fixed, self.nan, self.ret);
        self.fixed = 0; self.nan = 0; self.ret = 0;
        let stop = if nan > 0 && fixed == 0 { Some(E_TRUE_FALSE) } else if fixed > 0 && ret + nan == 1 { Some(E_CONFORM) } else { None };
        if !self.exact {
            if self.would_stop.is_none() { self.would_stop = stop; }
            if stop.is_none() && nan > 0 { self.would_be_na = true; }
            return Ok(());
        }
        if let Some(e) = stop { return Err(e.into()); }
        if nan > 0 { self.na_matrix = true; }
        Ok(())
    }
}

impl Chunks {
    /// The corrections of the default mode that changed this run.
    pub fn corrections(&self, mor: bool) -> Vec<String> {
        let mut v = Vec::new();
        if let Some(e) = self.would_stop {
            let why = if e == E_TRUE_FALSE { "a locus without any observed genotype, in a chunk without a fixed locus" } else { "a chunk in which one locus is left after the fixed ones are dropped" };
            v.push(format!("popkin 1.3.23 stops on this input (\"{e}\": {why}); the locus was handled like every other (--exact stops as popkin does)"));
        } else if self.would_be_na && mor {
            v.push("popkin 1.3.23 returns a matrix of NA for this input (mean_of_ratios with a locus without any observed genotype); such loci were dropped (--exact returns NA as popkin does)".to_string());
        }
        v
    }
}

pub enum Sums {
    /// sum of (x_j - 1)(x_k - 1), lower triangle by rows
    Rom(Vec<i32>),
    /// popkin_A's A before the division by M, with mean_of_ratios
    Mor(Vec<f64>),
}

#[derive(Clone, Copy, Default, Debug)]
pub struct Loci { pub total: u64, pub fixed: u64, pub all_missing: u64, pub retained: u64 }

/// What popkin_A returns, before the division: the sums and the counts.
pub struct Estimate {
    pub n: usize,
    pub sums: Sums,
    /// loci that are neither fixed nor without any observation
    pub m_ret: u64,
    /// per individual, the retained loci where it is missing
    pub miss: Vec<u64>,
    /// per pair, the retained loci where both are missing
    pub co_miss: Option<Vec<i32>>,
    /// `mean_of_ratios` in the exact mode after a locus without observations: every element is NA
    pub na_matrix: bool,
    pub loci: Loci,
    /// popkin's M carries the names of the individuals: it does when a chunk had a missing
    /// genotype (M is then a sum with a cross product, which has names)
    pub m_named: bool,
    /// the default mode: what popkin 1.3.23 does with this input where popkin_fast does not follow it
    pub corrected: Vec<String>,
}

pub const NA_REAL: u64 = 0x7ff8_0000_0000_07a2;

impl Estimate {
    /// M of popkin_A: the loci where both are observed.
    #[inline]
    pub fn m(&self, j: usize, k: usize) -> f64 {
        let (j, k) = if j >= k { (j, k) } else { (k, j) };
        let c = self.co_miss.as_ref().map_or(0, |c| c[tri(j, k)] as i64);
        (self.m_ret as i64 - self.miss[j] as i64 - self.miss[k] as i64 + c) as f64
    }
    /// A of popkin_A.
    #[inline]
    pub fn a(&self, j: usize, k: usize) -> f64 {
        let (j, k) = if j >= k { (j, k) } else { (k, j) };
        match &self.sums {
            Sums::Rom(s) => x86::sub(x86::div(s[tri(j, k)] as f64, self.m(j, k)), 1.0),
            Sums::Mor(a) => if self.na_matrix { f64::from_bits(NA_REAL) } else { x86::div(a[tri(j, k)], self.m(j, k)) },
        }
    }
    /// The kinship estimate, `1 - A / A_min`.
    #[inline]
    pub fn kinship(&self, j: usize, k: usize, a_min: f64) -> f64 { x86::sub(1.0, x86::div(self.a(j, k), a_min)) }
}

/// The individuals of a block as rows of bits, after the loci were read as rows.
pub(crate) struct Planes {
    pub loc_h: Vec<u64>,
    pub loc_t: Vec<u64>,
    pub ind_h: Vec<u64>,
    pub ind_t: Vec<u64>,
}
impl Planes {
    pub fn new(_n_all: usize) -> Planes { Planes { loc_h: Vec::new(), loc_t: Vec::new(), ind_h: Vec::new(), ind_t: Vec::new() } }
}

pub(crate) fn words_for(rows: usize) -> usize { rows.div_ceil(64).div_ceil(8).max(1) * 8 }

/// Rows of bits per locus to rows per individual, for the individuals `sel` (or all).
pub(crate) fn to_individuals(loc: &[u64], rows: usize, nw: usize, n_all: usize, sel: Option<&[usize]>, tmp: &mut Vec<u64>, out: &mut Vec<u64>) -> usize {
    let w = words_for(rows);
    match sel {
        None => { out.clear(); out.resize(n_all * w, 0); bed::transpose(loc, rows, nw, n_all, w, out); }
        Some(sel) => {
            tmp.clear(); tmp.resize(n_all * w, 0);
            bed::transpose(loc, rows, nw, n_all, w, tmp);
            out.clear(); out.reserve(sel.len() * w);
            for &i in sel { out.extend_from_slice(&tmp[i * w..(i + 1) * w]); }
        }
    }
    w
}

fn check_subset(subset: Option<&[usize]>, n_all: usize) -> Result<usize, String> {
    match subset {
        None => Ok(n_all),
        Some(s) => {
            if s.is_empty() { return Err("the subset is empty".into()); }
            if let Some(&bad) = s.iter().find(|&&i| i >= n_all) { return Err(format!("the subset holds the index {bad}, but there are {n_all} individuals (indexes start at 0)")); }
            Ok(s.len())
        }
    }
}

/// popkin_A over the whole fileset. `subset` keeps these individuals (indexes from 0, in this
/// order) after the fixed loci were found from all of them, as popkin-suite's `--subset` does.
pub fn scan(fs: &mut Fileset, subset: Option<&[usize]>, opts: &Opts) -> Result<Estimate, String> {
    let n_all = fs.n;
    let n = check_subset(subset, n_all)?;
    if n_all < 2 { return Err("popkin needs at least two individuals".into()); }
    if fs.m > (i32::MAX / 4) as usize { return Err(format!("{} loci are more than this program counts ({})", fs.m, i32::MAX / 4)); }
    if opts.mor { return crate::mor::scan(fs, subset, opts); }
    let nw = n_all.div_ceil(64);
    let mut acc = vec![0i32; n * (n + 1) / 2];
    let mut ma = MissAcc::new(n_all, n, subset);
    // A locus where few individuals are not the common homozygote: with d = 0 for that
    // homozygote, 1 for a heterozygote or a missing genotype and 2 for the other homozygote,
    // (x_j - 1)(x_k - 1) = (1 - d_j)(1 - d_k) = 1 - d_j - d_k + d_j d_k, and only the pairs of
    // the few have a product d_j d_k. The rest is added at the end (`rare_loci`, `rare_d`).
    let (pos, sparse_ok) = positions(subset, n_all);
    let mut rare = SparsePairs::new();
    let rare_per = opts.rare_threshold();
    let mut tm = Timing::new();
    let mut rare_d = vec![0u64; n];
    let mut rare_loci = 0u64;
    let (mut ones, mut twos) = (vec![0u64; nw], vec![0u64; nw]);
    let last_valid = if n_all % 64 != 0 { (1u64 << (n_all % 64)) - 1 } else { !0u64 };
    let mut loci = Loci::default();
    let mut chunks = Chunks::new(opts.chunk, opts.exact);
    let mut raw = Vec::new();
    let mut pl = Planes::new(n_all);
    let mut tmp = Vec::<u64>::new();
    let mut mrow = vec![0u64; nw];
    // the loci for the bit counts are collected over the blocks that are read, so that the
    // kernel always works on full rows of bits
    let cap = opts.block;
    pl.loc_h.resize(cap * nw, 0);
    pl.loc_t.resize(cap * nw, 0);
    let mut r = 0usize;
    let mut first = 0usize;
    while first < fs.m {
        let cnt = opts.block.min(fs.m - first);
        fs.read_raw(first, cnt, &mut raw)?;
        tm.lap(0);
        for l in 0..cnt {
            let st: LocusStat = bed::decode_locus(&raw[l * fs.bpl..(l + 1) * fs.bpl], n_all, &mut pl.loc_h[r * nw..(r + 1) * nw], &mut pl.loc_t[r * nw..(r + 1) * nw], &mut mrow);
            chunks.push(first + l, st.class)?;
            loci.count(st.class);
            if st.class != bed::RETAINED { continue; }
            ma.push(&mrow, n_all - st.n_obs as usize);
            // the homozygotes: `two` (dosage 2) and the other one
            let (h, t) = (&pl.loc_h[r * nw..(r + 1) * nw], &pl.loc_t[r * nw..(r + 1) * nw]);
            let c_two = st.n_two as usize;
            let c_zero = st.n_hom as usize - c_two;
            let few = n_all - c_two.max(c_zero);
            if sparse_ok && opts.rare && few * rare_per <= n_all {
                let two_is_common = c_two >= c_zero;
                for wi in 0..nw {
                    let valid = if wi + 1 == nw { last_valid } else { !0u64 };
                    ones[wi] = !h[wi] & valid;
                    twos[wi] = if two_is_common { h[wi] & !t[wi] } else { t[wi] };
                }
                rare.push(&ones, Some(&twos), pos.as_deref());
                rare_loci += 1;
                continue;
            }
            r += 1;
            if r == cap {
                tm.lap(1);
                let w = to_individuals(&pl.loc_h, r, nw, n_all, subset, &mut tmp, &mut pl.ind_h);
                to_individuals(&pl.loc_t, r, nw, n_all, subset, &mut tmp, &mut pl.ind_t);
                tm.lap(3);
                kernel::accumulate(opts.level, What::Cross, opts.threads, n, w, &pl.ind_h, &pl.ind_t, &mut acc);
                tm.lap(4);
                tm.dense += r as u64;
                r = 0;
            }
        }
        tm.lap(1);
        rare.apply(n, opts.threads, &mut acc, &mut rare_d);
        tm.lap(2);
        ma.flush(subset, opts);
        tm.lap(5);
        first += cnt;
    }
    if r > 0 {
        let w = to_individuals(&pl.loc_h, r, nw, n_all, subset, &mut tmp, &mut pl.ind_h);
        to_individuals(&pl.loc_t, r, nw, n_all, subset, &mut tmp, &mut pl.ind_t);
        tm.lap(3);
        kernel::accumulate(opts.level, What::Cross, opts.threads, n, w, &pl.ind_h, &pl.ind_t, &mut acc);
        tm.lap(4);
        tm.dense += r as u64;
    }
    chunks.close()?;
    tm.report(rare_loci);
    if rare_loci > 0 {
        for j in 0..n {
            let base = rare_loci as i64 - rare_d[j] as i64;
            let row = &mut acc[tri(j, 0)..tri(j, 0) + j + 1];
            for (k, v) in row.iter_mut().enumerate() { *v = (*v as i64 + base - rare_d[k] as i64) as i32; }
        }
    }
    let corrected = chunks.corrections(false);
    Ok(Estimate { n, sums: Sums::Rom(acc), m_ret: loci.retained, miss: ma.miss, co_miss: ma.co_miss, na_matrix: false, loci, m_named: ma.any || chunks.na_matrix, corrected })
}

impl Loci {
    pub fn count(&mut self, class: u8) {
        self.total += 1;
        match class { bed::FIXED => self.fixed += 1, bed::ALL_MISSING => self.all_missing += 1, _ => self.retained += 1 }
    }
}

/// Wall time per stage, printed when POPKIN_FAST_TIMING is set.
pub(crate) struct Timing { on: bool, last: std::time::Instant, sec: [f64; 6], pub dense: u64 }
impl Timing {
    pub fn new() -> Timing { Timing { on: std::env::var_os("POPKIN_FAST_TIMING").is_some(), last: std::time::Instant::now(), sec: [0.0; 6], dense: 0 } }
    #[inline]
    pub fn lap(&mut self, stage: usize) { if self.on { let now = std::time::Instant::now(); self.sec[stage] += (now - self.last).as_secs_f64(); self.last = now; } }
    pub fn report(&self, rare: u64) {
        if self.on { eprintln!("timing (wall s): read {:.2}, decode {:.2}, pair-by-pair kernel {:.2} ({} loci), transpose {:.2}, bit-count kernel {:.2} ({} loci), missing {:.2}", self.sec[0], self.sec[1], self.sec[2], rare, self.sec[3], self.sec[4], self.dense, self.sec[5]); }
    }
}

/// Sums over pairs from loci where few individuals count: every listed individual i has a
/// small value d_i (1 or 2) at the locus, every other one 0, and the locus adds d_j d_k to
/// the pair (j, k) and d_j to the individual j. Used for the loci where few are missing (d = 1:
/// the pairs where both are missing) and for the loci where few differ from the common
/// homozygote (see `scan`). Integers, so exact in any order.
pub(crate) struct SparsePairs {
    /// per locus, where its list starts in `idx` and `d`
    start: Vec<usize>,
    idx: Vec<u32>,
    d: Vec<u8>,
}
impl SparsePairs {
    pub fn new() -> SparsePairs { SparsePairs { start: vec![0], idx: Vec::new(), d: Vec::new() } }
    pub fn loci(&self) -> usize { self.start.len() - 1 }
    pub fn clear(&mut self) { self.start.truncate(1); self.idx.clear(); self.d.clear(); }
    /// One locus: the individuals whose bit is set in `ones` (d = 1) or in `twos` (d = 2), as
    /// positions of the result (`pos`, with u32::MAX for an individual that is not kept).
    pub fn push(&mut self, ones: &[u64], twos: Option<&[u64]>, pos: Option<&[u32]>) {
        let from = self.idx.len();
        for wi in 0..ones.len() {
            let (o, t) = (ones[wi], twos.map_or(0, |t| t[wi]));
            let mut x = o | t;
            while x != 0 {
                let b = x.trailing_zeros() as usize;
                x &= x - 1;
                let i = wi * 64 + b;
                let p = match pos { Some(p) => p[i], None => i as u32 };
                if p == u32::MAX { continue; }
                self.idx.push(p);
                self.d.push(if (t >> b) & 1 == 1 { 2 } else { 1 });
            }
        }
        if pos.is_some() {
            // a subset is in its own order: the list is sorted by position
            let mut both: Vec<(u32, u8)> = self.idx[from..].iter().copied().zip(self.d[from..].iter().copied()).collect();
            both.sort_unstable();
            for (t, (i, d)) in both.into_iter().enumerate() { self.idx[from + t] = i; self.d[from + t] = d; }
        }
        self.start.push(self.idx.len());
    }
    /// Adds the loci to the lower triangle `acc` and to the sums per individual, and forgets them.
    pub fn apply(&mut self, n: usize, threads: usize, acc: &mut [i32], per_ind: &mut [u64]) {
        if self.loci() == 0 { return; }
        // per individual, its entries: (where the locus starts, its place in the locus)
        let mut count = vec![0usize; n + 1];
        for &i in &self.idx { count[i as usize + 1] += 1; }
        for i in 0..n { count[i + 1] += count[i]; }
        let mut fill = count.clone();
        let mut inv = vec![(0usize, 0u32); self.idx.len()];
        for l in 0..self.loci() {
            let (s, e) = (self.start[l], self.start[l + 1]);
            for t in s..e { let i = self.idx[t] as usize; inv[fill[i]] = (s, (t - s) as u32); fill[i] += 1; per_ind[i] += self.d[t] as u64; }
        }
        let next = std::sync::atomic::AtomicUsize::new(0);
        let shared = SharedI32(acc.as_mut_ptr());
        let (idx, d, count, inv) = (&self.idx, &self.d, &count, &inv);
        let work = || {
            let shared = &shared;
            loop {
                let j0 = next.fetch_add(32, std::sync::atomic::Ordering::Relaxed);
                if j0 >= n { break; }
                for j in (j0..(j0 + 32).min(n)).map(|j| n - 1 - j) {
                    // row j of the triangle belongs to the thread that took j
                    let row = unsafe { std::slice::from_raw_parts_mut(shared.0.add(tri(j, 0)), j + 1) };
                    for &(s, p) in &inv[count[j]..count[j + 1]] {
                        let p = p as usize;
                        let dj = d[s + p] as i32;
                        let (li, ld) = (&idx[s..=s + p], &d[s..=s + p]);
                        // every listed individual of the locus up to j is at most j: inside the row
                        for t in 0..=p { unsafe { *row.get_unchecked_mut(*li.get_unchecked(t) as usize) += dj * *ld.get_unchecked(t) as i32; } }
                    }
                }
            }
        };
        let threads = threads.clamp(1, n.div_ceil(32));
        if threads == 1 { work(); } else { std::thread::scope(|sc| { for _ in 0..threads { sc.spawn(work); } }); }
        self.clear();
    }
}
struct SharedI32(*mut i32);
unsafe impl Sync for SharedI32 {}

/// Positions of the individuals in a subset, or None when an individual is listed twice.
pub(crate) fn positions(subset: Option<&[usize]>, n_all: usize) -> (Option<Vec<u32>>, bool) {
    match subset {
        None => (None, true),
        Some(s) => {
            let mut pos = vec![u32::MAX; n_all];
            for (p, &i) in s.iter().enumerate() { if pos[i] != u32::MAX { return (None, false); } pos[i] = p as u32; }
            (Some(pos), true)
        }
    }
}

/// The counts behind M: per individual the retained loci where it is missing, per pair those
/// where both are. A locus where few are missing adds its pairs one by one; the others are
/// kept as rows of bits and counted like the genotypes.
pub(crate) struct MissAcc {
    n_all: usize,
    n: usize,
    nw: usize,
    sparse_ok: bool,
    pos: Option<Vec<u32>>,
    pub miss: Vec<u64>,
    pub co_miss: Option<Vec<i32>>,
    /// a retained locus has a missing genotype (in any individual, kept or not)
    pub any: bool,
    sparse: SparsePairs,
    loc_m: Vec<u64>,
    rows: usize,
    ind_m: Vec<u64>,
    tmp: Vec<u64>,
}
impl MissAcc {
    pub fn new(n_all: usize, n: usize, subset: Option<&[usize]>) -> MissAcc {
        let (pos, sparse_ok) = positions(subset, n_all);
        MissAcc { n_all, n, nw: n_all.div_ceil(64), sparse_ok, pos, miss: vec![0; n], co_miss: None, any: false, sparse: SparsePairs::new(), loc_m: Vec::new(), rows: 0, ind_m: Vec::new(), tmp: Vec::new() }
    }
    /// One retained locus: its row of "missing" bits and how many are set.
    pub fn push(&mut self, mrow: &[u64], c: usize) {
        if c == 0 { return; }
        self.any = true;
        if self.sparse_ok && c * 32 <= self.n_all {
            self.sparse.push(mrow, None, self.pos.as_deref());
        } else {
            self.loc_m.extend_from_slice(mrow);
            self.rows += 1;
        }
    }
    pub fn flush(&mut self, subset: Option<&[usize]>, opts: &Opts) {
        if self.sparse.loci() == 0 && self.rows == 0 { return; }
        let n = self.n;
        let cm = self.co_miss.get_or_insert_with(|| vec![0i32; n * (n + 1) / 2]);
        self.sparse.apply(n, opts.threads, cm, &mut self.miss);
        if self.rows > 0 {
            let w = to_individuals(&self.loc_m, self.rows, self.nw, self.n_all, subset, &mut self.tmp, &mut self.ind_m);
            for (i, mi) in self.miss.iter_mut().enumerate() { *mi += self.ind_m[i * w..(i + 1) * w].iter().map(|x| x.count_ones() as u64).sum::<u64>(); }
            kernel::accumulate(opts.level, What::And, opts.threads, n, w, &self.ind_m, &[], cm);
        }
        self.loc_m.clear(); self.rows = 0;
    }
}

/// R's `min()` of doubles without `na.rm`: an NA wins over a NaN, a NaN over every number.
pub struct RMin { s: f64, pub updated: bool }
impl RMin {
    pub fn new() -> RMin { RMin { s: f64::INFINITY, updated: false } }
    #[inline]
    pub fn push(&mut self, v: f64) {
        if v.is_nan() {
            if !fast_base::is_na(self.s) { self.s = v; }
            self.updated = true;
        } else if !self.updated || v < self.s {
            self.s = v;
            self.updated = true;
        }
    }
    pub fn get(&self) -> f64 { self.s }
}
impl Default for RMin { fn default() -> RMin { RMin::new() } }

/// The labels in the order of their first appearance (`unique(subpops)`), and each individual's.
pub fn label_index(labs: &[String]) -> (Vec<String>, Vec<usize>) {
    let mut order: Vec<String> = Vec::new();
    let mut map = std::collections::HashMap::new();
    let idx = labs.iter().map(|l| *map.entry(l.as_str()).or_insert_with(|| { order.push(l.clone()); order.len() - 1 })).collect();
    (order, idx)
}

pub fn e_two_subpops(k: usize) -> String { format!("At least two subpopulations are required (K = {k})!") }

/// `avg_kinship_subpops`: the mean of every block of a symmetric matrix given by `value(j, k)`
/// (j >= k), K x K in the order of the labels' first appearance, by columns. Each mean is R's
/// `mean()` of the block in R's order.
pub fn block_means<F: Fn(usize, usize) -> f64 + Sync>(n: usize, labs: &[String], threads: usize, value: F) -> Result<(Vec<String>, Vec<f64>), String> {
    assert_eq!(labs.len(), n);
    let (order, idx) = label_index(labs);
    let k = order.len();
    if k < 2 { return Err(e_two_subpops(k)); }
    let mut members = vec![Vec::new(); k];
    for (i, &g) in idx.iter().enumerate() { members[g].push(i); }
    let pairs: Vec<(usize, usize)> = (0..k).flat_map(|i| (0..=i).map(move |j| (i, j))).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out = std::sync::Mutex::new(vec![0f64; k * k]);
    let work = || {
        let mut buf: Vec<f64> = Vec::new();
        loop {
            let p = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if p >= pairs.len() { break; }
            let (i, j) = pairs[p];
            // kinship[indexes_i, indexes_j]: rows of subpopulation i, columns of j, by columns
            buf.clear();
            for &c in &members[j] { for &r in &members[i] { buf.push(if r >= c { value(r, c) } else { value(c, r) }); } }
            let mean = summary::mean(&buf);
            let mut o = out.lock().unwrap();
            o[i + j * k] = mean; o[j + i * k] = mean;
        }
    };
    let threads = threads.clamp(1, pairs.len());
    if threads == 1 { work(); } else { std::thread::scope(|s| { for _ in 0..threads { s.spawn(work); } }); }
    Ok((order, out.into_inner().unwrap()))
}

/// `popkin_A_min_subpops` of a symmetric matrix given by `value(j, k)` (j >= k).
pub fn a_min_of<F: Fn(usize, usize) -> f64 + Sync>(n: usize, labs: Option<&[String]>, threads: usize, value: F) -> Result<f64, String> {
    let mut min = RMin::new();
    match labs {
        None => {
            // min(A[lower.tri(A)]): by columns, below the diagonal. The minimum of a set does
            // not depend on the order, and neither does R's rule for NA and NaN as long as
            // the NaNs carry the same bits, so the columns are shared among the threads; with
            // NaNs of different bits the columns are taken in order, as R does.
            let next = std::sync::atomic::AtomicUsize::new(0);
            let parts = std::sync::Mutex::new(Vec::new());
            let work = || {
                let (mut m, mut nan_bits, mut mixed) = (RMin::new(), None::<u64>, false);
                loop {
                    let c0 = next.fetch_add(64, std::sync::atomic::Ordering::Relaxed);
                    if c0 >= n { break; }
                    for c in c0..(c0 + 64).min(n) { for r in c + 1..n {
                        let v = value(r, c);
                        if v.is_nan() { let b = v.to_bits(); if nan_bits.is_some_and(|x| x != b) { mixed = true; } nan_bits = Some(b); }
                        m.push(v);
                    } }
                }
                parts.lock().unwrap().push((m, nan_bits, mixed));
            };
            let t = threads.clamp(1, n.div_ceil(64).max(1));
            if t == 1 { work(); } else { std::thread::scope(|s| { for _ in 0..t { s.spawn(work); } }); }
            let parts = parts.into_inner().unwrap();
            let kinds: std::collections::HashSet<u64> = parts.iter().filter_map(|p| p.1).collect();
            if kinds.len() > 1 || parts.iter().any(|p| p.2) {
                for c in 0..n { for r in c + 1..n { min.push(value(r, c)); } }
            } else {
                for p in &parts { if p.0.updated { min.push(p.0.get()); } }
            }
        }
        Some(labs) => {
            let (_, means) = block_means(n, labs, threads, value)?;
            for &v in &means { min.push(v); }
        }
    }
    Ok(min.get())
}

impl Estimate {
    pub fn a_min(&self, labs: Option<&[String]>, threads: usize) -> Result<f64, String> {
        a_min_of(self.n, labs, threads, |j, k| self.a(j, k))
    }
}

pub fn check_labs(labs: Option<&[String]>, n_all: usize) -> Result<(), String> {
    if let Some(l) = labs {
        if l.len() != n_all {
            return Err(format!("the length of `subpops` ({}) disagrees with the number of individuals in the genotype matrix ({})", l.len(), n_all));
        }
    }
    Ok(())
}

impl Estimate {
    /// The whole matrices, for the functions that need them in memory.
    pub fn kinship_sq(&self, a_min: f64) -> crate::stats::Sq { self.square(|j, k| self.kinship(j, k, a_min)) }
    pub fn a_sq(&self) -> crate::stats::Sq { self.square(|j, k| self.a(j, k)) }
    pub fn m_sq(&self) -> crate::stats::Sq { self.square(|j, k| self.m(j, k)) }
    fn square<F: Fn(usize, usize) -> f64>(&self, value: F) -> crate::stats::Sq {
        let n = self.n;
        let mut d = vec![0f64; n * n];
        for j in 0..n { for k in 0..=j { let v = value(j, k); d[j + k * n] = v; d[k + j * n] = v; } }
        crate::stats::Sq { n, d }
    }
}
