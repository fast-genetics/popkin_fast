// SPDX-License-Identifier: GPL-3.0-or-later
//! A PLINK 1 fileset (bed/bim/fam) as BEDMatrix 2.0.4 hands it to popkin, and its genotypes as
//! bit planes: one row of bits per individual over the loci of a block.
//!
//! BEDMatrix gives the dosage of the first allele of the .bim file: the code 00 is 2, 10 is 1,
//! 11 is 0 and 01 is missing. The individuals are the lines of the .fam file and the loci the
//! lines of the .bim file; nothing else of the two files is used.
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

pub struct Fileset {
    pub prefix: String,
    pub n: usize,
    pub m: usize,
    /// bytes of one locus in the .bed file
    pub bpl: usize,
    pub fam: Vec<String>,
    pub id: Vec<String>,
    bed: File,
}

fn read_text(path: &str) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))
}

impl Fileset {
    pub fn open(prefix: &str) -> Result<Fileset, String> {
        let prefix = prefix.strip_suffix(".bed").unwrap_or(prefix).to_string();
        let fam_text = read_text(&format!("{prefix}.fam"))?;
        let mut fam = Vec::new();
        let mut id = Vec::new();
        for (i, line) in fam_text.split(|&c| c == b'\n').enumerate() {
            let line = std::str::from_utf8(line).map_err(|_| format!("{prefix}.fam: line {} is not UTF-8", i + 1))?.trim_end_matches('\r');
            if line.is_empty() { continue; }
            let mut it = line.split([' ', '\t']).filter(|s| !s.is_empty());
            let (Some(f), Some(d)) = (it.next(), it.next()) else { return Err(format!("{prefix}.fam: line {} has fewer than two columns", i + 1)); };
            fam.push(f.to_string());
            id.push(d.to_string());
        }
        let n = fam.len();
        if n == 0 { return Err(format!("{prefix}.fam has no individuals")); }
        // the number of loci is the number of lines of the .bim file, as BEDMatrix counts them
        // (counted in pieces: the table of a sequenced genome has gigabytes)
        let bim_path = format!("{prefix}.bim");
        let mut bim = File::open(&bim_path).map_err(|e| format!("cannot read {bim_path}: {e}"))?;
        let mut buf = vec![0u8; 1 << 20];
        let (mut m, mut last) = (0usize, b'\n');
        loop {
            let got = bim.read(&mut buf).map_err(|e| format!("cannot read {bim_path}: {e}"))?;
            if got == 0 { break; }
            m += buf[..got].iter().filter(|&&c| c == b'\n').count();
            last = buf[got - 1];
        }
        if last != b'\n' { m += 1; }
        drop(buf);
        let bpl = n.div_ceil(4);
        let path = format!("{prefix}.bed");
        let mut bed = File::open(&path).map_err(|e| format!("cannot read {path}: {e}"))?;
        let len = bed.metadata().map_err(|e| format!("{path}: {e}"))?.len();
        let mut magic = [0u8; 3];
        if len < 3 || bed.read_exact(&mut magic).is_err() || magic[0] != 0x6c || magic[1] != 0x1b || magic[2] != 0x01 {
            return Err(format!("{path} is not a PLINK .bed file in variant-major mode"));
        }
        if len - 3 != (m as u64) * (bpl as u64) {
            return Err(format!("{path}: its size does not fit {n} individuals (.fam) and {m} loci (.bim)"));
        }
        Ok(Fileset { prefix, n, m, bpl, fam, id, bed })
    }

    /// The bytes of `count` loci from locus `first`.
    pub fn read_raw(&mut self, first: usize, count: usize, raw: &mut Vec<u8>) -> Result<(), String> {
        raw.resize(count * self.bpl, 0);
        self.bed.seek(SeekFrom::Start(3 + (first as u64) * (self.bpl as u64))).map_err(|e| format!("{}.bed: {e}", self.prefix))?;
        self.bed.read_exact(raw).map_err(|e| format!("{}.bed: {e}", self.prefix))
    }
}

pub const RETAINED: u8 = 0;
/// every observed genotype is the same homozygote: popkin's variance estimate is 0
pub const FIXED: u8 = 1;
/// no genotype observed: popkin's variance estimate is NaN
pub const ALL_MISSING: u8 = 2;

#[derive(Clone, Copy, Default, Debug)]
pub struct LocusStat {
    pub class: u8,
    pub n_obs: u32,
    /// the sum of the dosages (of the first allele) over the observed genotypes
    pub sum: u32,
    /// observed homozygotes, and those with the dosage 2
    pub n_hom: u32,
    pub n_two: u32,
}

const M5: u64 = 0x5555_5555_5555_5555;

/// The even bits of `x` packed into the low 32 bits.
#[inline(always)]
fn even_bits(mut x: u64) -> u64 {
    x &= M5;
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333;
    x = (x | (x >> 2)) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | (x >> 4)) & 0x00ff_00ff_00ff_00ff;
    x = (x | (x >> 8)) & 0x0000_ffff_0000_ffff;
    (x | (x >> 16)) & 0x0000_0000_ffff_ffff
}

/// One locus of the .bed file as three rows of bits over the individuals: `hom` (a homozygote
/// is observed), `two` (the dosage is 2) and `miss` (not observed). Returns its statistics.
pub fn decode_locus(raw: &[u8], n: usize, hom: &mut [u64], two: &mut [u64], miss: &mut [u64]) -> LocusStat {
    let nw = n.div_ceil(64);
    let (mut c_hom, mut c_two, mut c_miss) = (0u32, 0u32, 0u32);
    for wi in 0..nw {
        let lo_byte = wi * 16;
        let mut buf = [0u8; 16];
        let take = (raw.len() - lo_byte).min(16);
        buf[..take].copy_from_slice(&raw[lo_byte..lo_byte + take]);
        let a = u64::from_le_bytes(buf[..8].try_into().unwrap());
        let b = u64::from_le_bytes(buf[8..].try_into().unwrap());
        let part = |v: u64| -> (u64, u64, u64) {
            let lo = v & M5;
            let hi = (v >> 1) & M5;
            let c00 = !(lo | hi) & M5;
            let c11 = lo & hi;
            let c01 = lo & !hi;
            (even_bits(c00 | c11), even_bits(c00), even_bits(c01))
        };
        let (ha, ta, ma) = part(a);
        let (hb, tb, mb) = part(b);
        let valid = if wi + 1 == nw && n % 64 != 0 { (1u64 << (n % 64)) - 1 } else { !0u64 };
        let h = (ha | (hb << 32)) & valid;
        let t = (ta | (tb << 32)) & valid;
        let ms = (ma | (mb << 32)) & valid;
        hom[wi] = h; two[wi] = t; miss[wi] = ms;
        c_hom += h.count_ones(); c_two += t.count_ones(); c_miss += ms.count_ones();
    }
    let n_obs = n as u32 - c_miss;
    let n_het = n_obs - c_hom;
    let class = if n_obs == 0 { ALL_MISSING } else if c_two == n_obs || c_hom - c_two == n_obs { FIXED } else { RETAINED };
    LocusStat { class, n_obs, sum: 2 * c_two + n_het, n_hom: c_hom, n_two: c_two }
}

/// The transpose of a 64 x 64 matrix of bits: bit c of word r becomes bit r of word c.
pub fn transpose64(a: &mut [u64; 64]) {
    let mut j = 32usize;
    let mut m = 0x0000_0000_ffff_ffffu64;
    while j != 0 {
        let mut k = 0usize;
        while k < 64 {
            let t = ((a[k] >> j) ^ a[k + j]) & m;
            a[k] ^= t << j;
            a[k + j] ^= t;
            k = (k + j + 1) & !j;
        }
        j >>= 1;
        m ^= m << j;
    }
}

/// Rows of bits per locus (`rows` rows of `nw` words over `n` individuals) to rows of bits per
/// individual (`n` rows of `w` words over the loci; `out` is zero where no locus is).
pub fn transpose(loc: &[u64], rows: usize, nw: usize, n: usize, w: usize, out: &mut [u64]) {
    debug_assert!(out.len() == n * w && loc.len() >= rows * nw && w * 64 >= rows);
    let mut tmp = [0u64; 64];
    for rb in 0..rows.div_ceil(64) {
        let r0 = rb * 64;
        let cnt = (rows - r0).min(64);
        for cb in 0..nw {
            let mut any = 0u64;
            for i in 0..cnt { let v = loc[(r0 + i) * nw + cb]; tmp[i] = v; any |= v; }
            if any == 0 { continue; }
            for t in tmp.iter_mut().skip(cnt) { *t = 0; }
            transpose64(&mut tmp);
            let i0 = cb * 64;
            for t in 0..(n - i0).min(64) { out[(i0 + t) * w + rb] = tmp[t]; }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn transpose_is_the_transpose() {
        let mut a = [0u64; 64];
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        for v in a.iter_mut() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; *v = s; }
        let b = a;
        transpose64(&mut a);
        for r in 0..64 { for c in 0..64 { assert_eq!((b[r] >> c) & 1, (a[c] >> r) & 1); } }
    }
    #[test]
    fn decode() {
        // individuals 0..5 with codes 00 (2), 01 (missing), 10 (1), 11 (0), 00, 11
        let raw = [0b11_10_01_00u8, 0b00_00_11_00];
        let (mut h, mut t, mut m) = ([0u64; 1], [0u64; 1], [0u64; 1]);
        let st = decode_locus(&raw, 6, &mut h, &mut t, &mut m);
        assert_eq!((h[0], t[0], m[0]), (0b111001, 0b010001, 0b000010));
        assert_eq!((st.n_obs, st.sum, st.class), (5, 5, RETAINED));
    }
}
