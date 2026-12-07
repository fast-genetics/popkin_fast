// SPDX-License-Identifier: GPL-3.0-or-later
//! Matrices and vectors as files: raw doubles (what the R wrapper reads), and GCTA's GRM files
//! as genio 1.1.2 (`write_grm`) and popkin-suite write them.
use std::fs::File;
use std::io::{BufWriter, Write};

fn create(path: &str) -> Result<BufWriter<File>, String> {
    File::create(path).map(|f| BufWriter::with_capacity(1 << 20, f)).map_err(|e| format!("cannot write {path}: {e}"))
}
fn done(mut w: BufWriter<File>, path: &str) -> Result<(), String> { w.flush().map_err(|e| format!("cannot write {path}: {e}")) }

/// Rows 0..n as bytes, computed by `threads` threads in batches and written in order.
fn write_rows<F: Fn(usize, &mut Vec<u8>) + Sync>(path: &str, n: usize, threads: usize, row: F) -> Result<(), String> {
    let mut w = create(path)?;
    let batch = 64 * threads.max(1);
    let mut bufs: Vec<Vec<u8>> = (0..batch).map(|_| Vec::new()).collect();
    let mut start = 0;
    while start < n {
        let cnt = batch.min(n - start);
        if threads <= 1 {
            for (i, b) in bufs[..cnt].iter_mut().enumerate() { b.clear(); row(start + i, b); }
        } else {
            let next = std::sync::atomic::AtomicUsize::new(0);
            let slots: Vec<std::sync::Mutex<&mut Vec<u8>>> = bufs[..cnt].iter_mut().map(std::sync::Mutex::new).collect();
            std::thread::scope(|sc| {
                for _ in 0..threads.min(cnt) {
                    sc.spawn(|| loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= cnt { break; }
                        let mut b = slots[i].lock().unwrap();
                        b.clear();
                        row(start + i, &mut b);
                    });
                }
            });
        }
        for b in &bufs[..cnt] { w.write_all(b).map_err(|e| format!("cannot write {path}: {e}"))?; }
        start += cnt;
    }
    done(w, path)
}

/// A symmetric n x n matrix given by `value(j, k)` (j >= k) as n * n little-endian doubles.
pub fn write_square_f64<F: Fn(usize, usize) -> f64 + Sync>(path: &str, n: usize, threads: usize, value: F) -> Result<(), String> {
    write_rows(path, n, threads, |c, buf| {
        for r in 0..n {
            let v = if r >= c { value(r, c) } else { value(c, r) };
            buf.extend_from_slice(&v.to_le_bytes());
        }
    })
}

pub fn write_f64(path: &str, x: &[f64]) -> Result<(), String> {
    let mut w = create(path)?;
    for v in x { w.write_all(&v.to_le_bytes()).map_err(|e| format!("cannot write {path}: {e}"))?; }
    done(w, path)
}

pub fn read_f64(path: &str) -> Result<Vec<f64>, String> {
    let b = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    if b.len() % 8 != 0 { return Err(format!("{path}: its size is not a multiple of 8 bytes")); }
    Ok(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

/// A double as a `float`, as R's `writeBin(x, size = 4)` stores it.
#[inline]
pub fn to_f32(v: f64) -> f32 {
    if v.is_nan() {
        // the conversion keeps the sign and the upper bits of the payload, and sets the quiet bit
        let b = v.to_bits();
        let sign = ((b >> 63) as u32) << 31;
        let payload = ((b >> 29) & 0x003f_ffff) as u32;
        return f32::from_bits(sign | 0x7fc0_0000 | payload);
    }
    v as f32
}

/// The lower triangle with the diagonal, by rows, as floats: `.grm.bin` and `.grm.N.bin`.
pub fn write_tri_f32<F: Fn(usize, usize) -> f64 + Sync>(path: &str, n: usize, threads: usize, value: F) -> Result<(), String> {
    write_rows(path, n, threads, |j, buf| { for k in 0..=j { buf.extend_from_slice(&to_f32(value(j, k)).to_le_bytes()); } })
}

/// `.grm.id`: family and individual, separated by a tab.
pub fn write_ids(path: &str, fam: &[String], id: &[String], sel: Option<&[usize]>) -> Result<(), String> {
    let mut w = create(path)?;
    let n = sel.map_or(fam.len(), |s| s.len());
    for i in 0..n {
        let s = sel.map_or(i, |s| s[i]);
        writeln!(w, "{}\t{}", fam[s], id[s]).map_err(|e| format!("cannot write {path}: {e}"))?;
    }
    done(w, path)
}

pub fn read_lines(path: &str) -> Result<Vec<String>, String> {
    let t = std::fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    Ok(t.lines().map(|l| l.trim_end_matches('\r').to_string()).collect())
}

pub fn write_text(path: &str, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("cannot write {path}: {e}"))
}
