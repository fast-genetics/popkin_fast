// SPDX-License-Identifier: GPL-3.0-or-later
//! The command `popkin_fast popkin`: from a PLINK fileset to the files of the kinship matrix.
use crate::bed::Fileset;
use crate::kernel::Level;
use crate::popkin::{self, Opts};
use crate::{io, rnum};
use fast_base::x86;

#[derive(Clone, Debug)]
pub struct Job {
    pub bfile: String,
    pub out: String,
    pub labs: Option<String>,
    pub subset: Option<String>,
    /// popkin-suite's -c: inbreeding coefficients on the diagonal of the GRM file
    pub coanc: bool,
    /// popkin-suite's -d: the GRM file holds twice the kinship, as GCTA expects
    pub double: bool,
    pub threads: usize,
    pub mean_of_ratios: bool,
    pub exact: bool,
    pub m_chunk: usize,
    /// write OUT.kinship.f64, OUT.M.f64 and OUT.A_min.f64: the doubles popkin() returns
    pub f64: bool,
    /// write the GRM files of GCTA (floats), as popkin-suite and genio::write_grm do
    pub grm: bool,
    pub overwrite: bool,
    pub level: Level,
    pub block: usize,
    /// no shortcut: every locus through the plain bit counts
    pub plain: bool,
    pub rare_per: usize,
}
impl Job {
    pub fn new(bfile: &str, out: &str) -> Job {
        Job { bfile: bfile.into(), out: out.into(), labs: None, subset: None, coanc: false, double: false, threads: 1, mean_of_ratios: false, exact: false, m_chunk: 1000, f64: false, grm: true, overwrite: false, level: Level::best(), block: 8192, plain: false, rare_per: 0 }
    }
}

pub struct Done {
    pub n: usize,
    pub a_min: f64,
    pub loci: popkin::Loci,
    pub corrected: Vec<String>,
    pub files: Vec<String>,
}

pub fn read_subset(path: &str) -> Result<Vec<usize>, String> {
    io::read_lines(path)?.iter().filter(|l| !l.trim().is_empty()).enumerate()
        .map(|(i, l)| l.trim().parse::<usize>().map_err(|_| format!("{path}: line {} is not an index (a whole number from 0)", i + 1))).collect()
}

pub fn popkin(job: &Job) -> Result<Done, String> {
    if job.coanc && job.double { return Err("Don't combine -c with -d, results would be non-sensical!".into()); }
    if !job.grm && !job.f64 { return Err("nothing to write: --no-grm without --f64".into()); }
    let o = &job.out;
    let mut files = Vec::new();
    if job.grm { for e in ["grm.bin", "grm.N.bin", "grm.id", "Amin.txt"] { files.push(format!("{o}.{e}")); } }
    if job.f64 { for e in ["kinship.f64", "M.f64", "A_min.f64", "info.tsv"] { files.push(format!("{o}.{e}")); } }
    if !job.overwrite {
        if let Some(f) = files.iter().find(|f| std::path::Path::new(f).exists()) { return Err(format!("output file exists (will not overwrite): {f}")); }
    }
    let mut fs = Fileset::open(&job.bfile)?;
    let labs_all = match &job.labs { Some(p) => Some(io::read_lines(p)?), None => None };
    popkin::check_labs(labs_all.as_deref(), fs.n)?;
    let subset = match &job.subset { Some(p) => Some(read_subset(p)?), None => None };
    let labs: Option<Vec<String>> = match (&labs_all, &subset) {
        (Some(l), Some(s)) => { if let Some(&bad) = s.iter().find(|&&i| i >= l.len()) { return Err(format!("the subset holds the index {bad}, but there are {} individuals (indexes start at 0)", l.len())); } Some(s.iter().map(|&i| l[i].clone()).collect()) }
        (l, _) => l.clone(),
    };
    let opts = Opts { exact: job.exact, mor: job.mean_of_ratios, chunk: job.m_chunk.max(1), threads: job.threads.max(1), level: if job.plain { Level::Plain } else { job.level }, block: job.block.max(64), rare: !job.plain, rare_per: job.rare_per };
    if !job.exact {
        // popkin finds this after the loci were read; there is no need to wait for it
        if let Some(l) = &labs { let k = popkin::label_index(l).0.len(); if k < 2 { return Err(popkin::e_two_subpops(k)); } }
    }
    let est = popkin::scan(&mut fs, subset.as_deref(), &opts)?;
    let t0 = std::time::Instant::now();
    let a_min = est.a_min(labs.as_deref(), opts.threads)?;
    let t1 = std::time::Instant::now();
    let n = est.n;
    if job.grm {
        let value = |j: usize, k: usize| {
            let v = est.kinship(j, k, a_min);
            if job.coanc && j == k { x86::sub(x86::mul(2.0, v), 1.0) } else if job.double { x86::mul(2.0, v) } else { v }
        };
        io::write_tri_f32(&format!("{o}.grm.bin"), n, opts.threads, value)?;
        io::write_tri_f32(&format!("{o}.grm.N.bin"), n, opts.threads, |j, k| est.m(j, k))?;
        io::write_ids(&format!("{o}.grm.id"), &fs.fam, &fs.id, subset.as_deref())?;
        io::write_text(&format!("{o}.Amin.txt"), &format!("{}\n", rnum::signif_text(a_min)))?;
    }
    if job.f64 {
        io::write_square_f64(&format!("{o}.kinship.f64"), n, opts.threads, |j, k| est.kinship(j, k, a_min))?;
        io::write_square_f64(&format!("{o}.M.f64"), n, opts.threads, |j, k| est.m(j, k))?;
        io::write_f64(&format!("{o}.A_min.f64"), &[a_min])?;
        let l = est.loci;
        io::write_text(&format!("{o}.info.tsv"), &format!("n\t{n}\nloci\t{}\nloci_used\t{}\nloci_fixed\t{}\nloci_all_missing\t{}\nM_named\t{}\n", l.total, l.retained, l.fixed, l.all_missing, est.m_named as u8))?;
    }
    if std::env::var_os("POPKIN_FAST_TIMING").is_some() { eprintln!("timing (wall s): A_min {:.2}, writing {:.2}", (t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64()); }
    Ok(Done { n, a_min, loci: est.loci, corrected: est.corrected, files })
}
