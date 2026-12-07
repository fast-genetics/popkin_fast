// SPDX-License-Identifier: GPL-3.0-or-later
use popkin_fast::kernel::Level;
use popkin_fast::run::{self, Job};
use popkin_fast::stats::{self, Sq};
use popkin_fast::{io, popkin};

const HELP: &str = "popkin_fast: kinship and FST for arbitrary population structure, as the R package popkin 1.3.23 computes them

  popkin_fast popkin -i <bfile> -o <out> [options]     the kinship matrix of a PLINK fileset (popkin())
      -i, --bfile <prefix>   input: <prefix>.bed, .bim and .fam
      -o, --out <prefix>     output: <prefix>.grm.bin, .grm.N.bin, .grm.id (GCTA's GRM files, floats) and .Amin.txt
      -l, --labs <file>      one label per individual (a line each): the subpopulations whose mean kinship gives the
                             minimum (popkin's `subpops`); without it the smallest value of any pair is used
      -s, --subset <file>    keep these individuals, one index from 0 per line, in this order; fixed loci are still
                             found from all individuals (as popkin-suite does)
      -c, --coanc            GRM file: inbreeding coefficients on the diagonal (inbr_diag())
      -d, --double           GRM file: twice the kinship, as GCTA expects
      -t, --threads <n>      threads (default: all)
      --mean-of-ratios       popkin(mean_of_ratios = TRUE)
      --m-chunk <n>          loci per chunk of popkin (m_chunk_max; default 1000). Only --mean-of-ratios depends on it
      --f64                  also write <out>.kinship.f64, .M.f64, .A_min.f64: the doubles that popkin() returns,
                             n x n by columns, and <out>.info.tsv (the counts of loci)
      --no-grm               with --f64: do not write the GRM files
      --exact                popkin 1.3.23 exactly, its two stops included (see the README)
      --overwrite            replace output files that exist
      --simd <level>         plain, popcnt, avx2 or avx512 (same results; default: the best of this machine up to
                             avx2. avx512 is faster where the processor has it, and is chosen only on request)
      --plain                no shortcut and no vector instructions (same results; for checking)

  On a kinship matrix in a file of doubles (<out>.kinship.f64), each with -k <file>:
  popkin_fast inbr -k K -o <file>                      inbr(): the inbreeding coefficients
  popkin_fast inbr-diag -k K -o <file>                 inbr_diag()
  popkin_fast pwfst -k K -o <file>                     pwfst(): pairwise FST
  popkin_fast fst -k K [-w <weights> | -l <labs> [--sublabs <file>]] [--local <K2>] [-o <file>]
                                                       fst(); with -l the weights are weights_subpops()
  popkin_fast mean-kinship -k K [-w <weights>] [-o <file>]
  popkin_fast rescale -k K [-l <labs> | --min-kinship <x>] -o <file>      rescale_popkin()
  popkin_fast avg-kinship-subpops -k K -l <labs> -o <file>
  popkin_fast a-min -k A [-l <labs>] [-o <file>]       popkin_A_min_subpops()
  popkin_fast weights -l <labs> [--sublabs <file>] -o <file>              weights_subpops()
  popkin_fast show <file> [--matrix]                   a file of doubles as text
  popkin_fast selftest                                 checks this build against bundled results of popkin
  popkin_fast --version

Files of doubles are raw little-endian 8-byte numbers (in R: readBin(file, 'double', n * n)). Weights (-w) are such a file.
Not ported: popkin-suite's --parallel, popkin's plots, n_eff() and popkin_af(). See the README.";

struct Args { v: Vec<String>, used: Vec<bool> }
impl Args {
    fn new(v: Vec<String>) -> Args { let n = v.len(); Args { v, used: vec![false; n] } }
    fn flag(&mut self, names: &[&str]) -> bool {
        let mut found = false;
        for i in 0..self.v.len() { if !self.used[i] && names.contains(&self.v[i].as_str()) { self.used[i] = true; found = true; } }
        found
    }
    fn value(&mut self, names: &[&str]) -> Result<Option<String>, String> {
        let mut out = None;
        let mut i = 0;
        while i < self.v.len() {
            if !self.used[i] && names.contains(&self.v[i].as_str()) {
                if i + 1 >= self.v.len() { return Err(format!("{} needs a value", self.v[i])); }
                self.used[i] = true; self.used[i + 1] = true;
                out = Some(self.v[i + 1].clone());
                i += 1;
            }
            i += 1;
        }
        Ok(out)
    }
    fn need(&mut self, names: &[&str]) -> Result<String, String> { self.value(names)?.ok_or_else(|| format!("{} is required", names.join(" or "))) }
    fn positional(&mut self) -> Option<String> {
        let i = (0..self.v.len()).find(|&i| !self.used[i] && !self.v[i].starts_with('-'))?;
        self.used[i] = true;
        Some(self.v[i].clone())
    }
    fn finish(&self) -> Result<(), String> {
        match (0..self.v.len()).find(|&i| !self.used[i]) { Some(i) => Err(format!("unknown option or argument: {}", self.v[i])), None => Ok(()) }
    }
}

fn threads(a: &mut Args) -> Result<usize, String> {
    match a.value(&["-t", "--threads"])? {
        Some(t) => t.parse::<usize>().ok().filter(|&t| t >= 1).ok_or_else(|| format!("--threads {t}: a whole number from 1 is needed")),
        None => Ok(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)),
    }
}
fn labs(a: &mut Args) -> Result<Option<Vec<String>>, String> { match a.value(&["-l", "--labs"])? { Some(p) => Ok(Some(io::read_lines(&p)?)), None => Ok(None) } }
fn fmt(x: f64) -> String { if x.is_nan() { if fast_base::is_na(x) { "NA".into() } else { "NaN".into() } } else if x.is_infinite() { if x > 0.0 { "Inf".into() } else { "-Inf".into() } } else { format!("{x}") } }
fn scalar(a: &mut Args, v: f64) -> Result<(), String> {
    if let Some(o) = a.value(&["-o", "--out"])? { io::write_f64(&o, &[v])?; }
    a.finish()?;
    println!("{}", fmt(v));
    Ok(())
}

fn cmd_popkin(a: &mut Args) -> Result<(), String> {
    if a.value(&["-p", "--parallel"])?.is_some() { return Err("--parallel (the matrix in parts) is not ported: use popkin-suite for it, or --threads here".into()); }
    let mut job = Job::new(&a.need(&["-i", "--bfile"])?, &a.need(&["-o", "--out"])?);
    job.labs = a.value(&["-l", "--labs"])?;
    job.subset = a.value(&["-s", "--subset"])?;
    job.coanc = a.flag(&["-c", "--coanc"]);
    job.double = a.flag(&["-d", "--double"]);
    job.threads = threads(a)?;
    job.mean_of_ratios = a.flag(&["--mean-of-ratios", "--mean_of_ratios"]);
    job.exact = a.flag(&["--exact"]);
    job.f64 = a.flag(&["--f64"]);
    job.grm = !a.flag(&["--no-grm"]);
    job.overwrite = a.flag(&["--overwrite"]);
    if let Some(c) = a.value(&["--m-chunk", "--m_chunk_max"])? { job.m_chunk = c.parse::<usize>().ok().filter(|&c| c >= 1).ok_or_else(|| format!("--m-chunk {c}: a whole number from 1 is needed"))?; }
    if let Some(b) = a.value(&["--block"])? { job.block = b.parse::<usize>().map_err(|_| format!("--block {b}: a whole number is needed"))?; }
    if let Some(s) = a.value(&["--simd"])? {
        job.level = Level::parse(&s).ok_or_else(|| format!("--simd {s}: plain, popcnt, avx2 or avx512"))?;
        if !job.level.available() { return Err(format!("--simd {s}: this processor does not have it")); }
    }
    job.plain = a.flag(&["--plain"]);
    if let Some(v) = a.value(&["--rare-per"])? { job.rare_per = v.parse::<usize>().map_err(|_| format!("--rare-per {v}: a whole number is needed"))?; }
    let quiet = a.flag(&["-q", "--quiet"]);
    a.finish()?;
    let done = run::popkin(&job)?;
    if !quiet {
        let l = done.loci;
        eprintln!("popkin_fast {}: {} individuals, {} loci ({} used, {} fixed, {} without any observed genotype); {}, {} thread{}, {}", env!("CARGO_PKG_VERSION"), done.n, l.total, l.retained, l.fixed, l.all_missing,
            if job.mean_of_ratios { "mean of ratios" } else { "ratio of means" }, job.threads, if job.threads == 1 { "" } else { "s" }, job.level.name());
        eprintln!("A_min = {}", fmt(done.a_min));
        for c in &done.corrected { eprintln!("Note: {c}"); }
        eprintln!("Wrote {}", done.files.join(", "));
    }
    Ok(())
}

fn kin(a: &mut Args) -> Result<Sq, String> { Sq::from_file(&a.need(&["-k", "--kinship"])?, "kinship") }
fn weights_arg(a: &mut Args, n: usize) -> Result<Option<Vec<f64>>, String> {
    if let Some(p) = a.value(&["-w", "--weights"])? { return Ok(Some(io::read_f64(&p)?)); }
    if let Some(l) = labs(a)? {
        if l.len() != n { return Err(format!("the number of labels ({}) and of individuals ({n}) differ", l.len())); }
        let sub = match a.value(&["--sublabs"])? { Some(p) => Some(io::read_lines(&p)?), None => None };
        return Ok(Some(stats::weights_subpops(&l, sub.as_deref())?));
    }
    Ok(None)
}

fn cmd(name: &str, a: &mut Args) -> Result<(), String> {
    match name {
        "popkin" => cmd_popkin(a),
        "inbr" => { let k = kin(a)?; let o = a.need(&["-o", "--out"])?; a.finish()?; io::write_f64(&o, &stats::inbr(&k)?) }
        "inbr-diag" | "inbr_diag" => { let k = kin(a)?; let o = a.need(&["-o", "--out"])?; a.finish()?; io::write_f64(&o, &stats::inbr_diag(&k)?.d) }
        "pwfst" => { let k = kin(a)?; let o = a.need(&["-o", "--out"])?; a.finish()?; io::write_f64(&o, &stats::pwfst(&k)?.d) }
        "fst" => {
            let k = kin(a)?;
            let w = weights_arg(a, k.n)?;
            let local = match a.value(&["--local"])? { Some(p) => Some(stats::inbr(&Sq::from_file(&p, "x_local")?)?), None => None };
            let v = stats::fst(&stats::inbr(&k)?, w.as_deref(), local.as_deref())?;
            scalar(a, v)
        }
        "mean-kinship" | "mean_kinship" => {
            let k = kin(a)?;
            let w = match a.value(&["-w", "--weights"])? { Some(p) => Some(io::read_f64(&p)?), None => None };
            let v = stats::mean_kinship(&k, w.as_deref())?;
            scalar(a, v)
        }
        "rescale" | "rescale_popkin" => {
            let k = kin(a)?;
            let l = labs(a)?;
            let min = match a.value(&["--min-kinship", "--min_kinship"])? { Some(x) => Some(x.parse::<f64>().map_err(|_| format!("--min-kinship {x}: a number is needed"))?), None => None };
            let (o, t) = (a.need(&["-o", "--out"])?, threads(a)?);
            a.finish()?;
            io::write_f64(&o, &stats::rescale(&k, l.as_deref(), min, t)?.d)
        }
        "avg-kinship-subpops" | "avg_kinship_subpops" => {
            let k = kin(a)?;
            let l = labs(a)?.ok_or("--labs is required")?;
            let (o, t) = (a.need(&["-o", "--out"])?, threads(a)?);
            a.finish()?;
            let (order, m) = stats::avg_kinship_subpops(&k, &l, t)?;
            io::write_f64(&o, &m.d)?;
            io::write_text(&format!("{o}.labels"), &(order.join("\n") + "\n"))
        }
        "a-min" | "a_min" => {
            let k = Sq::from_file(&a.need(&["-k", "--kinship"])?, "A")?;
            let l = labs(a)?;
            let t = threads(a)?;
            let v = stats::a_min(&k, l.as_deref(), t)?;
            scalar(a, v)
        }
        "weights" | "weights_subpops" => {
            let l = labs(a)?.ok_or("--labs is required")?;
            let sub = match a.value(&["--sublabs"])? { Some(p) => Some(io::read_lines(&p)?), None => None };
            let o = a.need(&["-o", "--out"])?;
            a.finish()?;
            io::write_f64(&o, &stats::weights_subpops(&l, sub.as_deref())?)
        }
        "show" => {
            let matrix = a.flag(&["--matrix"]);
            let f = a.positional().ok_or("show needs a file")?;
            a.finish()?;
            let d = io::read_f64(&f)?;
            use std::io::Write;
            let out = std::io::stdout();
            let mut out = std::io::BufWriter::new(out.lock());
            if matrix {
                let m = Sq::from_file(&f, "matrix")?;
                for r in 0..m.n { let row: Vec<String> = (0..m.n).map(|c| fmt(m.get(r, c))).collect(); let _ = writeln!(out, "{}", row.join("\t")); }
            } else { for v in d { let _ = writeln!(out, "{}", fmt(v)); } }
            Ok(())
        }
        "selftest" => selftest(),
        _ => Err(format!("unknown command: {name} (see popkin_fast --help)")),
    }
}

macro_rules! bundled {
    ($name:literal, $mor:expr) => {
        (
            $name, $mor,
            include_bytes!(concat!("../tests/key/cases/", $name, "/in.bed")) as &[u8],
            include_bytes!(concat!("../tests/key/cases/", $name, "/in.bim")) as &[u8],
            include_bytes!(concat!("../tests/key/cases/", $name, "/in.fam")) as &[u8],
            include_bytes!(concat!("../tests/key/cases/", $name, "/labs.txt")) as &[u8],
            include_bytes!(concat!("../tests/key/cases/", $name, "/kinship.f64")) as &[u8],
            include_bytes!(concat!("../tests/key/cases/", $name, "/M.f64")) as &[u8],
        )
    };
}

/// A few bundled cases of the answer key, at every level of this processor: the kinship
/// matrix and M that popkin 1.3.23 returned, bit for bit.
fn selftest() -> Result<(), String> {
    let cases = [bundled!("n33_m101_miss_rom", false), bundled!("n33_m101_miss_mor", true), bundled!("trouble_rom", false), bundled!("n40_m2500_miss_mor", true), bundled!("n130_m700_miss_rom", false), bundled!("n20_m9000_rom", false)];
    let dir = std::env::temp_dir().join(format!("popkin_fast_selftest_{}", std::process::id()));
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut checked = 0;
    let mut result = Ok(());
    'all: for (name, mor, bed, bim, fam, labs, kinship, m) in cases {
        let p = dir.join(name);
        let p = p.to_str().unwrap();
        for (ext, bytes) in [("bed", bed), ("bim", bim), ("fam", fam), ("labs", labs)] { std::fs::write(format!("{p}.{ext}"), bytes).map_err(|e| format!("{p}.{ext}: {e}"))?; }
        for level in [Level::Plain, Level::Popcnt, Level::Avx2, Level::Avx512] {
            if !level.available() { continue; }
            for threads in [1, 2] {
                let mut job = Job::new(p, &format!("{p}.out"));
                job.labs = Some(format!("{p}.labs")); job.mean_of_ratios = mor; job.exact = true; job.f64 = true; job.grm = false; job.overwrite = true; job.level = level; job.threads = threads;
                let r = run::popkin(&job).and_then(|_| {
                    for (file, want) in [("kinship", kinship), ("M", m)] {
                        let got = std::fs::read(format!("{p}.out.{file}.f64")).map_err(|e| e.to_string())?;
                        if got != want {
                            let at = got.chunks(8).zip(want.chunks(8)).position(|(a, b)| a != b).unwrap_or(0);
                            return Err(format!("{file} differs from popkin's, first at element {at}"));
                        }
                    }
                    Ok(())
                });
                if let Err(e) = r { result = Err(format!("selftest FAILED: case {name}, {}, {threads} thread(s): {e}", level.name())); break 'all; }
                checked += 1;
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    result?;
    let levels: Vec<&str> = [Level::Plain, Level::Popcnt, Level::Avx2, Level::Avx512].into_iter().filter(|l| l.available()).map(|l| l.name()).collect();
    println!("selftest passed: {checked} runs of {} bundled cases identical to popkin 1.3.23, bit for bit ({}; {} {})", cases.len(), levels.join(", "), std::env::consts::OS, std::env::consts::ARCH);
    Ok(())
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.is_empty() || argv.iter().any(|a| a == "-h" || a == "--help") { println!("{HELP}"); return; }
    if argv[0] == "--version" || argv[0] == "-V" { println!("popkin_fast {}", env!("CARGO_PKG_VERSION")); return; }
    let _ = popkin::Opts::default();
    let mut a = Args::new(argv[1..].to_vec());
    if let Err(e) = cmd(&argv[0], &mut a) {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
