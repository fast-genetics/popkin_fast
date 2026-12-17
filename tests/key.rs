// The bundled answer key: every case of tests/key/cases against what popkin 1.3.23 returned
// (tests/key/make_key.R), bit for bit, in the exact mode; and the default mode against the
// exact mode.
use popkin_fast::bed::Fileset;
use popkin_fast::kernel::Level;
use popkin_fast::popkin::{self, Opts};
use popkin_fast::{io, stats};
use std::path::Path;

fn root() -> String { format!("{}/tests/key/cases", env!("CARGO_MANIFEST_DIR")) }
fn bits(x: &[f64]) -> Vec<u64> { x.iter().map(|v| v.to_bits()).collect() }

fn same(case: &str, what: &str, got: &[f64], file: &str, fails: &mut Vec<String>) {
    let want = io::read_f64(file).unwrap();
    if got.len() != want.len() { fails.push(format!("{case} {what}: {} numbers, the key has {}", got.len(), want.len())); return; }
    let (g, w) = (bits(got), bits(&want));
    if let Some(i) = (0..g.len()).find(|&i| g[i] != w[i]) {
        let n = g.iter().zip(&w).filter(|(a, b)| a != b).count();
        fails.push(format!("{case} {what}: {n} of {} differ, first at {i}: {:e} ({:#x}) against {:e} ({:#x})", g.len(), got[i], g[i], want[i], w[i]));
    }
}

struct Case { name: String, dir: String, mor: bool, chunk: usize, big: bool, labs: Option<Vec<String>>, subset: Option<Vec<usize>> }

fn cases() -> Vec<Case> {
    let cases: Vec<Case> = io::read_lines(&format!("{}/CASES", root())).unwrap().into_iter().filter(|l| !l.is_empty()).map(|name| {
        let dir = format!("{}/{name}", root());
        let cfg: std::collections::HashMap<String, String> = io::read_lines(&format!("{dir}/case.tsv")).unwrap().iter().filter_map(|l| l.split_once('\t').map(|(a, b)| (a.to_string(), b.to_string()))).collect();
        let opt = |f: &str| { let p = format!("{dir}/{f}"); Path::new(&p).exists().then(|| io::read_lines(&p).unwrap()) };
        Case { big: cfg["big"] == "1", mor: cfg["mor"] == "1", chunk: cfg["chunk"].parse().unwrap(), labs: opt("labs.txt"), subset: opt("subset.txt").map(|v| v.iter().map(|s| s.parse().unwrap()).collect()), name, dir }
    }).collect();
    // The key's case.tsv records big, but not the optional inputs. Check
    // coverage against make_key.R so that losing a file cannot remove a test.
    let names: std::collections::HashSet<_> = cases.iter().map(|c| &c.name).collect();
    assert_eq!(names.len(), cases.len(), "duplicate entry in CASES");
    assert!(cases.len() >= 70, "incomplete CASES");
    assert!(cases.iter().filter(|c| c.labs.is_some()).count() >= 59, "missing labels");
    assert!(cases.iter().filter(|c| c.subset.is_some()).count() >= 7, "missing subset");
    cases
}

/// What the tool returns for a case: the estimate and A_min, or the message it stops with.
fn run(c: &Case, opts: &Opts) -> Result<(popkin::Estimate, f64, Option<Vec<String>>), String> {
    let mut fs = Fileset::open(&format!("{}/in", c.dir))?;
    popkin::check_labs(c.labs.as_deref(), fs.n)?;
    let est = popkin::scan(&mut fs, c.subset.as_deref(), opts)?;
    let labs: Option<Vec<String>> = match (&c.labs, &c.subset) { (Some(l), Some(s)) => Some(s.iter().map(|&i| l[i].clone()).collect()), (l, _) => l.clone() };
    let a_min = est.a_min(labs.as_deref(), opts.threads)?;
    Ok((est, a_min, labs))
}

fn check_case(c: &Case, opts: &Opts, fails: &mut Vec<String>) {
    let d = &c.dir;
    let tag = format!("{} [{} t{} b{}{}]", c.name, opts.level.name(), opts.threads, opts.block, if opts.rare { "" } else { " norare" });
    let err_file = format!("{d}/error.txt");
    let res = run(c, opts);
    if Path::new(&err_file).exists() {
        let want = io::read_lines(&err_file).unwrap().join("\n");
        match res { Err(e) if e == want => {}, Err(e) => fails.push(format!("{tag}: stops with \"{e}\", popkin with \"{want}\"")), Ok(_) => fails.push(format!("{tag}: does not stop, popkin does with \"{want}\"")) }
        return;
    }
    let (est, a_min, labs) = match res { Ok(v) => v, Err(e) => { fails.push(format!("{tag}: stops with \"{e}\", popkin does not")); return; } };
    let k = est.kinship_sq(a_min);
    same(&tag, "kinship", &k.d, &format!("{d}/kinship.f64"), fails);
    same(&tag, "M", &est.m_sq().d, &format!("{d}/M.f64"), fails);
    if !c.big { same(&tag, "A", &est.a_sq().d, &format!("{d}/A.f64"), fails); }
    let names = io::read_lines(&format!("{d}/scalars.names")).unwrap();
    let vals = io::read_f64(&format!("{d}/scalars.f64")).unwrap();
    assert_eq!(names.len(), vals.len(), "{tag}: scalar names and values");
    let want = |name: &str| names.iter().position(|n| n == name).map(|i| vals[i]);
    let sfails = std::cell::RefCell::new(Vec::<String>::new());
    let scalar = |name: &str, got: Result<f64, String>| {
        match (want(name), got) {
            (Some(w), Ok(g)) => if w.to_bits() != g.to_bits() { sfails.borrow_mut().push(format!("{tag} {name}: {g:e} ({:#x}) against {w:e} ({:#x})", g.to_bits(), w.to_bits())) },
            (Some(_), Err(e)) => sfails.borrow_mut().push(format!("{tag} {name}: stops with \"{e}\"")),
            (None, _) => sfails.borrow_mut().push(format!("{tag}: missing scalar {name}")),
        }
    };
    scalar("A_min", Ok(a_min));
    if c.big { fails.append(&mut sfails.borrow_mut()); return; }   // a large case: the matrices only
    let t = opts.threads;
    let vec_or = |r: Result<Vec<f64>, String>| r.unwrap_or_default();
    same(&tag, "inbr", &vec_or(stats::inbr(&k)), &format!("{d}/inbr.f64"), fails);
    same(&tag, "inbr_diag", &stats::inbr_diag(&k).map(|m| m.d).unwrap_or_default(), &format!("{d}/inbr_diag.f64"), fails);
    same(&tag, "pwfst", &stats::pwfst(&k).map(|m| m.d).unwrap_or_default(), &format!("{d}/pwfst.f64"), fails);
    same(&tag, "rescale_null", &stats::rescale(&k, None, None, t).map(|m| m.d).unwrap_or_default(), &format!("{d}/rescale_null.f64"), fails);
    same(&tag, "rescale_min", &stats::rescale(&k, None, Some(0.0123), t).map(|m| m.d).unwrap_or_default(), &format!("{d}/rescale_min.f64"), fails);
    let f = stats::inbr(&k);
    let fst = |w: Option<&[f64]>, l: Option<&[f64]>| f.clone().and_then(|f| stats::fst(&f, w, l));
    scalar("fst", fst(None, None));
    scalar("mean_kinship", stats::mean_kinship(&k, None));
    scalar("a_min_null", stats::a_min(&k, None, t));
    let w0 = io::read_f64(&format!("{d}/weights_in.f64")).unwrap();
    scalar("mean_kinship_w", stats::mean_kinship(&k, Some(&w0)));
    let s0 = fast_rstats::stats::summary::sum(&w0, false);
    let w0n: Vec<f64> = w0.iter().map(|v| v / s0).collect();
    scalar("fst_w0", fst(Some(&w0n), None));
    if let Some(labs) = &labs {
        let w = stats::weights_subpops(labs, None);
        same(&tag, "weights", &vec_or(w.clone()), &format!("{d}/weights.f64"), fails);
        let sub = io::read_lines(&format!("{d}/sublabs.txt")).unwrap();
        let w2 = stats::weights_subpops(labs, Some(&sub));
        same(&tag, "weights_sub", &vec_or(w2.clone()), &format!("{d}/weights_sub.f64"), fails);
        if let Ok(w) = &w { scalar("fst_w", fst(Some(w), None)); }
        if let Ok(w2) = &w2 { scalar("fst_w2", fst(Some(w2), None)); }
        let kl = stats::rescale(&k, Some(labs), None, t);
        same(&tag, "rescale_labs", &kl.clone().map(|m| m.d).unwrap_or_default(), &format!("{d}/rescale_labs.f64"), fails);
        if let (Ok(kl), Ok(w)) = (&kl, &w) {
            let half = stats::Sq { n: kl.n, d: kl.d.iter().map(|v| v / 2.0).collect() };
            let fl = stats::inbr(&half);
            scalar("fst_local", fl.and_then(|fl| fst(Some(w), Some(&fl))));
        }
        same(&tag, "avg_kinship_subpops", &stats::avg_kinship_subpops(&k, labs, t).map(|m| m.1.d).unwrap_or_default(), &format!("{d}/avg_kinship_subpops.f64"), fails);
        scalar("a_min_labs", stats::a_min(&k, Some(labs), t));
    }
    fails.append(&mut sfails.borrow_mut());
}

#[test]
fn exact_mode_is_popkin() {
    let mut fails = Vec::new();
    let mut n = 0;
    for c in cases() {
        for level in [Level::Plain, Level::Popcnt, Level::Avx2, Level::Avx512] {
            if !level.available() { continue; }
            for threads in [1, 3] {
                for (block, rare) in [(8192, true), (192, true), (8192, false)] {
                    if (level != Level::best() || threads != 1) && (block != 8192 || !rare) { continue; }
                    let opts = Opts { exact: true, mor: c.mor, chunk: c.chunk, threads, level, block, rare, rare_per: if block == 192 { 3 } else { 0 } };
                    check_case(&c, &opts, &mut fails);
                    n += 1;
                }
            }
        }
    }
    println!("{n} runs");
    for f in fails.iter().take(60) { println!("{f}"); }
    assert!(fails.is_empty(), "{} differences from the answer key", fails.len());
}

fn tmp(name: &str) -> String {
    let d = std::env::temp_dir().join(format!("popkin_fast_test_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d.to_str().unwrap().to_string()
}

/// The command `popkin` writes the files that genio::write_grm wrote for popkin's matrices
/// (as popkin-suite's reference script does): kinship, coancestry (-c) and doubled (-d).
#[test]
fn grm_files_are_those_of_genio() {
    let mut fails = Vec::new();
    let mut n = 0;
    for c in cases() {
        let d = &c.dir;
        if c.big || Path::new(&format!("{d}/error.txt")).is_file() { continue; }
        let t = tmp(&c.name);
        for (tag, coanc, double) in [("grm", false, false), ("grm_coanc", true, false), ("grm_double", false, true)] {
            let mut job = popkin_fast::run::Job::new(&format!("{d}/in"), &format!("{t}/{tag}"));
            job.labs = c.labs.as_ref().map(|_| format!("{d}/labs.txt"));
            job.subset = c.subset.as_ref().map(|_| format!("{d}/subset.txt"));
            job.mean_of_ratios = c.mor; job.m_chunk = c.chunk; job.exact = true; job.coanc = coanc; job.double = double; job.threads = 2;
            if let Err(e) = popkin_fast::run::popkin(&job) { fails.push(format!("{} {tag}: stops with \"{e}\"", c.name)); continue; }
            let mut files = vec![("grm.bin", format!("{tag}.grm.bin")), ("grm.N.bin", format!("{tag}.grm.N.bin")), ("grm.id", format!("{tag}.grm.id"))];
            if tag == "grm" { files.push(("Amin.txt", "Amin.txt".to_string())); }
            for (ext, key) in files {
                let got = std::fs::read(format!("{t}/{tag}.{ext}")).unwrap();
                let want = std::fs::read(format!("{d}/{key}")).unwrap();
                if got != want {
                    let at = got.iter().zip(&want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
                    fails.push(format!("{} {tag}.{ext}: differs at byte {at} ({} against {} bytes)", c.name, got.len(), want.len()));
                }
            }
            n += 1;
        }
        let _ = std::fs::remove_dir_all(&t);
    }
    println!("{n} sets of GRM files");
    for f in fails.iter().take(40) { println!("{f}"); }
    assert!(fails.is_empty(), "{} differences", fails.len());
    assert!(n >= 165, "incomplete GRM coverage");
}

/// The default mode gives the exact mode's numbers wherever popkin gives numbers, and a finite
/// matrix with a note where popkin stops or returns NA.
#[test]
fn default_mode_against_exact_mode() {
    let (mut same_runs, mut corrected, mut fails) = (0, 0, Vec::new());
    for c in cases() {
        let exact = Opts { exact: true, mor: c.mor, chunk: c.chunk, threads: 2, ..Opts::default() };
        let default = Opts { exact: false, ..exact.clone() };
        let (e, d) = (run(&c, &exact), run(&c, &default));
        match (e, d) {
            (Ok((ee, ea, _)), Ok((de, da, _))) => {
                if ee.na_matrix {
                    corrected += 1;
                    if de.corrected.is_empty() || bits(&de.kinship_sq(da).d).iter().any(|&b| f64::from_bits(b).is_nan()) { fails.push(format!("{}: popkin gives NA; the default mode must give numbers and say so", c.name)); }
                } else {
                    same_runs += 1;
                    if ea.to_bits() != da.to_bits() || bits(&ee.kinship_sq(ea).d) != bits(&de.kinship_sq(da).d) || bits(&ee.m_sq().d) != bits(&de.m_sq().d) { fails.push(format!("{}: the default mode differs from the exact mode", c.name)); }
                    if !de.corrected.is_empty() { fails.push(format!("{}: a note without a difference: {}", c.name, de.corrected[0])); }
                }
            }
            (Err(e), Ok((de, da, _))) => {
                corrected += 1;
                if de.corrected.is_empty() || !de.corrected[0].contains(&e) { fails.push(format!("{}: popkin stops (\"{e}\"); the default mode must say so", c.name)); }
                if de.kinship_sq(da).d.iter().any(|v| v.is_nan()) { fails.push(format!("{}: the default mode gives NaN where popkin stops", c.name)); }
            }
            (Err(e), Err(d)) => { same_runs += 1; if e != d { fails.push(format!("{}: stops with \"{d}\", exact with \"{e}\"", c.name)); } }
            (Ok(_), Err(d)) => fails.push(format!("{}: the default mode stops (\"{d}\"), the exact mode does not", c.name)),
        }
    }
    println!("{same_runs} cases identical in both modes, {corrected} where the default mode corrects popkin");
    for f in &fails { println!("{f}"); }
    assert!(fails.is_empty());
}
