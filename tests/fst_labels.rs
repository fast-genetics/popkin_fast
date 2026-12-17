// SPDX-License-Identifier: GPL-3.0-or-later
use std::{fs, process::Command};

#[test]
fn fst_with_labels_checks_kinship_then_weights() {
    // popkin 1.3.23: k <- diag(c(.75, .5))
    // fst(k, weights_subpops(letters[1:n])) for n = 1, 2, 3,
    // then k[2,1] <- .5 and n = 1.
    let dir = std::env::temp_dir().join(format!("popkin_fst_labels_{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let run = |off_diag: f64, labels: &str| {
        let k = [0.75, off_diag, 0., 0.5];
        fs::write(dir.join("k"), k.into_iter().flat_map(f64::to_le_bytes).collect::<Vec<_>>()).unwrap();
        fs::write(dir.join("labels"), labels).unwrap();
        Command::new(env!("CARGO_BIN_EXE_popkin_fast"))
            .current_dir(&dir)
            .args(["fst", "-k", "k", "-l", "labels"])
            .output()
            .unwrap()
    };
    let short = run(0., "a\n");
    let valid = run(0., "a\nb\n");
    let long = run(0., "a\nb\nc\n");
    let asymmetric = run(0.5, "a\n");
    fs::remove_dir_all(dir).unwrap();

    assert!(valid.status.success());
    assert_eq!(valid.stdout, b"0.25\n");
    assert!(valid.stderr.is_empty());
    for (result, message) in [
        (short, "the number of individuals differs between inbreeding vector (2) and weight vector (1)"),
        (long, "the number of individuals differs between inbreeding vector (2) and weight vector (3)"),
        (asymmetric, "`kinship` must be a symmetric matrix!"),
    ] {
        assert_eq!(result.status.code(), Some(1));
        assert!(result.stdout.is_empty());
        assert_eq!(String::from_utf8(result.stderr).unwrap(), format!("Error: {message}\n"));
    }
}
