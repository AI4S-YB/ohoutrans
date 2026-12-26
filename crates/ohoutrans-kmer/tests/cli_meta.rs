//! ohoutrans-kmer 的 --help / --version 元信息旗标行为锁。

use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ohoutrans-kmer"))
        .args(args)
        .output()
        .expect("spawn ohoutrans-kmer")
}

#[test]
fn help_and_version_flags() {
    for args in [&["--help"][..], &["-h"][..], &["count", "--help"][..]] {
        let out = run(args);
        assert!(out.status.success(), "{args:?} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert!(stdout.contains("ohoutrans-kmer"), "stdout has usage: {stdout}");
        assert!(String::from_utf8(out.stderr).unwrap().is_empty());
    }
    for flag in ["--version", "-V"] {
        let out = run(&[flag]);
        assert!(out.status.success(), "{flag} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            stdout.trim(),
            format!("ohoutrans-kmer {}", env!("CARGO_PKG_VERSION"))
        );
    }
}
