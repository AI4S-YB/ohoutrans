//! ohoutrans-inchworm 的 --help / --version 元信息旗标行为锁。

use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ohoutrans-inchworm"))
        .args(args)
        .output()
        .expect("spawn ohoutrans-inchworm")
}

#[test]
fn help_and_version_flags() {
    for flag in ["--help", "-h"] {
        let out = run(&[flag]);
        assert!(out.status.success(), "{flag} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert!(stdout.contains("ohoutrans-inchworm --reads"));
        assert!(!stdout.contains("\n  inchworm "));
        assert!(String::from_utf8(out.stderr).unwrap().is_empty());
    }
    for flag in ["--version", "-V"] {
        let out = run(&[flag]);
        assert!(out.status.success(), "{flag} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            stdout.trim(),
            format!("ohoutrans-inchworm {}", env!("CARGO_PKG_VERSION"))
        );
    }
}
