//! ohoutrans-butterfly 的 --help / --version 行为锁（含 -V 仍为 verbosity 的校验）。

use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ohoutrans-butterfly"))
        .args(args)
        .output()
        .expect("spawn ohoutrans-butterfly")
}

#[test]
fn help_and_version_flags_and_dash_v_kept_for_verbosity() {
    for flag in ["--help", "-h"] {
        let out = run(&[flag]);
        assert!(out.status.success(), "{flag} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert!(stdout.contains("ohoutrans-butterfly -N"));
    }

    let out = run(&["--version"]);
    assert!(out.status.success(), "--version should exit 0");
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        stdout.trim(),
        format!("ohoutrans-butterfly {}", env!("CARGO_PKG_VERSION"))
    );

    // -V 是 verbosity 整数参数：给 `-V 0` 后缺少 -C 等必填项仍按参数错误退出（exit 2），
    // 绝不能被当成 --version 提前返回 0。
    let out = run(&["-V", "0"]);
    assert_eq!(out.status.code(), Some(2));
    assert!(out.stdout.is_empty(), "verbosity -V must not print version");
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("ohoutrans-butterfly -N"), "expected usage error: {stderr}");
}
