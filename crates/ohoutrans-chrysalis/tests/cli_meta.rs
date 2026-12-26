//! ohoutrans-chrysalis 的 --help / --version 元信息旗标行为锁。

use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ohoutrans-chrysalis"))
        .args(args)
        .output()
        .expect("spawn ohoutrans-chrysalis")
}

#[test]
fn help_and_version_flags() {
    for args in [
        &["--help"][..],
        &["-h"][..],
        &["graph-from-fasta", "--help"][..],
    ] {
        let out = run(args);
        assert!(out.status.success(), "{args:?} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert!(stdout.contains("ohoutrans-chrysalis"));
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert!(!stderr.contains("unknown subcommand"), "no error on help: {stderr}");
    }
    for flag in ["--version", "-V"] {
        let out = run(&[flag]);
        assert!(out.status.success(), "{flag} should exit 0");
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            stdout.trim(),
            format!("ohoutrans-chrysalis {}", env!("CARGO_PKG_VERSION"))
        );
    }
}

#[test]
fn chrysalis_all_accepts_tuning_flags_before_finish() {
    // 回归测试：chrysalis-all 曾经先调 cli.finish()? 再读这 4 个旗标，导致传了就被误报未知参数。
    // 这里给不存在的输入文件路径：若参数校验通过，会在读文件阶段失败（exit 1 + cannot read），
    // 而不是参数错误（exit 2 + do not understand option）。
    let dir = std::env::temp_dir().join(format!("ohoutrans-chrysalis-all-cli-test-{}", std::process::id()));
    let outdir = dir.join("out");
    let outdir_s = outdir.to_str().unwrap().to_string();
    let out = run(&[
        "chrysalis-all",
        "-i",
        "/nonexistent/iworm.fa",
        "-r",
        "/nonexistent/reads.fa",
        "-o",
        &outdir_s,
        "-multi_kmer",
        "-glue_factor",
        "0.08",
        "-min_glue",
        "3",
        "-max_cluster_size",
        "40",
    ]);
    assert_eq!(out.status.code(), Some(1), "must pass flag validation: {:?}", out);
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("cannot read"), "expected runtime read error: {stderr}");
    assert!(!stderr.contains("do not understand option"), "no unknown-option false positive: {stderr}");

    // finish() 仍然在岗：真正未知的旗标仍按参数错误 exit 2 拒绝
    let out = run(&[
        "chrysalis-all",
        "-i",
        "/nonexistent/iworm.fa",
        "-r",
        "/nonexistent/reads.fa",
        "-o",
        &outdir_s,
        "--definitely_unknown_flag",
    ]);
    assert_eq!(out.status.code(), Some(2));
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("do not understand option"), "unknown flags still rejected: {stderr}");

    // --help 中也应列出这 4 个可调参数
    let out = run(&["chrysalis-all", "--help"]);
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(stdout.contains("-multi_kmer") && stdout.contains("-glue_factor") && stdout.contains("-min_glue") && stdout.contains("-max_cluster_size"));
}
